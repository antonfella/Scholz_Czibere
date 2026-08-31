"""Rechenkern hinter der Oberflaeche -- vollstaendig parametrisiert.

Die Skripte in `Referenz/_mhn/` halten den Betriebspunkt als Modulkonstanten;
das ist fuer eine nachvollziehbare Einzelauslegung richtig, taugt aber nicht fuer
eine Oberflaeche, in der jede Groesse veraenderlich ist. Hier steht deshalb
dieselbe Rechnung noch einmal, aber mit allen Vorgaben als Argument.

Die Kanalgeometrie -- Kantenlage, Sehnenlaengen, Dickenverteilung -- kommt
weiterhin aus einer **Vorlageschaufel** im `.rtzt`-Format. Das Inversverfahren
erzeugt die Woelbung, nicht den Meridianschnitt und nicht die Dicke; diese
beiden muessen von aussen kommen. Die Vorlage wird auf den eingestellten
Aussendurchmesser skaliert, ihre Spannweite dabei auf 0..1 normiert und auf das
neue Nabenverhaeltnis abgebildet.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import inverse_design as idx  # noqa: E402
from inverse_design.channel import (  # noqa: E402
    MeridionalContour, axial_bladed_mesh, bladed_mesh,
)
from inverse_design.fd import d1  # noqa: E402
from inverse_design.rtzt import RtztBlade, read_rtzt, write_rtzt  # noqa: E402

G = 9.806
RHO = 1000.0

VORLAGE_STANDARD = os.path.join(
    os.path.dirname(__file__), "..", "Referenz", "_mhn", "vorlage_MHN1550.rtzt"
)


@dataclass
class Betriebspunkt:
    d_a: float = 1.680          # Aussendurchmesser [m]
    nu: float = 0.45            # Nabenverhaeltnis d_nabe / d_a
    n_rpm: float = 200.0        # Drehzahl [min-1]
    h: float = 5.2              # Nettofallhoehe [m]
    q: float = 12.0             # Volumenstrom [m3/s]
    b: int = 6                  # Schaufelzahl
    eta_h: float = 0.92         # hydraulischer Wirkungsgrad (Annahme)

    @property
    def r_a(self) -> float:
        return 0.5 * self.d_a

    @property
    def r_h(self) -> float:
        return 0.5 * self.nu * self.d_a

    @property
    def omega(self) -> float:
        return 2.0 * np.pi * self.n_rpm / 60.0

    @property
    def rcu_ein(self) -> float:
        """Eintrittsdrall bei drallfreiem Austritt: omega*r*c_theta = eta_h*g*H."""
        return self.eta_h * G * self.h / self.omega

    @property
    def flaeche(self) -> float:
        return np.pi * (self.r_a**2 - self.r_h**2)

    @property
    def c_m(self) -> float:
        return self.q / self.flaeche

    @property
    def n_q(self) -> float:
        return self.n_rpm * np.sqrt(self.q) / self.h**0.75

    def pruefen(self) -> list[str]:
        """Klartextmeldungen zu unsinnigen Eingaben. Leer heisst in Ordnung."""
        m = []
        if not 0.05 < self.nu < 0.95:
            m.append("Nabenverhaeltnis muss zwischen 0,05 und 0,95 liegen")
        if self.d_a <= 0 or self.q <= 0 or self.h <= 0 or self.n_rpm <= 0:
            m.append("Durchmesser, Volumenstrom, Fallhoehe und Drehzahl muessen positiv sein")
        if self.b < 2:
            m.append("Schaufelzahl mindestens 2")
        if not 0.3 < self.eta_h <= 1.0:
            m.append("hydraulischer Wirkungsgrad muss zwischen 0,3 und 1,0 liegen")
        return m


@dataclass
class Rechenoptionen:
    n_blade: int = 61
    n_eta: int = 21
    n_harmonics: int = 2
    max_iterations: int = 60
    glaettung: float = 0.0
    # Skalierung des periodischen Anteils -- die offene Faktor-B-Frage
    # (`src/inverse_design/periodic.py`, PROJEKTSTAND Abschnitt 6). False =
    # publizierte Fassung (Auslieferungszustand), True = Fassung der
    # Referenzimplementierung (Faktor 1/B). Nur fuer Vergleichsrechnungen.
    referenz_normierung: bool = False

    @staticmethod
    def stufe(name: str) -> "Rechenoptionen":
        return {
            "grob": Rechenoptionen(41, 15, 2),
            "mittel": Rechenoptionen(61, 21, 2),
            "fein": Rechenoptionen(101, 33, 3),
        }[name]


@dataclass
class Belastung:
    """N_C, N_D, SLOPE an Nabe, Mitte und Kranz. DRVT bleibt null."""

    werte: np.ndarray = field(
        default_factory=lambda: np.array([0.15, 0.55, 0.18,
                                          0.20, 0.55, 0.35,
                                          0.35, 0.60, 0.50])
    )

    def als_spanwise(self) -> idx.SpanwiseLoading:
        w = np.asarray(self.werte, float)
        return idx.SpanwiseLoading(
            hub=idx.LoadingParameters(w[0], w[1], w[2]),
            mid=idx.LoadingParameters(w[3], w[4], w[5]),
            shroud=idx.LoadingParameters(w[6], w[7], w[8]),
        )

    def pruefen(self) -> list[str]:
        m = []
        for k, name in ((0, "Nabe"), (3, "Mitte"), (6, "Kranz")):
            nc, nd = self.werte[k], self.werte[k + 1]
            if not 0.0 < nc < nd < 1.0:
                m.append("%s: 0 < N_C < N_D < 1 verletzt (%.3f, %.3f)" % (name, nc, nd))
        return m


@dataclass
class Meridian:
    """Vorgabe des Meridianschnitts -- Schicht 0 als Eingabe.

    ``form = "vorlage"`` ist die Voreinstellung und der **bisherige Weg**: Nabe
    und Kranz zylindrisch aus D_a und Nabenverhaeltnis, Kantenlage aus der
    Vorlageschaufel. Dieser Pfad laeuft weiterhin ueber ``axial_bladed_mesh``
    und ist bitidentisch zur ausgelieferten Auslegung MHN-1680 -- daran wird
    nicht geruettelt.

    Die anderen Formen gehen ueber ``bladed_mesh`` und erlauben gekruemmte
    Konturen.

    Fuer den Entwurfsfall dieses Projekts -- **feste Axialschaufel**, keine
    Blattverstellung -- sind ``"zylindrisch"`` und ``"konisch"`` die
    einschlaegigen Formen. ``"kugelnabe"`` gehoert zur verstellbaren
    Kaplanschaufel: die Kugelform sorgt allein dafuer, dass der Spalt zwischen
    Schaufelfuss und Nabe bei jeder Schwenkstellung gleich bleibt. Ohne
    Verstellung entfaellt dieser Grund; die Form bleibt nur der
    Vollstaendigkeit halber waehlbar.

    Anhaltswerte nach Nechleba (1957), S. 342, siehe
    `Literatur/Kaplan_Auslegung/README.md`:

    * Nabenverhaeltnis ueber n_s (nicht ueber die Fallhoehe!). **Vorsicht:**
      Nechleba begruendet es mit dem Platzbedarf fuer Schaufelfuss *und*
      Verstellmechanismus. Bei fester Schaufel bleibt davon nur die Anbindung
      des Schaufelfusses -- der Wert ist dort also eher eine Obergrenze als eine
      Vorschrift.
    * Hoehe der Laufschaufeln B ~ 0,4 D

    Woher die **Kantenlage** kommt, entscheidet unabhaengig davon :class:`Kanten`
    -- entweder aus der Vorlage uebernommen oder aus dem Schaufelspannwinkel
    abgeschaetzt. Beide Wege rechnen mit Bogenlaengenanteilen und laufen
    deshalb auch auf gekruemmter Kontur richtig.
    """

    form: str = "vorlage"                  # vorlage | zylindrisch | konisch | kugelnabe
    nabe_aus: float | None = None          # konisch: Nabenradius am Austritt [m]
    kranz_aus: float | None = None         # konisch: Kranzradius am Austritt [m]
    halbwinkel_grad: float = 45.0          # kugelnabe: Halboeffnung der Kugelzone
    ueberblendung: float | None = None     # kugelnabe: Auslauflaenge in den Zylinder [m]
    kugelkranz: bool = False               # kugelnabe: Kammer spiegelbildlich woelben
    punkte: tuple | None = None            # (nabe, kranz) je (n, 2) mit Spalten (z, r)

    FORMEN = ("vorlage", "zylindrisch", "konisch", "kugelnabe", "punkte")

    def pruefen(self) -> list[str]:
        m = []
        if self.form not in self.FORMEN:
            m.append("Meridianform muss eine von %s sein" % (", ".join(self.FORMEN),))
        if self.form == "konisch" and (self.nabe_aus is None or self.kranz_aus is None):
            m.append("konische Kontur braucht Nabenradius und Kranzradius am Austritt")
        if self.form == "kugelnabe" and not 0.0 < self.halbwinkel_grad < 90.0:
            m.append("Halboeffnungswinkel der Kugelzone muss zwischen 0 und 90 liegen")
        if self.form == "punkte" and self.punkte is None:
            m.append("Form 'punkte' braucht Stuetzpunkte fuer Nabe und Kranz")
        return m

    def kontur(self, bp: "Betriebspunkt", z_start: float, z_end: float
               ) -> MeridionalContour | None:
        """Kontur erzeugen. ``None`` heisst: den alten, bitidentischen Weg gehen."""
        if self.form == "vorlage":
            return None
        if self.form == "punkte":
            return MeridionalContour.from_points(*self.punkte)
        if self.form == "zylindrisch":
            return MeridionalContour.cylindrical(bp.r_h, bp.r_a, z_start, z_end)
        if self.form == "konisch":
            return MeridionalContour.conical(bp.r_h, float(self.nabe_aus),
                                             bp.r_a, float(self.kranz_aus),
                                             z_start, z_end)
        return MeridionalContour.spherical_hub(
            bp.r_h, bp.r_a, z_start, z_end,
            half_angle_deg=self.halbwinkel_grad,
            blend_length=self.ueberblendung,
            spherical_shroud=self.kugelkranz,
        )


@dataclass
class Drall:
    """Spannweitige Verteilung des Eintrittsdralls r*c_theta.

    !!! MODELLGRENZE -- ZUERST LESEN !!!
    ------------------------------------
    Sobald r*c_theta ueber die Spannweite veraendert wird, veraendert sich die
    Zirkulation um die Schaufel, und dann geht **freie Wirbelstaerke** ins Feld
    ab. Die Grunddarstellung Omega = (grad rV_theta x grad alpha) * delta_p(alpha)
    traegt nur gebundene Wirbelstaerke; spannweitig veraenderliche Arbeit ist
    in allen vier Primaerquellen ausgeschlossen (Hawthorne & Tan 1984 II,
    Borges 1990, Zangeneh 1991, Leguizamon & Avellan 2020;
    `Referenz/GLEICHUNGSABGLEICH.md`).

    **Stand der Modellerweiterung (Stufe A, verdrahtet):** Die mittlere
    Stroemung traegt den konvektierten Wirbelanteil jetzt vollstaendig --
    hergeleitet, an der unabhaengigen Bragg-Hawthorne-Referenz abgenommen
    und in `run_design` verdrahtet (`Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`,
    Abschn. 10; `src/inverse_design/vortex.py`). Damit deckt das Modell die
    Variante (a) ab: veraenderlicher Eintrittsdrall, gleichfoermig drallfreier
    Austritt. **Noch offen ist der periodische Anteil** unter konvektierter
    Zustroem-Wirbelstaerke (F1-Rest): bis zur Klaerung gegen Dang & McCune 1984
    rechnet der Loeser die dokumentierte Kandidatennaeherung "periodische
    Quellen stromauf null, im Blatt unveraendert". Eine damit erzeugte
    Geometrie ist deshalb **noch nicht freigabereif** -- Abnahme K3/K4/K5
    stehen aus.

    Die drei Familien:

    * ``"freiwirbel"`` -- Voreinstellung, der voll belegte Pfad (bitidentisch
      zur ausgelieferten MHN-1680-Auslegung, Modellerweiterung inaktiv).
    * ``"nabenentlastung"`` -- der **Entwurfspfad der Modellerweiterung**:
      glatte Absenkung des Eintrittsdralls zur Nabe mit **Randabflachung**
      (d(r*c_theta)/dn = 0 an Nabe und Kranz, Abnahmekriterium K6 -- ohne sie
      laege eine Wirbelschicht in der Wand). Aktiviert das Wirbelmodell
      automatisch.
    * ``"exponent"`` -- **Diagnose, keine Auslegung**: (r/r_m)^a hat an beiden
      Waenden endliche Steigung und verletzt damit K6. Die Option zeigt,
      welche Verteilung eine sonst nicht rechenbare Maschine rechenbar machen
      wuerde; das Wirbelmodell bleibt hier voreingestellt **aus** (bitgleiches
      Verhalten wie vor der Erweiterung) und laesst sich fuer Messzwecke mit
      ``wirbelmodell=True`` zuschalten.

    **Woran man den fehlenden Wirbelanteil merkt** (Basismessung 29.08.2026,
    vor der Erweiterung): der Riss sitzt vollstaendig im **periodischen
    Anteil** des Druckintegrals (Kennzahl "Linearisierungsrest", bei
    r*c_theta ~ r etwa -7 %); der mittlere Anteil trifft die dPsi-gewichtete
    Drallbilanz weiterhin auf < 0,1 % -- er prueft Kontinuitaet und Quadratur,
    nicht die Wirbelphysik. Abnahmemass der Modellerweiterung ist deshalb der
    periodische Rest, nicht die Gesamtabweichung (Befund 4, aufgeloest).

    Warum das eine Eingabe sein muss
    --------------------------------
    ``"freiwirbel"`` -- r*c_theta = const -- ist die Voreinstellung und folgt
    zwingend aus **konstanter Arbeit ueber den Radius bei drallfreiem Austritt**
    (Euler; Projektentscheidung D9). Fuer MHN-1680 ist das richtig.

    Fuer Maschinen mit **kleiner Nabe und niedriger Schnelllaeufigkeit** ist es
    das nicht: der Freiwirbel legt an die Nabe c_theta = r*c_theta/r, und bei
    kleinem r uebersteigt das die Umfangsgeschwindigkeit u. Beispiel, an dem es
    aufgefallen ist -- D_a = 2,4 m, Nabenverhaeltnis 0,45, n = 160 min^-1,
    H = 14 m, Q = 17 m^3/s, 7 Schaufeln: dort ist c_theta/u = 1,54 an der Nabe,
    die Umlenkung betraegt 109 Grad und verlangt einen Auftriebsbeiwert von 2,8.
    Das ist mit keinem Gitter darstellbar, und die Rechnung bricht ab.

    Mit ``exponent = 1`` -- also r*c_theta ~ r, gleichbedeutend mit
    **c_theta = const ueber den Radius** -- laeuft dieselbe Maschine durch
    (c_theta/u = 0,91, Versperrung 0,68). Das ist eine klassische, real
    verwendete Auslegung fuer genau diesen Fall.

    Der Preis: die spezifische Arbeit ist dann **nicht** mehr konstant ueber den
    Radius. Bei exponent = 1 leistet die Nabe nur etwa 45 % der Arbeit des
    Kranzes; der Ausgleich findet im Saugrohr statt und kostet dort Verluste.
    Die Wahl ist ein Abwaegen, keine Rechnung -- deshalb ist sie eine Eingabe.

    Normierung
    ----------
    Der Betrag wird **immer** so gesetzt, dass die geforderte Leistung
    herauskommt; vorgegeben wird nur die Form. Normiert wird
    **durchflussgewichtet** ueber die Ringflaeche, nicht arithmetisch:

        <r*c_theta> = Integral(r*c_theta * c_m * r dr) / Integral(c_m * r dr)

    Ein arithmetisches Spannweitenmittel waere bei veraenderlichem Drall falsch
    und wuerde die Eulersche Drehmomentbilanz verletzen.
    """

    verteilung: str = "freiwirbel"     # freiwirbel | exponent | nabenentlastung
    exponent: float = 0.0              # exponent: r*c_theta ~ r**exponent
    entlastung: float = 0.30           # nabenentlastung: relative Absenkung an der Nabe
    breite: float = 1.0                # nabenentlastung: Spannweitenanteil der Zone
    # None = automatisch: an bei "nabenentlastung", aus bei "freiwirbel" und
    # "exponent" (letzteres bleibt damit bitgleich zur Diagnose vor der
    # Erweiterung); True/False erzwingt -- True bei "exponent" nur fuer
    # Messzwecke (K4-Basisvergleich), die Verteilung verletzt K6.
    wirbelmodell: bool | None = None

    VERTEILUNGEN = ("freiwirbel", "exponent", "nabenentlastung")

    @property
    def aktiviert_wirbelmodell(self) -> bool:
        """Ob `run_design` mit der Modellerweiterung (Stufe A) rechnet."""
        if self.wirbelmodell is not None:
            return bool(self.wirbelmodell)
        return self.verteilung == "nabenentlastung"

    def pruefen(self) -> list[str]:
        m = []
        if self.verteilung not in self.VERTEILUNGEN:
            m.append("Drallverteilung muss eine von %s sein"
                     % (", ".join(self.VERTEILUNGEN),))
        if self.verteilung == "exponent" and not -2.0 <= self.exponent <= 3.0:
            m.append("Drallexponent muss zwischen -2 und 3 liegen")
        if self.verteilung == "nabenentlastung" and not 0.0 <= self.entlastung < 1.0:
            m.append("Nabenentlastung muss zwischen 0 (einschliesslich) und 1 "
                     "(ausschliesslich) liegen")
        if self.verteilung == "nabenentlastung" and not 0.1 <= self.breite <= 1.0:
            m.append("Entlastungszone muss zwischen 0,1 und 1,0 der "
                     "Spannweite liegen")
        return m

    def profil(self, r: np.ndarray, rcu_soll: float) -> np.ndarray:
        """Eintrittsdrall je Spannweite, auf die geforderte Arbeit normiert."""
        r = np.asarray(r, dtype=float)
        if self.verteilung == "nabenentlastung":
            if self.entlastung == 0.0:
                return np.full_like(r, float(rcu_soll))
            # Glatte Stufe mit Nullsteigung an beiden Waenden (K6):
            # Nabe auf (1 - entlastung) des Aussenniveaus abgesenkt.
            # ``breite`` begrenzt die Entlastungszone auf den nabenseitigen
            # Spannweitenanteil; oberhalb bleibt das Profil flach auf dem
            # Aussenniveau (breite = 1: Rampe ueber die volle Spannweite).
            # Eine Vollspannweiten-Rampe schiebt nach der Normierung Arbeit
            # ueber das Freiwirbelniveau hinaus an den Kranz -- beim
            # K5-Erstentwurf +17 % mit invertierter Umschlingung (Kranz 72,
            # Nabe 18 Grad); das Problem aus Befund 1 sitzt aber nur an der
            # Nabe, also gehoert auch die Entlastung dorthin.
            span = (r - r.min()) / (r.max() - r.min())
            zone = np.clip(span / float(self.breite), 0.0, 1.0)
            form = 1.0 - float(self.entlastung) * (1.0 - idx.quintic_step(zone))
        elif self.verteilung == "freiwirbel" or self.exponent == 0.0:
            return np.full_like(r, float(rcu_soll))
        else:
            form = (r / r.mean()) ** float(self.exponent)
        # durchflussgewichtet normieren (c_m konstant angenommen -> Gewicht r)
        s = np.linspace(0.0, 1.0, r.size)
        mittel = np.trapezoid(form * r, s) / np.trapezoid(r, s)
        return form * (float(rcu_soll) / mittel)


@dataclass
class Kanten:
    """Woher Vorder- und Hinterkante kommen.

    ``"vorlage"`` uebernimmt die Kantenlage der Vorlageschaufel -- der bisherige
    Weg und die Voreinstellung.

    ``"spannwinkel"`` schaetzt sie ab: aus dem **Schaufelspannwinkel** phi_r und
    den Geschwindigkeitsdreiecken folgt die Sehnenlaenge je Spannweite (siehe
    :mod:`inverse_design.preliminary`), die Hinterkante wird radial vorgegeben,
    die Vorderkante folgt daraus. Damit ist die Vorlageschaufel fuer die
    Kantenlage nicht mehr noetig -- fuer Dicke und Profilform weiterhin schon.

    ``phi_r_grad`` ist eine **Eingabe**. Die Vorbelegung 66,5 Grad ist der an der
    gebauten Vorlage MHN1550 gemessene Mittelwert. Ein Nomogrammwert steht nicht
    zur Verfuegung: das einzige im Projekt vorhandene (MATEC Fig. 4) ist eine
    Axialpumpen-Korrelation und fuer Wasserturbinen nicht anwendbar --
    `Literatur/Kaplan_Auslegung/README.md`.

    ``phi_r_grad`` darf auch ein **Dreier-Tupel (Nabe, Mitte, Kranz)** sein --
    dann wird wie bei der Belastung glatt ueber die Spannweite geblendet
    (3s^2 - 2s^3, Entscheidung D7/D8). Noetig ist das, sobald der Spannwinkel
    aus einer Auftriebsbeiwert-Vorgabe kommt: die Nabe verlangt bei kleinem
    Nabenverhaeltnis deutlich mehr Umschlingung als der Kranz, ein Skalar kann
    das nicht abbilden.

    **Genauigkeit:** die Sehne folgt der Vorlage auf rund 1 %, die daraus
    abgeleitete **Kantenlage** aber nur auf rund 10 %. Grund ist der Hebel der
    Staffelung -- ein Staffelungsfehler von 2 Grad wirkt am Kranz mit 1,5 % auf
    die Sehne, aber mit 9,8 % auf ihre Meridianprojektion. Siehe
    ``tests/test_preliminary.py``.

    ``hk_anteil`` legt fest, **wo im Rechengebiet** das Laufrad sitzt. ``None``
    setzt die Hinterkante so, dass hinter ihr **2,5 mittlere Sehnen** Nachlauf
    bleiben -- dieselbe Regel, nach der das Rechengebiet ohnehin aufgespannt
    wird. Gegen die Vorlageschaufel gemessen liegt die Hinterkante damit um bis
    zu 50 mm daneben (2,0 % des Rechengebiets, 10,7 % der Sehne), die
    Vorderkante um bis zu 76 mm (3,1 % / 16,1 %) -- letzteres, weil sich der
    Sehnenfehler und die Lage addieren.
    """

    quelle: str = "vorlage"                # vorlage | spannwinkel
    phi_r_grad: float | tuple = 66.5       # Skalar oder (Nabe, Mitte, Kranz)
    hk_anteil: float | None = None         # Bogenlaengenanteil der Hinterkante

    QUELLEN = ("vorlage", "spannwinkel")

    def phi_profil(self, eta: np.ndarray) -> np.ndarray:
        """Spannwinkel je Spannweite [Grad] -- Skalar oder glatt geblendetes Tripel."""
        w = np.atleast_1d(np.asarray(self.phi_r_grad, dtype=float))
        eta = np.asarray(eta, dtype=float)
        if w.size == 1:
            return np.full_like(eta, w[0])
        nabe, mitte, kranz = w
        s = np.where(eta <= 0.5, eta / 0.5, (eta - 0.5) / 0.5)
        g = 3.0 * s**2 - 2.0 * s**3
        return np.where(eta <= 0.5, nabe + (mitte - nabe) * g,
                        mitte + (kranz - mitte) * g)

    def pruefen(self) -> list[str]:
        m = []
        if self.quelle not in self.QUELLEN:
            m.append("Kantenquelle muss 'vorlage' oder 'spannwinkel' sein")
        if self.quelle == "spannwinkel":
            w = np.atleast_1d(np.asarray(self.phi_r_grad, dtype=float))
            if w.size not in (1, 3):
                m.append("Spannwinkel muss Skalar oder Tripel (Nabe, Mitte, Kranz) sein")
            elif not np.all((5.0 < w) & (w < 179.0)):
                m.append("Schaufelspannwinkel muss zwischen 5 und 179 Grad liegen")
            if self.hk_anteil is not None and not 0.05 < self.hk_anteil < 1.0:
                m.append("Anteil der Hinterkante muss echt zwischen 0,05 und 1,0 "
                         "liegen -- bei 1,0 faellt der Nachlauf auf null und das "
                         "Gitter entartet")
        return m


@dataclass
class Ergebnis:
    bp: Betriebspunkt
    opt: Rechenoptionen
    mesh: object
    erg: object
    le: int
    te: int
    t_n: np.ndarray
    t_theta: np.ndarray      # Dicke in Umfangsrichtung, fuer die Schaufelflaechen
    swirl: np.ndarray
    ext: np.ndarray          # vorgegebene Belastung d(r*c_theta)/dmhat
    vorlage: RtztBlade
    span_vorlage: np.ndarray
    dp: np.ndarray
    moment_druck: float
    moment_euler: float
    # Zerlegung des Druckintegrals (Befund 4, aufgeloest am 29.08.2026):
    # der mittlere Anteil ist ueber die Stromfunktion exakt an die Drallbilanz
    # gekoppelt und muss sie treffen (< 0,1 % beobachtet) -- das ist der
    # scharfe Wächter. Der periodische Anteil ist der Rest zweiter Ordnung
    # der linearisierten periodischen Rechnung; er waechst etwa quadratisch
    # mit der Belastung (MHN: -0,25 %, H15-Fall: +4 %) und ist prinzipbedingt,
    # kein Geometriefehler (AGARD-Abnahme).
    moment_druck_mittel: float = 0.0
    moment_druck_periodisch: float = 0.0

    @property
    def leistung(self) -> float:
        return self.moment_euler * self.bp.omega

    @property
    def kennzahlen(self) -> dict:
        return {
            "Durchlaeufe": len(self.erg.history),
            "konvergiert": self.erg.converged,
            "Versperrung min": self.erg.blockage.min(),
            "Moment (Druck) [Nm]": self.moment_druck,
            "Moment (Drall) [Nm]": self.moment_euler,
            "Abweichung [%]": 100 * abs(self.moment_druck - self.moment_euler)
                              / max(abs(self.moment_euler), 1e-12),
            "Abweichung mittlerer Anteil [%]": 100
                * abs(self.moment_druck_mittel - self.moment_euler)
                / max(abs(self.moment_euler), 1e-12),
            "Linearisierungsrest [%]": 100 * self.moment_druck_periodisch
                / max(abs(self.moment_euler), 1e-12),
            "Leistung [kW]": self.leistung / 1000.0,
            "max |dp| [kPa]": np.max(np.abs(self.dp)) / 1000.0,
            "Austrittsdrall max": float(np.max(np.abs(self.swirl[self.te]))),
            "n_q": self.bp.n_q,
        }

    def winkel(self) -> np.ndarray:
        return idx.blade_angle(self.mesh, self.erg.f)


def vorlage_laden(pfad: str, r_a: float) -> tuple[RtztBlade, np.ndarray]:
    """Vorlageschaufel in unsere Achsenrichtung drehen und auf r_a skalieren."""
    b = read_rtzt(pfad).flipped_axis()
    b = b.scaled(r_a / b.radii.max())
    span = (b.radii - b.radii.min()) / (b.radii.max() - b.radii.min())
    return b, span


def kanten_aus_spannwinkel(bp: Betriebspunkt, kontur, kanten: Kanten,
                           n_eta: int) -> tuple[np.ndarray, np.ndarray]:
    """Kantenanteile aus dem Schaufelspannwinkel, je Spannweite.

    Der Radius, mit dem gerechnet wird, ist der an der **Hinterkante** -- dort
    entscheidet sich die Umlenkung, und er ist bekannt, weil die Hinterkante
    vorgegeben wird. Bei zylindrischer Kontur ist die Wahl ohnehin gleichgueltig.
    """
    eta = np.linspace(0.0, 1.0, n_eta)
    linien = [kontur.span_line(e) for e in eta]
    laenge = np.array([s[-1] for _r, _z, s in linien])
    phi = kanten.phi_profil(eta)

    def sehne(tef):
        """Meridionale Sehne je Spannweite bei angenommener Hinterkantenlage."""
        r_te = np.array([np.interp(t * s[-1], s, r_l)
                         for (r_l, _z, s), t in zip(linien, np.broadcast_to(tef, (n_eta,)))])
        _l, l_m, _b = idx.chord_from_span_angle(
            r_te, phi, bp.c_m, bp.omega, bp.rcu_ein, 0.0)
        return l_m

    if kanten.hk_anteil is None:
        # Hinterkante so, dass 2,5 mittlere Sehnen Nachlauf bleiben -- dieselbe
        # Regel, nach der das Rechengebiet aufgespannt ist. Ein Durchlauf mit
        # geschaetzter Lage genuegt: die Sehne haengt nur schwach davon ab,
        # solange die Kontur nicht stark gekruemmt ist.
        tef = 1.0 - 2.5 * float(np.mean(sehne(0.55))) / float(np.mean(laenge))
        tef = float(np.clip(tef, 0.1, 0.98))
    else:
        tef = float(kanten.hk_anteil)
    return idx.edge_fractions(sehne(tef), laenge, tef)


def entwerfen(bp: Betriebspunkt, bel: Belastung, opt: Rechenoptionen,
              vorlage_pfad: str = VORLAGE_STANDARD,
              meridian: Meridian | None = None,
              kanten: Kanten | None = None,
              drall: Drall | None = None) -> Ergebnis:
    meridian = meridian or Meridian()
    kanten = kanten or Kanten()
    drall = drall or Drall()
    fehler = (bp.pruefen() + bel.pruefen() + meridian.pruefen()
              + kanten.pruefen() + drall.pruefen())
    if fehler:
        raise ValueError("; ".join(fehler))

    vorl, span_v = vorlage_laden(vorlage_pfad, bp.r_a)
    sehne = float(np.mean(vorl.z[:, -1] - vorl.z[:, 0]))
    ein, aus = 1.5 * sehne, 2.5 * sehne
    z_le, z_te = vorl.z[:, 0], vorl.z[:, -1]
    z0, z1 = float(z_le.min()) - ein, float(z_te.max()) + aus

    kontur = meridian.kontur(bp, z0, z1)
    if kontur is None and kanten.quelle == "spannwinkel":
        # Geschaetzte Kanten brauchen den allgemeinen Weg. Die Nabe- und
        # Kranzradien sind dieselben wie im Vorlagenfall, das **Vorlaufgebiet**
        # aber nicht: `axial_bladed_mesh` laesst die Eintrittsebene der Pfeilung
        # der Vorderkante folgen (zerklueftet), `bladed_mesh` haelt sie eben bei
        # s = 0. Bei der Vorlageschaufel unterscheidet das die Eintrittsebene um
        # bis zu 0,197 m, also 42 % der Sehne. Auf die Schaufel selbst wirkt es
        # sich nicht aus, auf den Anlaufweg der Stroemung schon.
        kontur = MeridionalContour.cylindrical(bp.r_h, bp.r_a, z0, z1)

    if kontur is None:
        # bisheriger Weg, bitidentisch zur ausgelieferten Auslegung MHN-1680
        mesh, le, te = axial_bladed_mesh(
            bp.r_h, bp.r_a, z_le, z_te, opt.n_blade, opt.n_eta,
            inlet_length=ein, outlet_length=aus,
            n_xi_inlet=21, n_xi_outlet=31,
        )
    elif kanten.quelle == "spannwinkel":
        lef, tef = kanten_aus_spannwinkel(bp, kontur, kanten, opt.n_eta)
        mesh, le, te = bladed_mesh(kontur, lef, tef, opt.n_blade, opt.n_eta,
                                   n_xi_inlet=21, n_xi_outlet=31)
    else:
        # Kantenlage der Vorlage auf Bogenlaengenanteile der neuen Kontur
        # umrechnen. Im axialen Fall ist die Bogenlaenge die z-Erstreckung; bei
        # gekruemmter Nabe laeuft die Kante deshalb geringfuegig anders -- das
        # ist gewollt, sie folgt der Kontur.
        laenge = z1 - z0
        lef = (np.asarray(z_le, float) - z0) / laenge
        tef = (np.asarray(z_te, float) - z0) / laenge
        mesh, le, te = bladed_mesh(kontur, lef, tef, opt.n_blade, opt.n_eta,
                                   n_xi_inlet=21, n_xi_outlet=31)

    # Dickenverteilung der Vorlage auf das Gitter abbilden
    mhat_line = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(mhat_line[:, None], mesh.shape)
    t_n = np.zeros(mesh.shape)
    for j, e in enumerate(mesh.eta):
        k = np.interp(e, span_v, np.arange(vorl.n_sections))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), vorl.n_sections - 1)
        w = k - k0
        dick = (1 - w) * vorl.thickness[k0] + w * vorl.thickness[k1]
        # Abszisse aus der Vorlage selbst, **nicht** aus dem Punktindex: die
        # Punkte der Vorlagedatei liegen nicht gleichverteilt ueber die Sehne
        # (dz von Vorder- zu Hinterkante um Faktor 1,56 veraenderlich). Ueber
        # den Index interpoliert verschoebe sich das Dickenmaximum um rund
        # 5 % Sehnenanteil zur Vorderkante, mit bis zu 7,5 % lokalem Fehler.
        z_v = (1 - w) * vorl.z[k0] + w * vorl.z[k1]
        m_v = (z_v - z_v[0]) / (z_v[-1] - z_v[0])
        t_n[:, j] = np.interp(M[:, j], m_v, dick)
    t_n[:le] = 0.0
    t_n[te + 1:] = 0.0

    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    # Eintrittsdrall je Spannweite -- bei "freiwirbel" ein konstantes Feld und
    # damit gleichwertig zum frueheren Skalar
    rcu = drall.profil(mesh.r[le], bp.rcu_ein)

    def _rechnen(rcu_profil):
        ext = bel.als_spanwise().normalized(M, S, rcu_profil, axis=0)
        ext[:le] = 0.0
        ext[te + 1:] = 0.0
        swirl = idx.swirl_from_extraction(ext, M, rcu_profil, axis=0)
        erg = idx.run_design(mesh, swirl, t_n, np.zeros(opt.n_eta), bp.b, bp.omega,
                             bp.q, le_index=le, te_index=te,
                             n_harmonics=opt.n_harmonics,
                             max_iterations=opt.max_iterations,
                             smoothing=opt.glaettung,
                             reference_normalisation=opt.referenz_normierung,
                             free_vorticity=drall.aktiviert_wirbelmodell)
        return ext, swirl, erg

    ext, swirl, erg = _rechnen(rcu)

    # Bei spannweitig veraenderlichem Drall stellt sich ueber das radiale
    # Gleichgewicht eine ungleiche Meridianverteilung ein -- bei r*c_theta ~ r
    # schwankt c_z um 95 % ueber die Spannweite. Die erste Normierung nahm c_m
    # als konstant an und trifft die geforderte Leistung deshalb um mehrere
    # Prozent daneben. Ein zweiter Durchlauf mit der **tatsaechlichen**
    # Durchflussgewichtung korrigiert das. Beim Freiwirbel ist das Profil
    # konstant und der Schritt entfaellt -- MHN-1680 rechnet unveraendert.
    if float(np.ptp(rcu)) > 1e-12 * abs(bp.rcu_ein):
        # Mit aktivem Wirbelmodell verschiebt sich die Durchflussgewichtung
        # in jeder Runde mit (Stufe-A-Umverteilung von c_z); eine Runde laesst
        # dann noch ~1 % Leistungsfehler stehen -- iterieren bis < 0,1 %.
        # Der Exponent-Diagnosepfad bleibt bei einer Runde (dokumentierte
        # Basismessungen, Befund 4).
        runden = 3 if drall.aktiviert_wirbelmodell else 1
        for _ in range(runden):
            g = erg.mean.c_z[le] * erg.blockage[le] * mesh.r[le]
            ist = float(np.trapezoid(rcu * g, mesh.eta)
                        / np.trapezoid(g, mesh.eta))
            if ist <= 0.0 or abs(ist / bp.rcu_ein - 1.0) < 1e-3:
                break
            rcu = rcu * (bp.rcu_ein / ist)
            ext, swirl, erg = _rechnen(rcu)

    c_r_bl, c_z_bl = idx.physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)
    ber = np.zeros(mesh.shape, bool)
    ber[le:te + 1] = True
    dp = idx.pressure_difference(mesh, swirl, erg.mean.c_r, erg.mean.c_z,
                                 c_r_bl, c_z_bl, erg.blockage, bp.b, RHO,
                                 blade_region=ber)
    md = idx.torque_from_pressure(mesh, dp, bp.b, le, te)
    # Zerlegung (Befund 4): dp ist linear in den Geschwindigkeiten, der
    # mittlere Anteil laesst sich also getrennt integrieren; der periodische
    # ist die Differenz. Nur der mittlere Anteil muss die Drallbilanz treffen.
    dp_mittel = idx.pressure_difference(mesh, swirl, erg.mean.c_r,
                                        erg.mean.c_z, np.zeros(mesh.shape),
                                        np.zeros(mesh.shape), erg.blockage,
                                        bp.b, RHO, blade_region=ber)
    md_mittel = idx.torque_from_pressure(mesh, dp_mittel, bp.b, le, te)
    # Die Drallbilanz braucht **durchflussgewichtete** Mittelwerte. Ein
    # arithmetisches Spannweitenmittel ist nur bei konstantem Drall richtig und
    # verfaelscht das Moment, sobald r*c_theta ueber die Spannweite veraendert
    # wird. Gewichtet wird mit dPsi -- dem tatsaechlichen Volumenstrom
    # zwischen zwei Eta-Knoten; Versperrung und Schraeglage der Linie stecken
    # vollstaendig in Psi. Mit dieser Gewichtung zerfaellt das Randintegral
    # der Stromfunktions-Identitaet exakt (Befund 4). Bei konstantem Drall
    # (Freiwirbel) ist sie mit jeder Gewichtung identisch -- MHN-1680
    # rechnet unveraendert.
    def _mittel(feld, i):
        dpsi = np.diff(erg.mean.psi[i])
        werte = 0.5 * (feld[i, 1:] + feld[i, :-1])
        return float(np.sum(werte * dpsi) / np.sum(dpsi))

    me = idx.torque_from_euler(RHO, bp.q, _mittel(swirl, le), _mittel(swirl, te))

    # Umfangsdicke aus Normaldicke und Neigung der Skelettflaeche (LA20 Gl. 25).
    # Der Loeser rechnet sie intern fuer die Versperrung, gibt sie aber nicht
    # heraus; fuer die Schaufelflaechen wird sie hier noch einmal gebildet.
    t_th = idx.tangential_thickness(t_n, mesh.r, mesh.metric,
                                    d1(erg.f, mesh.xi, axis=0),
                                    d1(erg.f, mesh.eta, axis=1))
    return Ergebnis(bp, opt, mesh, erg, le, te, t_n, t_th, swirl, ext,
                    vorl, span_v, dp, md, me,
                    moment_druck_mittel=md_mittel,
                    moment_druck_periodisch=md - md_mittel)


def schaufelflaechen(e: Ergebnis):
    """Druck- und Saugseite als BladeSurfaces (r, z, theta je Seite)."""
    return idx.build_blade(e.mesh, e.erg.f, e.t_theta, e.le, e.te, n_blades=e.bp.b)


# ------------------------------------------------------------------ Ausgabe

def als_rtzt(e: Ergebnis, n_sections: int = 20, n_points: int = 120) -> RtztBlade:
    """In der Konvention der Vorlagedatei: z faellt stromab, theta wie dort."""
    span = np.linspace(0.0, 1.0, n_sections)
    xi_bl = e.mesh.xi[e.le:e.te + 1]
    xq = np.linspace(xi_bl[0], xi_bl[-1], n_points)
    r = np.empty((n_sections, n_points))
    th, z, t = np.empty_like(r), np.empty_like(r), np.empty_like(r)
    for k, s in enumerate(span):
        j = s * (e.mesh.shape[1] - 1)
        j0, j1 = int(np.floor(j)), min(int(np.ceil(j)), e.mesh.shape[1] - 1)
        w = j - j0

        def hole(f, j0=j0, j1=j1, w=w):
            return (1 - w) * f[e.le:e.te + 1, j0] + w * f[e.le:e.te + 1, j1]

        r[k] = np.interp(xq, xi_bl, hole(e.mesh.r))
        z[k] = -np.interp(xq, xi_bl, hole(e.mesh.z))
        th[k] = np.interp(xq, xi_bl, hole(e.erg.f))
        t[k] = np.interp(xq, xi_bl, hole(e.t_n))
    return RtztBlade(span=span, r=r, theta=th, z=z, thickness=t)


def _csv(pfad, kopf, spalten, fmt="%.6f"):
    daten = np.column_stack(spalten)
    with open(pfad, "w", encoding="utf-8", newline="\n") as f:
        f.write(kopf + "\n")
        for zeile in daten:
            f.write(",".join(fmt % v for v in zeile) + "\n")
    return pfad


def cfd_paket(e: Ergebnis, ordner: str, stamm: str = "entwurf") -> list[str]:
    """Schaufel, Kanalkontur, Eintrittsprofil und Sollverteilungen schreiben."""
    os.makedirs(ordner, exist_ok=True)
    bp, mesh = e.bp, e.mesh
    raus = [write_rtzt(als_rtzt(e), os.path.join(ordner, stamm + ".rtzt"))]

    zd = -mesh.z
    raus.append(_csv(
        os.path.join(ordner, stamm + "_kanal.csv"),
        "# Kanalkontur, Konvention der .rtzt-Datei (z faellt stromab)\n"
        "# z_nabe_m,r_nabe_m,z_kranz_m,r_kranz_m",
        (zd[:, 0], mesh.r[:, 0], zd[:, -1], mesh.r[:, -1])))

    r_ein = np.linspace(bp.r_h, bp.r_a, 41)
    raus.append(_csv(
        os.path.join(ordner, stamm + "_eintritt.csv"),
        "# Eintrittsrandbedingung, Freiwirbel r*c_theta = %.6f m2/s\n"
        "# r_m,c_meridian_ms,c_theta_ms,rc_theta_m2s" % bp.rcu_ein,
        (r_ein, bp.c_m * np.ones_like(r_ein), bp.rcu_ein / r_ein,
         bp.rcu_ein * np.ones_like(r_ein))))

    r_te = mesh.r[e.te]
    raus.append(_csv(
        os.path.join(ordner, stamm + "_vorhersage.csv"),
        "# Sollverteilung hinter der Hinterkante, umfangsgemittelt\n"
        "# r_m,rc_theta_m2s,c_theta_ms,c_meridian_ms",
        (r_te, e.swirl[e.te], e.swirl[e.te] / r_te, e.erg.mean.c_z[e.te])))

    mh = np.linspace(0.0, 1.0, e.te - e.le + 1)
    sp = [(0, "nabe"), (mesh.shape[1] // 2, "mitte"), (mesh.shape[1] - 1, "kranz")]
    spalten = [mh]
    for j, _ in sp:
        spalten += [e.swirl[e.le:e.te + 1, j], e.dp[e.le:e.te + 1, j]]
    raus.append(_csv(
        os.path.join(ordner, stamm + "_belastung.csv"),
        "# vorgegebener Drall- und Druckverlauf ueber der Sehne\n# mhat,"
        + ",".join("rc_theta_%s_m2s,dp_%s_Pa" % (n, n) for _, n in sp), spalten))
    return raus
