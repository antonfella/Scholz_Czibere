"""(Q, H, n) -> Meridianschnitt -> 3D-Schaufel, mit so wenig Vorgaben wie moeglich.

Die Kette
---------
1. **D_a** aus der de-Siervo-Korrelation (k_u ueber n_s) -- an MHN-1680 auf
   +1,1 % verifiziert, Digitalisat und Pruefung in
   `Literatur/Kaplan_Auslegung/DESIERVO_GLEICHUNGEN.md`.
2. **Nabenverhaeltnis** nu = 0,45 als Hausstandard: beide gebauten Maschinen
   des Anwenders haben 0,45 unabhaengig von n_s. Die Korrelationswerte
   (de Siervo, Nechleba) werden nur als Kontext ausgewiesen.
3. **Schaufelzahl und Spannwinkel** aus einer Auftriebsbeiwert-Vorgabe je
   Spannweite. Physikalischer Kern: an jedem Radius ist das Produkt

       (l/t) * c_L = 2 * Delta(w_theta) / w_inf

   durch den Betriebspunkt **festgelegt** -- waehlbar ist nur, wie es sich auf
   Ueberdeckung (l/t) und Auftrieb (c_L) verteilt. Genau das ist der eine
   Freiheitsgrad, der nach Belastung + Q uebrig bleibt (der axiale Abstand);
   die c_L-Vorgabe schliesst ihn. Kleinste Schaufelzahl, deren Naben-
   Spannwinkel unter der Kappe bleibt.
4. **Kantenlage** aus dem Spannwinkelprofil (Dreier-Tupel, glatt geblendet --
   `kern.Kanten`), Hinterkante radial, Vorderkante folgt (Pfeilung faellt
   heraus).
5. **Meridian** zylindrisch (feste Axialschaufel, Nechleba-Auswertung),
   **Belastung** der begruendete Standardsatz, **Dicke** aus der Vorlage
   skaliert (dokumentierte Restabhaengigkeit, Luecke 2.2).
6. Inversverfahren (`kern.entwerfen`) -> Mittelflaeche, Schaufelseiten,
   Kennzahlen, auf Wunsch Export als .rtzt + CFD-CSV.

Was weiterhin Annahme ist: eta_h = 0,92 (D12), Belastungssatz, c_L-Ziele,
nu = 0,45. Alles davon ist als Argument ueberschreibbar -- Vorgabepflicht
besteht nur fuer Q, H, n.

Aufruf:  python Referenz/_vorauslegung/vorauslegung.py H Q n
         [--stufe grob|mittel|fein] [--export ORDNER] [--nu X] [--b N]
         [--entlastung A] [--breite W]

``--entlastung A`` (0 < A < 1) aktiviert die Modellerweiterung freie
Wirbelstaerke (Stufe A, Secondary-Flow-Approximation): Eintrittsdrall in
der nabenseitigen Entlastungszone um den Faktor (1-A) abgesenkt
(`kern.Drall("nabenentlastung")`), c_L-Regel und Kantenlage mit lokalem
Drall und lokalem c_m aus dem radialen Gleichgewicht, Waechter fuer
Naben-Solidity (c_th/u < 1) und Abstroem-Rueckstroemung am Kranz
(Befund-5-Grenze). ``--breite W`` (0,1..1, Vorgabe 0,4) ist der
Spannweitenanteil der Entlastungszone; oberhalb bleibt das Profil auf dem
Aussenniveau (~ Freiwirbel) -- W = 1 ist die Vollspannweiten-Rampe des
K5-Erstentwurfs (Kranz-Ueberlast, invertierte Umschlingung).
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
sys.path.insert(0, os.path.join(_HIER, "..", "..", "app"))

from desiervo import hauptabmessungen  # noqa: E402
from kern import (  # noqa: E402
    VORLAGE_STANDARD, Belastung, Betriebspunkt, Drall, Kanten, Rechenoptionen,
    cfd_paket, entwerfen, vorlage_laden,
)
from inverse_design.vortex import ConvectedSwirl, fully_developed_psi  # noqa: E402

G = 9.806

# Auftriebsbeiwert-Ziele (Nabe, Mitte, Kranz). Die Nabe traegt bei kleinem
# Nabenverhaeltnis fast die ganze Arbeit; 1,2 ist ein aggressives, aber
# gaengiges Ziel fuer gewoelbte Nabenprofile. Zum Vergleich: die gebaute
# MHN-1680 liegt an der Nabe bei bequemen 0,75 -- dieselbe Vorgabe waere bei
# hoeherer Fallhoehe aber nicht baubar (Solidity > 5). Die Ziele sind eine
# Entwurfswahl, keine Rechnung, und deshalb ueberschreibbar.
CL_ZIEL = (1.2, 0.9, 0.65)
PHI_KAPPE_GRAD = 100.0     # oberhalb wird die Nabenumschlingung unpraktikabel
B_KANDIDATEN = range(4, 11)


def spannwinkel_aus_cl(r, c_m, omega, rcu, t, cl):
    """Spannwinkel [Grad], der am Radius r das c_L-Ziel trifft.

    Schaufelkongruente Groessen: Delta(w_theta) = rcu/r (drallfreier Austritt),
    w_inf aus der mittleren Relativstroemung. c_L = 2*Dw/( (l/t)*w_inf )
    nach l aufgeloest, dann phi_r = l*cos(beta_inf)/r.

    ``rcu`` und ``c_m`` sind die **lokalen** Werte am Radius r -- bei
    spannweitig veraenderlichem Drall (Nabenentlastung) liefert
    :func:`zustrom_zustand` beides konsistent aus dem radialen
    Gleichgewicht.
    """
    dw = rcu / r
    beta = math.atan2(c_m, omega * r - 0.5 * rcu / r)
    w_inf = c_m / math.sin(beta)
    l = 2.0 * dw * t / (cl * w_inf)
    return math.degrees(l * math.cos(beta) / r), l / t


def zustrom_zustand(bp: Betriebspunkt, drall: Drall, n_r: int = 201):
    """Zustroem- und Abstroemzustand der Stufe A aus dem 1D-Gleichgewicht.

    Liefert (r, rcu(r), c_m_ein(r), c_m_aus(r)). Bei veraenderlichem Drall
    ist die Meridiangeschwindigkeit nicht gleichfoermig: das radiale
    Gleichgewicht (Gl. 10.3 der Herleitung) verlangt stromauf das voll
    ausgebildete Profil zu s_in(psi), stromab das Scherprofil zu
    H'(psi) = -omega*s_in'(psi). Genau diese Profile setzt auch
    `run_design(free_vorticity=True)` als Randwerte -- die Vorauslegung
    rechnet also mit denselben Groessen wie der Loeser.

    Die Kopplung s_in(psi) <-> psi(r) wird mit einer Fixpunktrunde
    aufgeloest (Start: Gleichstrom-Profil psi ~ r^2); fuer die
    Vorauslegungsgenauigkeit (Spannwinkel auf ~10 %) ist das mehr als
    ausreichend.

    **Befund-5-Waechter:** ein nicht monotones Abstroemprofil heisst
    Rueckstroemung am Kranz -- die Entlastung ueberschreitet die
    Stufe-A-Grenze; gemeldet als ValueError.
    """
    r = np.linspace(bp.r_h, bp.r_a, n_r)
    psi_b = bp.q / (2.0 * math.pi)
    rcu = drall.profil(r, bp.rcu_ein)

    psi = psi_b * (r**2 - r[0] ** 2) / (r[-1] ** 2 - r[0] ** 2)
    for _ in range(2):
        dist = ConvectedSwirl(psi, rcu)
        psi = fully_developed_psi(
            r, lambda rr, p: -dist(p) * dist.d(p), psi_b)
    psi_aus = fully_developed_psi(
        r, lambda rr, p: -rr**2 * bp.omega * dist.d(p), psi_b)
    if np.any(np.diff(psi_aus) < 0.0):
        raise ValueError(
            "Abstroemprofil nicht monoton (Rueckstroemung am Kranz): "
            "Entlastung ueberschreitet die Stufe-A-Grenze (Befund 5)")

    c_m_ein = np.gradient(psi, r, edge_order=2) / r
    c_m_aus = np.gradient(psi_aus, r, edge_order=2) / r
    return r, rcu, c_m_ein, c_m_aus


def kette(h: float, q: float, n_rpm: float, *, nu: float = 0.45,
          eta_h: float = 0.92, b_fest: int | None = None,
          cl_ziel=CL_ZIEL, stufe: str = "grob",
          entlastung: float | None = None,
          breite: float = 0.4,
          belastung: Belastung | None = None):
    """Die volle Kette. Gibt (Ergebnis, Protokollzeilen) zurueck.

    ``entlastung`` aktiviert die Modellerweiterung (Stufe A): der
    Eintrittsdrall wird zur Nabe hin abgesenkt (`kern.Drall("nabenentlastung")`,
    Randabflachung K6), die c_L-Regel wird mit dem **lokalen** Drall und der
    **lokalen** Meridiangeschwindigkeit aus dem radialen Gleichgewicht
    ausgewertet, und `entwerfen` rechnet mit aktivem Wirbelmodell.
    ``None`` ist der bisherige Freiwirbelpfad, unveraendert.
    """
    prot = []

    def say(zeile: str) -> None:
        print(zeile, flush=True)
        prot.append(zeile)

    # -- Schritt 1: Hauptabmessungen
    vor = hauptabmessungen(h, q, n_rpm)
    d_a = vor.d_m_aussen
    say(f"D_a = {d_a:.3f} m (de Siervo, k_u = {vor.k_u:.3f}, n_s = {vor.n_s:.0f})")
    say(f"nu  = {nu:.3f} (Hausstandard; Korrelationen: de Siervo {vor.nu_desiervo:.3f}, "
        f"Nechleba {vor.nu_nechleba:.3f})")

    bp = Betriebspunkt(d_a=d_a, nu=nu, n_rpm=n_rpm, h=h, q=q, b=6, eta_h=eta_h)

    # -- Schritt 2: lokaler Zustroemzustand (Drallprofil + radiales Gleichgewicht)
    # Voreinstellung breite = 0,4: Entlastungszone im nabenseitigen Drittel
    # bis Zweifünftel der Spannweite -- das Solidity-Problem (Befund 1) sitzt
    # nur dort. Eine Vollspannweiten-Rampe (breite = 1) schiebt nach der
    # Normierung Arbeit ueber das Freiwirbelniveau an den Kranz (K5-Erst-
    # entwurf: +17 %, Umschlingung invertiert) -- als Option erhalten, aber
    # nicht die Vorgabe.
    drall = (Drall("nabenentlastung", entlastung=float(entlastung),
                   breite=float(breite))
             if entlastung else Drall())
    r3 = np.array([bp.r_h, 0.5 * (bp.r_h + bp.r_a), bp.r_a])
    if entlastung:
        r_fein, rcu_fein, cm_ein_fein, cm_aus_fein = zustrom_zustand(bp, drall)
        rcu3 = np.interp(r3, r_fein, rcu_fein)
        cm_ein3 = np.interp(r3, r_fein, cm_ein_fein)
        cm_aus3 = np.interp(r3, r_fein, cm_aus_fein)
        # Fuer w_inf zaehlt die Stroemung ueber die Sehne, nicht nur der
        # Eintritt: die Stufe-A-Umverteilung beschleunigt die Nabe und
        # bremst den Kranz von Ein- zu Austritt erheblich (Faktor ~2 bei
        # a ~ 0,45) -- gemittelt wird deshalb zwischen beiden Zustaenden.
        cm3 = 0.5 * (cm_ein3 + cm_aus3)
        say(f"Nabenentlastung a = {entlastung:.2f}: rcu (N/M/K) = "
            f"{rcu3[0]:.2f}/{rcu3[1]:.2f}/{rcu3[2]:.2f} m2/s")
        say(f"  c_m Zustroem {cm_ein3[0]:.2f}/{cm_ein3[1]:.2f}/{cm_ein3[2]:.2f}, "
            f"Abstroem {cm_aus3[0]:.2f}/{cm_aus3[1]:.2f}/{cm_aus3[2]:.2f}, "
            f"Sehnenmittel {cm3[0]:.2f}/{cm3[1]:.2f}/{cm3[2]:.2f} m/s")
        say(f"  Waechter: c_th/u Nabe = {rcu3[0] / r3[0] / (bp.omega * r3[0]):.2f} "
            f"(Warnschwelle 1); Abstroem-c_z Nabe/Kranz = "
            f"{cm_aus_fein[0]:.2f}/{cm_aus_fein[-1]:.2f} m/s (Befund-5-Grenze: > 0)")
        # Austrittszustand (K5): die Stufe-A-Abstroemung ist drallfrei, aber
        # geschert -- ihr kinetischer Mehrgehalt gegenueber Gleichstrom ist
        # der Preis der Entlastung (gleicht sich im Saugrohr aus, D14).
        e_aus = float(np.trapezoid(0.5 * cm_aus_fein**3 * r_fein, r_fein)
                      / np.trapezoid(cm_aus_fein * r_fein, r_fein))
        zuschlag = (e_aus - 0.5 * bp.c_m**2) / (G * h)
        say(f"  Austritt: drallfrei, geschert; kinetischer Mehrgehalt "
            f"(axial, vor Saugrohrmischung) = {100 * zuschlag:.2f} % von g*H")
    else:
        rcu3 = np.full(3, bp.rcu_ein)
        cm3 = np.full(3, bp.c_m)

    # -- Schritt 3: Schaufelzahl und Spannwinkelprofil aus den c_L-Zielen
    kenn = 2.0 * (rcu3[0] / r3[0]) / (cm3[0] / math.sin(
        math.atan2(cm3[0], bp.omega * r3[0] - 0.5 * rcu3[0] / r3[0])))
    say(f"Nabenkennzahl (l/t)*c_L = 2*Dw/w_inf = {kenn:.2f} "
        f"-- festgelegt durch Betriebspunkt und Drallprofil")

    # Die Kappe gilt an **allen** drei Stationen: beim Freiwirbel ist die
    # Nabe massgeblich, mit Nabenentlastung dreht sich das Problem um --
    # der Kranz uebernimmt Arbeit bei sinkendem c_m, und sein Spannwinkel
    # waechst ueber den der Nabe hinaus (beobachtet 30.08.2026 am H15-Fall:
    # phi Kranz 105 Grad bei phi Nabe 66 Grad und B = 4 ohne diese Regel).
    # Mit Entlastung faellt zusaetzlich der Naben-Zwang weg, der B beim
    # Freiwirbel nach oben treibt -- die Kappe allein liesse B = 4..5 zu,
    # deren VK-Stoeramplitude (~ Belastung je Schaufel ~ 1/B) das
    # Charakteristikenverfahren auf mittlerem Gitter reisst (gemessen
    # 30.08.2026: B = 5 bricht ab, B = 7/8 konvergiert). Untergrenze ist
    # deshalb der klassische Nechleba-Anhalt.
    b_start = (max(B_KANDIDATEN[0], math.ceil(vor.z_nechleba))
               if entlastung else B_KANDIDATEN[0])
    kandidaten = [b for b in B_KANDIDATEN if b >= b_start]
    wahl = None
    for b in ([b_fest] if b_fest else kandidaten):
        phi, lt = zip(*(spannwinkel_aus_cl(r, cm, bp.omega, rcu,
                                           2 * math.pi * r / b, cl)
                        for r, cm, rcu, cl in zip(r3, cm3, rcu3, cl_ziel)))
        if b_fest or max(phi) <= PHI_KAPPE_GRAD:
            wahl = (b, phi, lt)
            break
    if wahl is None:
        raise ValueError("keine Schaufelzahl haelt die Spannwinkel-Kappe ein -- "
                         "c_L-Ziele, Entlastung oder Nabenverhaeltnis pruefen")
    b, phi, lt = wahl
    bp.b = b
    say(f"B = {b} Schaufeln (kleinste mit max(phi) <= {PHI_KAPPE_GRAD:.0f} Grad; "
        f"Nechleba-Anhalt {vor.z_nechleba:.1f})")
    say("Spannwinkel (Nabe/Mitte/Kranz) = %.1f / %.1f / %.1f Grad  bei c_L-Ziel %s"
        % (*phi, str(cl_ziel)))
    say("Solidity l/t                  = %.2f / %.2f / %.2f" % lt)

    # -- Schritt 4: Hinterkantenlage so, dass die Vorderkante ins Gebiet passt.
    # Das Rechengebiet spannt `entwerfen` aus der Vorlagensehne auf; hier wird
    # dieselbe Konstruktion vorweggenommen, um hk_anteil zu setzen.
    vorl, _ = vorlage_laden(VORLAGE_STANDARD, bp.r_a)
    sehne_v = float(np.mean(vorl.z[:, -1] - vorl.z[:, 0]))
    L = 5.0 * sehne_v                       # 1,5 Vorlauf + Sehne + 2,5 Nachlauf
    # l_m = phi * r * tan(beta) mit tan(beta) = c_m / w_theta -- beta gegen die
    # Umfangsrichtung (Fallstrick im Modulkopf von `preliminary`!)
    lm3 = [math.radians(p) * r * cm / (bp.omega * r - 0.5 * rcu / r)
           for p, r, cm, rcu in zip(phi, r3, cm3, rcu3)]
    tef = float(np.clip(max(lm3) / L + 0.12, 0.30, 0.92))
    say(f"Meridian: zylindrisch, Gebietslaenge {L:.2f} m, "
        f"l_m (N/M/K) = {lm3[0]:.2f}/{lm3[1]:.2f}/{lm3[2]:.2f} m, HK-Anteil {tef:.2f}")

    kanten = Kanten(quelle="spannwinkel", phi_r_grad=tuple(phi), hk_anteil=tef)
    e = entwerfen(bp, belastung or Belastung(), Rechenoptionen.stufe(stufe),
                  kanten=kanten, drall=drall)

    k = e.kennzahlen
    say("")
    say(f"Entwurf ({stufe}): {'konvergiert' if k['konvergiert'] else 'NICHT konvergiert'} "
        f"nach {k['Durchlaeufe']} Durchlaeufen")
    say(f"  Moment Druck/Drall = {k['Moment (Druck) [Nm]']:.0f} / "
        f"{k['Moment (Drall) [Nm]']:.0f} Nm  (Waechter mittlerer Anteil "
        f"{k['Abweichung mittlerer Anteil [%]']:.2f} %, Linearisierungsrest "
        f"{k['Linearisierungsrest [%]']:+.2f} %)")
    say(f"  Leistung {k['Leistung [kW]']:.1f} kW, max|dp| {k['max |dp| [kPa]']:.1f} kPa, "
        f"Versperrung min {k['Versperrung min']:.3f}")
    say(f"  Austrittsdrall max {k['Austrittsdrall max']:.2e} m2/s")
    j0, j1, j2 = 0, e.mesh.shape[1] // 2, e.mesh.shape[1] - 1
    wrap = [math.degrees(abs(e.erg.f[e.te, j] - e.erg.f[e.le, j])) for j in (j0, j1, j2)]
    say("  Umschlingung fertig (N/M/K) = %.1f / %.1f / %.1f Grad" % tuple(wrap))
    return e, prot


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=")[0].lstrip("-"): (a.split("=")[1] if "=" in a else True)
            for a in sys.argv[1:] if a.startswith("--")}
    if len(args) < 3:
        print(__doc__)
        sys.exit(1)
    H, Q, N = (float(v) for v in args[:3])
    e, prot = kette(H, Q, N,
                    nu=float(opts.get("nu", 0.45)),
                    b_fest=int(opts["b"]) if "b" in opts else None,
                    stufe=str(opts.get("stufe", "grob")),
                    entlastung=(float(opts["entlastung"])
                                if "entlastung" in opts else None),
                    breite=float(opts.get("breite", 0.4)))
    if "export" in opts:
        ordner = str(opts["export"])
        dateien = cfd_paket(e, ordner, stamm="entwurf_H%gQ%gn%g" % (H, Q, N))
        print("\nExport:")
        for d in dateien:
            print(" ", d)
