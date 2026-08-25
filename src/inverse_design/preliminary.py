"""Schicht 0 -- Vorauslegung: Kantenlage aus dem Schaufelspannwinkel.

Wofuer
------
Die Kantenlage -- wo Vorder- und Hinterkante im Meridiankanal sitzen -- war
bisher eine Erbschaft der Vorlageschaufel. Dieses Modul rechnet sie statt dessen
aus dem **Schaufelspannwinkel** phi_r und den Geschwindigkeitsdreiecken.

Der tragende Zusammenhang
-------------------------
Im abgewickelten Zylinderschnitt hat die Sehne die Komponenten Meridianlaenge
und Umfangserstreckung r*phi_r. Misst man den Staffelungswinkel beta gegen die
**Umfangsrichtung**, so ist

    r * phi_r = l * cos(beta)          l   = wahre Sehne
    l_m       = l * sin(beta)          l_m = Meridianprojektion

und damit

    l   = phi_r * r / cos(beta)                         (A)
    l_m = phi_r * r * tan(beta)                         (B)

Setzt man fuer beta den Winkel der **mittleren Relativstroemung** ein,

    w_theta,unendlich = omega*r - (r*c_theta,ein + r*c_theta,aus) / (2*r)
    beta_unendlich    = arctan( c_m / w_theta,unendlich )

dann ist (A) **identisch** mit der Aussage, dass die Schaufel der mittleren
Relativstroemung folgt -- die schaufelkongruente Naeherung. Nachrechnen:
Delta(theta) = Integral (c_theta - omega*r) / (r * c_m) dm ueber die Sehne
ergibt fuer den Mittelwert gerade l_m * (u - c_theta_quer) / (r * c_m), und
das ist wegen tan(beta) = c_m / (u - c_theta_quer) genau (B).

**Konsequenz, die festgehalten gehoert:** Sehnenlaenge und Umschlingung sind
**nicht unabhaengig**. Wer phi_r vorgibt, bekommt die Sehne; wer die Sehne
vorgibt, bekommt phi_r. Beides zusammen ist ueberbestimmt.

Herkunft und Grenzen
--------------------
Die Beziehung steht als Gl. (9) in MATEC Web Conf. 369, 01008 (2022), dort
eingebettet in die Voznesensky-Formelkette. **Sie selbst ist reine Geometrie und
damit uneingeschraenkt gueltig**; die *empirischen* Teile jener Quelle (Gl. 2,
Gl. 5 und das phi_r-Nomogramm Fig. 4) sind dagegen Axialpumpen-Korrelationen und
fuer Wasserturbinen nicht anwendbar -- siehe
`Literatur/Kaplan_Auslegung/README.md` und
`Referenz/_phase1/vergleich_meridian.py`.

Deshalb liefert dieses Modul **keinen** Wert fuer phi_r. Er ist eine Eingabe.
Als Anhalt dient :func:`span_angle_of_blade`, die ihn an einer gebauten Schaufel
misst -- fuer die Vorlage MHN1550 sind das 66,5 Grad im Mittel.

Winkelkonvention -- Fallstrick
------------------------------
``beta`` ist hier durchgaengig **gegen die Umfangsrichtung** gemessen, wie in
der Quelle. Der uebrige Code des Projekts (``geometry.blade_angle``,
``rtzt.RtztBlade.blade_angle``) misst **gegen den Meridian**. Die beiden
ergaenzen sich zu 90 Grad. Wer das verwechselt, bekommt Sehnenlaengen, die um
den Faktor tan^2 danebenliegen -- an der Nabe dieser Maschine ein Faktor 2.

Winkel ueber 90 Grad -- ausdruecklich zulaessig
-----------------------------------------------
**Die Stroemungswinkel beta_1 und beta_2 duerfen jeden Wert annehmen, auch ueber
90 Grad.** Das ist an der Nabe von Axialturbinen der Normalfall und kein
Fehlerzustand: sobald c_theta,ein groesser als die Umfangsgeschwindigkeit u ist,
eilt die Absolutstroemung der Schaufel voraus, die relative Umfangskomponente
kehrt ihr Vorzeichen um und beta_1 wird stumpf. Beispiel aus diesem Projekt:
bei D_a = 2,4 m, n = 160 min^-1, H = 14 m, Q = 17 m^3/s ist an der Nabe
c_theta,ein / u = 1,54 und damit **beta_1 = 136 Grad** -- eine reale, sehr stark
umlenkende Nabe. Dieses Modul prueft beta_1 und beta_2 **nicht** und begrenzt
sie nicht.

Was tatsaechlich eine Grenze hat, ist etwas anderes:

* **beta_unendlich = 90 Grad** ist eine Singularitaet **der Naeherung**, nicht
  der Stroemung. Dort steht die mittlere Relativstroemung rein meridional; eine
  schaufelkongruente Schaufel haette dann keine Umschlingung, und (A) laeuft
  gegen unendlich. Jenseits davon kehrt die Umschlingungsrichtung um. Der Loeser
  selbst kennt diese Grenze nicht -- sie betrifft allein diese Abschaetzung.
* Der **erreichbare Umlenkbereich eines Gitters**. Nicht der Winkel ist die
  Schranke, sondern die Solidity, die er verlangt. Am genannten Beispiel fordert
  die Nabe l/t = 2,8 -- die Schaufeln muessten sich nahezu dreifach ueberlappen.
  Mit groesserer Nabe (Nabenverhaeltnis 0,66) faellt derselbe Fall auf l/t = 1,4
  und wird darstellbar.

Wer eine Auslegung als undurchfuehrbar einstuft, muss also die **Solidity**
anfuehren, nicht den Stroemungswinkel.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "relative_flow_angle",
    "chord_from_span_angle",
    "span_angle_from_chord",
    "span_angle_of_blade",
    "edge_fractions",
]


def relative_flow_angle(
    r: np.ndarray, c_m: np.ndarray | float, omega: float,
    swirl_in: np.ndarray | float, swirl_out: np.ndarray | float = 0.0,
) -> np.ndarray:
    """Winkel der mittleren Relativstroemung, **gegen die Umfangsrichtung** [rad].

    ``swirl_in`` und ``swirl_out`` sind Drallwerte r*c_theta [m^2/s], nicht
    Geschwindigkeiten -- dieselbe Groesse, die das Verfahren als Belastung
    vorgibt.
    """
    r = np.asarray(r, dtype=float)
    if np.any(r <= 0.0):
        raise ValueError("Radius muss positiv sein")
    c_theta_quer = 0.5 * (np.asarray(swirl_in, float) + np.asarray(swirl_out, float)) / r
    w_theta = omega * r - c_theta_quer
    return np.arctan2(np.asarray(c_m, dtype=float), w_theta)


def chord_from_span_angle(
    r: np.ndarray, phi_r_deg: float | np.ndarray, c_m: np.ndarray | float,
    omega: float, swirl_in: np.ndarray | float, swirl_out: np.ndarray | float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sehnenlaenge aus dem Spannwinkel, Gl. (A) und (B) im Modulkopf.

    Rueckgabe: ``(sehne, meridianprojektion, beta)`` -- Laengen in m, Winkel in
    rad gegen die Umfangsrichtung.

    Die Meridianprojektion ist die Groesse, die weiterverwendet wird: sie laesst
    sich unmittelbar in Bogenlaengenanteile umrechnen und bleibt damit auch auf
    gekruemmter Kontur richtig.
    """
    r = np.asarray(r, dtype=float)
    phi = np.radians(np.asarray(phi_r_deg, dtype=float))
    if np.any(phi <= 0.0):
        raise ValueError("Spannwinkel muss positiv sein")
    beta = relative_flow_angle(r, c_m, omega, swirl_in, swirl_out)
    if np.any(np.cos(beta) <= 0.0):
        raise ValueError(
            "mittlere Relativstroemung steht meridional oder laeuft der Schaufel "
            "voraus (beta_unendlich >= 90 Grad): die schaufelkongruente Naeherung "
            "traegt hier nicht, die Umschlingungsrichtung kehrt um. Das ist eine "
            "Grenze **dieser Abschaetzung**, nicht des Verfahrens -- die Kantenlage "
            "muss dann anders vorgegeben werden. Einzelwinkel beta_1 und beta_2 "
            "duerfen dagegen ueber 90 Grad liegen und werden nicht geprueft.")
    return phi * r / np.cos(beta), phi * r * np.tan(beta), beta


def span_angle_from_chord(
    r: np.ndarray, meridional_chord: np.ndarray, c_m: np.ndarray | float,
    omega: float, swirl_in: np.ndarray | float, swirl_out: np.ndarray | float = 0.0,
) -> np.ndarray:
    """Umkehrung von :func:`chord_from_span_angle`: Spannwinkel [Grad] aus der Sehne.

    Damit laesst sich aus einer vorhandenen Kantenlage der zugehoerige
    Spannwinkel ablesen -- die Bruecke von der Vorlageschaufel zur Vorgabe.
    """
    r = np.asarray(r, dtype=float)
    beta = relative_flow_angle(r, c_m, omega, swirl_in, swirl_out)
    return np.degrees(np.asarray(meridional_chord, float) / (r * np.tan(beta)))


def span_angle_of_blade(theta: np.ndarray) -> np.ndarray:
    """Ueberstrichener Umfangswinkel je Schnitt [Grad], rein geometrisch.

    ``theta`` ist die Umschlingung der Mittelflaeche, Form (n_schnitte, n_punkte)
    -- also genau das Feld aus einer `.rtzt`-Datei. Der Spannwinkel ist der
    Betrag der Differenz zwischen Hinter- und Vorderkante.
    """
    t = np.asarray(theta, dtype=float)
    if t.ndim != 2:
        raise ValueError("theta muss die Form (n_schnitte, n_punkte) haben")
    return np.degrees(np.abs(t[:, -1] - t[:, 0]))


def edge_fractions(
    meridional_chord: np.ndarray, arclength: np.ndarray,
    te_fraction: float | np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Kantenlage als Bogenlaengenanteile -- die Schnittstelle zu `bladed_mesh`.

    Die **Hinterkante wird vorgegeben**, die Vorderkante folgt aus der
    Sehnenlaenge. Grund: an der gebauten Vorlage MHN1550 ist die Hinterkante
    praktisch radial (Spanne 4,4 % der mittleren Axialsehne), die Vorderkante
    dagegen stark gepfeilt (41,7 %). Die Pfeilung ist also **kein eigener
    Entwurfsparameter**, sondern faellt aus der Sehnenverteilung heraus, sobald
    man die Hinterkante festlegt.

    ``arclength`` ist die meridionale Gesamtlaenge des Rechengebiets je
    Spannweite. Rueckgabe: ``(le_fraction, te_fraction)``.
    """
    lm = np.asarray(meridional_chord, dtype=float)
    L = np.asarray(arclength, dtype=float)
    if np.any(L <= 0.0):
        raise ValueError("Bogenlaenge muss positiv sein")
    tef = np.broadcast_to(np.asarray(te_fraction, dtype=float), lm.shape).astype(float)
    lef = tef - lm / L
    if np.any(lef <= 0.0):
        raise ValueError(
            "Vorderkante liegt vor dem Rechengebiet -- Spannwinkel zu gross, "
            "Hinterkante zu weit stromauf oder Vorlauf zu kurz")
    if np.any(tef > 1.0):
        raise ValueError("Hinterkante liegt hinter dem Rechengebiet")
    return lef, tef
