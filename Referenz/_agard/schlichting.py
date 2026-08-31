"""Schlichting-Gitteranalyse nach AGARD-AG-220, Abschnitt 4.1.6.1 -- der
Schiedsrichter der Faktor-B-Frage.

Zweck
-----
Unabhaengige Analysemethode fuer das ebene Schaufelgitter: Wirbel- und
Quellbelegung als Glauert-Reihe, Tangentialbedingung an drei Aufpunkten,
zwei 6x6-Gleichungssysteme. Teilt mit dem Inversverfahren **keine einzige
Zwischengroesse** und taugt deshalb als Schiedsspruch (Bauplan:
`Referenz/AGARD_ABNAHME.md`).

Quelle und Transkription
------------------------
AGARD-AG-220 (Scholz/Klein 1977), Abschnitt 4.1.6.1. Fundstellen (PDF-Seite
= Scan in `ALT/_phase3_agard_scans/`):

* Gl. (4.75)  Skelettlinie   S227 (gedruckt 193)
* Gl. (4.76)  Dickenkontur   S228 (gedruckt 194)
* Identitaeten (4.72)-(4.74) S227
* Tafel 4.6   Koeffizienten  S230/S231 (S231 im Druck um 180 Grad gedreht)
* Tafel 4.7/4.8  Beispieldaten NACA 8410, t/l = 0,75, lambda = 30 Grad  S234
* Tafel 4.9   Zahlenmatrix samt Loesungen des Beispiels                 S235
* Sollwerte   c_A-Gerade, alpha* = 5,4 Grad, c_A* = 0,793,
              alpha_0 = -9,3 Grad                                       S233

Die Transkription wurde doppelt erfasst (unabhaengige Zweitlesung durch
getrennte Agenten, Diff) und dreistufig verifiziert -- siehe
:func:`verifikation`:

  (a) selbst aufgebaute Matrix gegen die Zahlenmatrix der Tafel 4.9,
  (b) Loesung der Tafel-4.9-Matrix gegen die Loesungszeilen der Tafel 4.9,
  (c) Endgroessen der eigenen Kette gegen die publizierten Beispielwerte.

Konventionen
------------
x laeuft ueber die Sehne von -l/2 bis +l/2; die Aufpunkte liegen nach
Gl. (4.65) bei x/l = -3/12, +1/12, +5/12, mit x/l = -(1/2) cos(theta).
Winkel alpha_inf ist gegen die Sehne gemessen. Die Abwindfunktionen w*
haengen nur von t/l, lambda und der Aufpunktlage ab, nicht vom Profil
(AGARD_ABNAHME.md, "guenstiger Umstand") -- fuer t/l = 0,75, lambda = 30 Grad
liefert Tafel 4.8 alle Werte fertig.

Bekannte Kleinst-Inkonsistenzen der gedruckten Tafeln (3. Nachkommastelle,
per Identitaet (4.72/4.73) pruefbar): qx2 = 0,195 gegen -gy2 = 0,198 am
Aufpunkt 1; qy2 = -0,267 gegen gx2 = -0,276 am Aufpunkt 2. Die Toleranzen
der Verifikation tragen dem Rechnung; auf die Endgroessen wirkt es unterhalb
der publizierten Rundung.

Errata der Quelle (29.08.2026 bei der Digitalisierung gefunden)
---------------------------------------------------------------
1. **Tafel 4.9, Zeile 5 (Dickenkontur, Aufpunkt 2), Spalte B0/2: gedruckt
   -0,1003, richtig -1,1003** -- die fuehrende 1 ist verloren. Dreifach
   belegt: (i) Tafel 4.6 druckt fuer diesen Eintrag die Konstante -1,1269
   ( = cot(theta/2) - 2 sin(theta) am Aufpunkt 2, numerisch exakt bestaetigt),
   dazu +dyd*(gy0-2gy1) = +0,0266; (ii) der Formelaufbau liefert -1,1003;
   (iii) nur mit -1,1003 reproduziert die Matrix die in Tafel 4.9 selbst
   abgedruckten Loesungen (siehe :func:`verifikation`, Ebene b).
2. **Tafel 4.8, Dickenkontur Aufpunkt 3, w*_qx3: als +0,0128 gelesen,
   richtig -0,0128.** Zwei unabhaengige Lesungen sahen +0,0128 (ein
   schwaches Minus im Mikrofilm ist plausibel); die Tafel-4.9-Eintraege
   [Skelett 3, B3] = 0,0131 und [Dicke 3, B3] = 0,9813 verlangen beide
   unabhaengig voneinander -0,0128.
3. **Vier Satzfehler in Tafel 4.6** (fuer diese Implementierung folgenlos,
   weil direkt aus Gl. (4.75)/(4.76) mit exakter Trigonometrie gebaut wird;
   von der unabhaengigen Zweitlesung bei starker Vergroesserung als
   Druck-, nicht Lesefehler eingestuft): (i) Aufpunkt 1 Skelett, A1-Spalte:
   "w*_gy1" statt w*_gx1 im dyf-Term; (ii) Aufpunkt 1 Dicke, B2-Spalte:
   Konstante "0,8860" statt sin(120 Grad) = 0,8660 (Ziffernvertauschung);
   (iii) Aufpunkt 3 Dicke, B3-Spalte: "dy_f/dx" statt dy_d/dx;
   (iv) Symmetriezeile (4.74), zweite Zeile: erstes Symbol "w*_gy" statt
   w*_gx. Alle vier sind durch den Treffer der eigenen Matrix gegen
   Tafel 4.9 (Ebene a) unabhaengig belegt.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

__all__ = ["GitterDaten", "Ergebnis", "NACA8410_BEISPIEL", "TAFEL_4_9",
           "aufpunkte", "matrix_aufbauen", "analysiere", "verifikation"]

# Aufpunkte nach Gl. (4.65): x/l, daraus theta ueber x/l = -(1/2) cos theta
PIVOT_X_L = (-3.0 / 12.0, 1.0 / 12.0, 5.0 / 12.0)


def aufpunkte() -> np.ndarray:
    """theta der drei Aufpunkte [rad]."""
    return np.arccos([-2.0 * x for x in PIVOT_X_L])


@dataclass(frozen=True)
class GitterDaten:
    """Eingaben der Analyse an den drei Aufpunkten.

    ``dyf``/``dyd``: Steigungen von Skelettlinie und Dickenkontur (Halbdicke).
    ``g``/``q``: Gitter-Abwindfunktionen w*_gamma bzw. w*_q; erster Index die
    Harmonische (g: 0,1,2; q: 0,2,3), zweiter der Aufpunkt. Fuer das
    Einzelprofil (t/l -> unendlich) sind alle w* null.
    """

    dyf: tuple[float, float, float]
    dyd: tuple[float, float, float]
    gy: tuple[tuple[float, float, float], ...]   # gy0, gy1, gy2
    gx: tuple[tuple[float, float, float], ...]   # gx0, gx1, gx2
    qy: tuple[tuple[float, float, float], ...]   # qy0, qy2, qy3
    qx: tuple[tuple[float, float, float], ...]   # qx0, qx2, qx3

    @staticmethod
    def einzelprofil(dyf, dyd) -> "GitterDaten":
        null = ((0.0,) * 3,) * 3
        return GitterDaten(tuple(dyf), tuple(dyd), null, null, null, null)


# Tafel 4.7/4.8 (S234): NACA 8410, t/l = 0,75, lambda = 30 Grad.
NACA8410_BEISPIEL = GitterDaten(
    dyf=(0.1500, -0.0815, -0.2296),
    dyd=(0.0210, -0.0661, -0.1058),
    gy=((0.005, -0.536, -0.982),
        (0.199, -0.067, -0.324),
        (-0.198, -0.198, -0.188)),
    gx=((-0.037, -0.629, -0.931),
        (0.239, -0.084, -0.363),
        (-0.223, -0.276, -0.155)),
    qy=((-0.516, -0.461, -0.205),
        (-0.223, -0.267, -0.155),
        (-0.0494, 0.0193, 0.0586)),
    qx=((0.393, 0.403, 0.333),
        (0.195, 0.194, 0.186),
        # qx3 am Aufpunkt 3: -0,0128 statt des gelesenen +0,0128 --
        # Erratum 2 im Modulkopf.
        (0.0008, -0.0027, -0.0128)),
)

# Tafel 4.9 (S235): Zahlenmatrix des Beispiels, rechte Seiten und Loesungen.
# Eintrag [4, 3] traegt Erratum 1 (gedruckt -0,1003, richtig -1,1003); der
# gedruckte Wert steht daneben, damit die Verifikation den Druckfehler belegt.
TAFEL_4_9_GEDRUCKT_43 = -0.1003
TAFEL_4_9_MATRIX = np.array([
    [-0.9893,  0.6627, -0.6645, -0.8748, -0.3281, -0.1994],
    [-1.5870, -0.2405, -1.1644, -0.3741, -0.1738, -0.0196],
    [-2.1960, -1.2403,  0.1648, -0.2811, -0.2012,  0.0131],
    [ 0.0008, -0.0050,  0.0047, -0.0082,  0.8618,  0.0],
    [-0.0416, -0.0055, -0.0176, -1.1003, -0.3156, -0.8763],
    [-0.0985, -0.0384, -0.0164, -0.7686, -0.9013,  0.9813],
])
TAFEL_4_9_LOESUNG_0 = np.array([-0.0699, 0.2988, 0.0775, 0.0702, 0.0264, -0.0224])
TAFEL_4_9_LOESUNG_A = np.array([0.7349, -0.4889, -0.0288, -0.0395, -0.0037, 0.0197])
TAFEL_4_9 = (TAFEL_4_9_MATRIX, TAFEL_4_9_LOESUNG_0, TAFEL_4_9_LOESUNG_A)


def matrix_aufbauen(d: GitterDaten) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """6x6-System nach Gl. (4.75)/(4.76) an den drei Aufpunkten.

    Unbekannte in der Reihenfolge (A0/2, A1/2, A2/2, B0/2, B2/2, B3/2);
    Zeilen 0..2 Skelettlinie, Zeilen 3..5 Dickenkontur. Rueckgabe
    ``(M, rhs_0, rhs_alpha)`` -- System 1 (Anstroemung sehnenparallel) und
    System 2 (Anteil proportional tan(alpha_inf), Gl. 4.77).
    """
    th = aufpunkte()
    m = np.zeros((6, 6))
    rhs0 = np.zeros(6)
    rhsa = np.zeros(6)
    gy0, gy1, gy2 = d.gy
    gx0, gx1, gx2 = d.gx
    qy0, qy2, qy3 = d.qy
    qx0, qx2, qx3 = d.qx

    for v in range(3):
        t = th[v]
        dyf, dyd = d.dyf[v], d.dyd[v]
        # Gl. (4.75) -- Skelettlinie
        m[v, 0] = -1.0 + gy0[v] - dyf * gx0[v]
        m[v, 1] = math.cos(t) + gy1[v] - dyf * gx1[v]
        m[v, 2] = math.cos(2 * t) + gy2[v] - dyf * gx2[v]
        m[v, 3] = qy0[v] - dyf * (1.0 + 2.0 * math.cos(t) + qx0[v])
        m[v, 4] = qy2[v] - dyf * (-math.cos(2 * t) + qx2[v])
        m[v, 5] = qy3[v] - dyf * (-math.cos(3 * t) + qx3[v])
        rhs0[v] = dyf
        rhsa[v] = -1.0
        # Gl. (4.76) -- Dickenkontur
        w = 3 + v
        m[w, 0] = -dyd * gx0[v]
        m[w, 1] = -dyd * gx1[v]
        m[w, 2] = -dyd * gx2[v]
        m[w, 3] = 1.0 / math.tan(0.5 * t) - 2.0 * math.sin(t) - dyd * qx0[v]
        m[w, 4] = math.sin(2 * t) - dyd * qx2[v]
        m[w, 5] = math.sin(3 * t) - dyd * qx3[v]
        rhs0[w] = dyd
        rhsa[w] = 0.0
    return m, rhs0, rhsa


@dataclass(frozen=True)
class Ergebnis:
    """Loesungen (Halbwerte A_n/2, B_n/2) und die Kenngroessen daraus."""

    x0: np.ndarray      # (A00/2, A10/2, A20/2, B00/2, B20/2, B30/2)
    xa: np.ndarray      # dito, Anteil proportional tan(alpha_inf)

    @property
    def c0(self) -> float:
        """Kosinus-Koeffizient der c_A-Geraden, Gl. (4.78)."""
        return float(self.x0[0] + 0.5 * self.x0[1])

    @property
    def ca(self) -> float:
        """Sinus-Koeffizient der c_A-Geraden, Gl. (4.78)."""
        return float(self.xa[0] + 0.5 * self.xa[1])

    def c_auftrieb(self, alpha_inf_grad: float) -> float:
        """c_A(alpha_inf) nach Gl. (4.78)."""
        a = math.radians(alpha_inf_grad)
        return 2.0 * math.pi * (self.c0 * math.cos(a) + self.ca * math.sin(a))

    @property
    def alpha_stossfrei_grad(self) -> float:
        """Stossfreier Eintritt, Gl. (4.83): tan(a*) = -A00/A0alpha."""
        return math.degrees(math.atan(-self.x0[0] / self.xa[0]))

    @property
    def c_auftrieb_stossfrei(self) -> float:
        """c_A am stossfreien Eintritt, Gl. (4.85)."""
        return math.pi * (self.x0[1] - (self.x0[0] / self.xa[0]) * self.xa[1])

    @property
    def alpha_null_grad(self) -> float:
        """Nullauftriebsrichtung, Gl. (4.86)."""
        return math.degrees(math.atan(
            -(self.x0[0] + 0.5 * self.x0[1]) / (self.xa[0] + 0.5 * self.xa[1])))


def analysiere(d: GitterDaten) -> Ergebnis:
    m, rhs0, rhsa = matrix_aufbauen(d)
    return Ergebnis(x0=np.linalg.solve(m, rhs0), xa=np.linalg.solve(m, rhsa))


# ------------------------------------------------------------- Verifikation

def verifikation(ausfuehrlich: bool = False) -> list[str]:
    """Dreistufige Pruefung am publizierten Beispiel. Wirft bei Verletzung.

    Toleranzen: die Tafeln sind auf 3-4 Nachkommastellen gerundet und tragen
    die im Modulkopf notierten Kleinst-Inkonsistenzen; entsprechend sind
    2,5e-3 auf Matrixeintraege und 4e-3 auf Loesungswerte angesetzt. Die
    Endgroessen sind gegen die publizierte Rundung geprueft.
    """
    prot: list[str] = []
    d = NACA8410_BEISPIEL

    # (a) eigene Matrix gegen Tafel 4.9
    m, rhs0, rhsa = matrix_aufbauen(d)
    dm = np.max(np.abs(m - TAFEL_4_9_MATRIX))
    prot.append(f"(a) Matrix gegen Tafel 4.9: max. Abweichung {dm:.2e}")
    assert dm < 2.5e-3, f"Matrixeintrag weicht ab: {dm:.3e}"
    assert np.allclose(rhs0, np.r_[d.dyf, d.dyd], atol=1e-12)
    assert np.allclose(rhsa, [-1, -1, -1, 0, 0, 0], atol=1e-12)

    # (b) Loesung der Tafel-Matrix gegen die Tafel-Loesungen -- und der Beleg
    # fuer Erratum 1: mit dem gedruckten Wert -0,1003 verfehlt die Matrix ihre
    # eigenen, daneben abgedruckten Loesungen deutlich; mit -1,1003 trifft sie.
    x0_t = np.linalg.solve(TAFEL_4_9_MATRIX, np.r_[d.dyf, d.dyd])
    xa_t = np.linalg.solve(TAFEL_4_9_MATRIX, np.array([-1., -1., -1., 0., 0., 0.]))
    d0 = np.max(np.abs(x0_t - TAFEL_4_9_LOESUNG_0))
    da = np.max(np.abs(xa_t - TAFEL_4_9_LOESUNG_A))
    prot.append(f"(b) Tafelmatrix (Erratum korrigiert) geloest: "
                f"|dx0| {d0:.2e}, |dx_alpha| {da:.2e}")
    assert d0 < 4e-3 and da < 4e-3
    m_gedruckt = TAFEL_4_9_MATRIX.copy()
    m_gedruckt[4, 3] = TAFEL_4_9_GEDRUCKT_43
    d0_g = np.max(np.abs(np.linalg.solve(m_gedruckt, np.r_[d.dyf, d.dyd])
                         - TAFEL_4_9_LOESUNG_0))
    prot.append(f"    mit dem gedruckten Wert -0,1003 stattdessen: |dx0| {d0_g:.2e}"
                " -- der Druckfehler ist damit belegt")
    assert d0_g > 20 * d0

    # (c) Endgroessen der eigenen Kette gegen S233
    e = analysiere(d)
    prot.append(f"(c) c_A = 2 pi ({e.c0:.4f} cos a + {e.ca:.4f} sin a)"
                f"   [publiziert: 0.0798 / 0.4917]")
    prot.append(f"    alpha* = {e.alpha_stossfrei_grad:.2f} Grad [5.4],  "
                f"c_A* = {e.c_auftrieb_stossfrei:.3f} [0.793],  "
                f"alpha_0 = {e.alpha_null_grad:.2f} Grad [-9.3]")
    assert abs(e.c0 - 0.0798) < 2e-3
    assert abs(e.ca - 0.4917) < 3e-3
    assert abs(e.alpha_stossfrei_grad - 5.4) < 0.15
    assert abs(e.c_auftrieb_stossfrei - 0.793) < 0.01
    assert abs(e.alpha_null_grad - (-9.3)) < 0.2
    assert abs(e.c_auftrieb(e.alpha_null_grad)) < 1e-12

    if ausfuehrlich:
        prot.append("Matrix (eigener Aufbau):")
        for z in m:
            prot.append("   " + "  ".join(f"{v:+8.4f}" for v in z))
    return prot


if __name__ == "__main__":
    for zeile in verifikation(ausfuehrlich=True):
        print(zeile)
    print("Verifikation bestanden.")
