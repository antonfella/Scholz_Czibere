"""Referenzloeser K2 -- Bragg-Hawthorne-Profil im Ringkanal.

Zweck (HERLEITUNG_FREIE_WIRBELSTAERKE.md, Abschn. 10.6): unabhaengige
Referenz fuer die Abnahme K2 der Modellerweiterung freie Wirbelstaerke.
Geloest wird das voll ausgebildete (z-unabhaengige) Profil der
rotationsbehafteten Ringkanalstroemung,

    psi'' - psi'/r = r^2 H'(psi) - s(psi) * s'(psi) ,
    psi(a) = 0,  psi(b) = Q / (2 pi) ,

mit s = r*c_theta und H = p/rho + V^2/2, beide als Funktionen von psi
vorgegeben (Konvektion). c_z = psi'/r, c_theta = s(psi)/r, c_r = 0.

Dieses Randwertproblem ist **kein** Inversverfahren und teilt keine
Zwischengroesse mit dem Loeser in `src/` -- genau deshalb taugt es als
Abnahmeinstrument: der erweiterte Loeser muss dieses Profil im schaufellosen
Ringkanal reproduzieren (Herleitung: Gl. (10.3) des Herleitungsdokuments).

Zwei geschlossene Loesungen dienen als Anker der Selbstverifikation:

1. **Besselfall** s(psi) = k*psi, H = const:
       psi(r) = r * [A*J1(k r) + B*Y1(k r)]
   (denn (r Z1(kr))' = k r Z0(kr) und damit psi'' - psi'/r = -k^2 psi).
   k muss unterhalb des kleinsten Eigenwerts des homogenen Problems
   bleiben, sonst ist das Randwertproblem (nahezu) singulaer.
2. **Scherfall** s = 0, H'(psi) = c = const (die Struktur der
   Stufe-A-Abstroemung: drallfrei, aber spannweitig veraenderlicher
   Totaldruck):
       psi(r) = A + B*r^2 + c*r^4/8 .

Aufruf: python Referenz\\_wirbel\\bragg_hawthorne.py
Dauertest: tests/test_bragg_hawthorne.py
"""

from __future__ import annotations

from typing import Callable

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import j1, y1

__all__ = [
    "loese_ringkanal",
    "bessel_referenz",
    "scher_referenz",
    "glatte_stufe",
]


def loese_ringkanal(
    r: np.ndarray,
    rhs: Callable[[np.ndarray, np.ndarray], np.ndarray],
    psi_b: float,
    psi_a: float = 0.0,
    max_iter: int = 60,
    tol: float = 1e-12,
) -> np.ndarray:
    """Newton-Loesung von psi'' - psi'/r = rhs(r, psi) auf gleichfoermigem Gitter.

    ``rhs`` ist die rechte Seite r^2*H'(psi) - s(psi)*s'(psi) als Funktion
    von (r, psi); ihre psi-Ableitung wird numerisch gebildet (zentraler
    Differenzenquotient), damit die Aufrufer keine zweiten Ableitungen von
    s und H bereitstellen muessen.
    """
    r = np.asarray(r, dtype=float)
    n = r.size
    h = np.diff(r)
    if n < 3:
        raise ValueError("mindestens drei Gitterpunkte")
    if not np.allclose(h, h[0], rtol=1e-12, atol=0.0):
        raise ValueError("Gitter muss gleichfoermig sein")
    h = float(h[0])

    psi = psi_a + (psi_b - psi_a) * (r - r[0]) / (r[-1] - r[0])
    skala = max(abs(psi_a), abs(psi_b), 1e-30)
    d_psi = 1e-6 * skala

    for _ in range(max_iter):
        d2 = (psi[:-2] - 2.0 * psi[1:-1] + psi[2:]) / h**2
        d1 = (psi[2:] - psi[:-2]) / (2.0 * h)
        f = d2 - d1 / r[1:-1] - rhs(r[1:-1], psi[1:-1])

        norm = float(np.max(np.abs(f)))
        if norm < tol * max(1.0, skala / h**2):
            break

        # Jacobi-Matrix: Tridiagonale des Operators minus d(rhs)/dpsi
        drhs = (rhs(r[1:-1], psi[1:-1] + d_psi)
                - rhs(r[1:-1], psi[1:-1] - d_psi)) / (2.0 * d_psi)
        unter = 1.0 / h**2 + 1.0 / (2.0 * h * r[1:-1])
        haupt = -2.0 / h**2 - drhs
        ober = 1.0 / h**2 - 1.0 / (2.0 * h * r[1:-1])

        bänder = np.zeros((3, n - 2))
        bänder[0, 1:] = ober[:-1]
        bänder[1, :] = haupt
        bänder[2, :-1] = unter[1:]
        delta = solve_banded((1, 1), bänder, -f)
        psi = psi.copy()
        psi[1:-1] += delta
    else:
        raise RuntimeError(f"Newton nicht konvergiert, Residuum {norm:.2e}")

    return psi


def bessel_referenz(r: np.ndarray, a: float, b: float, k: float,
                    psi_b: float) -> np.ndarray:
    """Geschlossene Loesung des Besselfalls s = k*psi, H = const."""
    m = np.array([[a * j1(k * a), a * y1(k * a)],
                  [b * j1(k * b), b * y1(k * b)]])
    koef = np.linalg.solve(m, np.array([0.0, psi_b]))
    return r * (koef[0] * j1(k * r) + koef[1] * y1(k * r))


def scher_referenz(r: np.ndarray, a: float, b: float, c: float,
                   psi_b: float) -> np.ndarray:
    """Geschlossene Loesung des Scherfalls s = 0, H'(psi) = c."""
    m = np.array([[1.0, a**2], [1.0, b**2]])
    rhs = np.array([-c * a**4 / 8.0, psi_b - c * b**4 / 8.0])
    koef = np.linalg.solve(m, rhs)
    return koef[0] + koef[1] * r**2 + c * r**4 / 8.0


def glatte_stufe(x: np.ndarray) -> np.ndarray:
    """Smoothstep 6x^5-15x^4+10x^3: Werte 0..1, Steigung 0 an beiden Enden.

    Die Nullsteigung an den Raendern ist genau die Randabflachung
    (d s/d n = 0 an Nabe und Kranz), die die Wandbedingung der
    Modellerweiterung verlangt (Y91 Gl. 4.4 / Ergebnis 8).
    """
    x = np.clip(x, 0.0, 1.0)
    return x**3 * (10.0 + x * (-15.0 + 6.0 * x))


# ---------------------------------------------------------------- Pruefung

def _pruefe_besselfall() -> None:
    a, b, k, psi_b = 0.5, 1.0, 3.0, 1.0
    fehler = []
    for n in (101, 201, 401):
        r = np.linspace(a, b, n)
        psi = loese_ringkanal(r, lambda rr, p: -k**2 * p, psi_b)
        exakt = bessel_referenz(r, a, b, k, psi_b)
        fehler.append(float(np.max(np.abs(psi - exakt))))
    ordnung = np.log2(fehler[0] / fehler[1]), np.log2(fehler[1] / fehler[2])
    print("V1 Besselfall  (s = k*psi, H = const):")
    print(f"   max|Fehler| (101/201/401): {fehler[0]:.3e} / {fehler[1]:.3e} / "
          f"{fehler[2]:.3e}   Ordnung {ordnung[0]:.2f} / {ordnung[1]:.2f}")
    assert fehler[2] < 5e-6 and min(ordnung) > 1.9


def _pruefe_scherfall() -> None:
    a, b, c, psi_b = 0.5, 1.0, -4.0, 1.0
    fehler = []
    for n in (101, 201, 401):
        r = np.linspace(a, b, n)
        psi = loese_ringkanal(r, lambda rr, p: c * rr**2, psi_b)
        exakt = scher_referenz(r, a, b, c, psi_b)
        fehler.append(float(np.max(np.abs(psi - exakt))))
    print("V2 Scherfall   (s = 0, H' = const -- Stufe-A-Abstroemung):")
    print(f"   max|Fehler| (101/201/401): {fehler[0]:.3e} / {fehler[1]:.3e} / "
          f"{fehler[2]:.3e}")
    assert fehler[2] < 2e-6


def _pruefe_nichtlinear() -> None:
    """Nichtlinearer Fall: Konvergenzordnung per Richardson-Vergleich."""
    a, b, psi_b = 0.5, 1.0, 1.0

    def rhs(rr, p):
        # s(psi) = 2*psi^2/psi_b  ->  s*s' = 8*psi^3/psi_b^2; H' = 0
        return -8.0 * p**3 / psi_b**2

    loesungen = {}
    for n in (101, 201, 401):
        r = np.linspace(a, b, n)
        loesungen[n] = loese_ringkanal(r, rhs, psi_b)
    d1 = float(np.max(np.abs(loesungen[201][::2] - loesungen[101])))
    d2 = float(np.max(np.abs(loesungen[401][::2] - loesungen[201])))
    ordnung = np.log2(d1 / d2)
    print("V3 nichtlinear (s ~ psi^2): Richardson-Differenzen "
          f"{d1:.3e} / {d2:.3e}   Ordnung {ordnung:.2f}")
    assert ordnung > 1.9


def _demo_stufe_a() -> None:
    """Vorschau der Stufe-A-Physik am H15-aehnlichen Ringkanal.

    Zustroemung: s_in(psi) mit Randabflachung, Nabe entlastet (60 % des
    Kranzwerts); H = const. Abstroemung: drallfrei, H'(psi) = -omega*s_in'.
    Gezeigt wird die c_z-Umverteilung -- das ist der Effekt, den der
    erweiterte Loeser wiedergeben muss und der heutige nicht kennt.
    """
    a, b = 0.538, 1.1965           # ~ ν=0.45-Zielmaschine
    q, n_rpm = 21.0, 180.0
    omega = 2.0 * np.pi * n_rpm / 60.0
    psi_b = q / (2.0 * np.pi)
    s_kranz = 5.75                  # ~ eta_h*g*H/omega der H15-Maschine
    s_nabe = 0.6 * s_kranz

    def s_in(p):
        return s_nabe + (s_kranz - s_nabe) * glatte_stufe(p / psi_b)

    def s_in_strich(p):
        eps = 1e-6 * psi_b
        return (s_in(p + eps) - s_in(p - eps)) / (2.0 * eps)

    r = np.linspace(a, b, 401)
    psi_zu = loese_ringkanal(r, lambda rr, p: -s_in(p) * s_in_strich(p), psi_b)
    psi_ab = loese_ringkanal(r, lambda rr, p: -rr**2 * omega * s_in_strich(p),
                             psi_b)

    def c_z(psi):
        return np.gradient(psi, r) / r

    cz_zu, cz_ab = c_z(psi_zu), c_z(psi_ab)
    cz_0 = q / (np.pi * (b**2 - a**2))
    print("Demo Stufe A (Nabe auf 60 % entlastet, H15-aehnlich):")
    print(f"   gleichfoermig c_z = {cz_0:.3f} m/s")
    for name, cz in (("Zustroemung", cz_zu), ("Abstroemung", cz_ab)):
        print(f"   {name:>12}: c_z Nabe/Mitte/Kranz = "
              f"{cz[0]:.3f} / {cz[len(r) // 2]:.3f} / {cz[-1]:.3f} m/s")


if __name__ == "__main__":
    _pruefe_besselfall()
    _pruefe_scherfall()
    _pruefe_nichtlinear()
    _demo_stufe_a()
    print("alle Pruefungen bestanden")
