"""Schicht 4c -- Mittelflaeche aus der Tangentialitaetsbedingung.

Geloest wird LA20 Gl. (35):

    (C_xi + c_xi,bl) f_xi + (C_eta + c_eta,bl) f_eta
        = rCtheta / r^2 + c_theta,bl / r - omega

Das ist eine hyperbolische Gleichung erster Ordnung; ihre Charakteristiken sind
die Meridianprojektionen der Stromlinien auf der Schaufel. Integriert wird
**abschnittsweise ruckwaerts**: von jedem Knoten einer Iso-Xi-Linie entlang der
Charakteristik zurueck bis zur vorhergehenden Iso-Xi-Linie, dort wird f
interpoliert und der Zuwachs mit der Trapezregel (Crank-Nicolson) aufgeschlagen.

Warum abschnittsweise und nicht durchgehend von der Vorderkante: integriert man
gleichabstaendige Stromlinien durch das ganze Schaufelgebiet, weichen sie von der
Nabe zum Kranz hin aus und lassen Bereiche duenn besetzt zurueck -- die
Interpolation von f wird dort ungenau. Die abschnittsweise Integration haelt die
Stuetzstellen gleichverteilt.

Anfangsbedingung ist der Umschlingungswinkel an der Vorderkante, die
**Stapelbedingung**.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator

from .mesh import Mesh

__all__ = ["BackflowError", "solve_camber", "camber_residual"]


class BackflowError(ValueError):
    """Die Stroemung laeuft an einem Knoten stromaufwaerts.

    Dann kommt die Charakteristik nicht von der vorhergehenden Iso-Xi-Linie und
    die abschnittsweise Integration ist nicht durchfuehrbar. Die
    Referenzimplementierung skaliert in diesem Fall die Geschwindigkeiten
    stillschweigend herunter; wir melden es -- ein solcher Zustand ist ein
    Konvergenzwarnsignal und keine Randnotiz.
    """


def _rhs(mesh: Mesh, swirl: np.ndarray, c_theta_bl: np.ndarray, omega: float) -> np.ndarray:
    """Rechte Seite von Gl. (35)."""
    return swirl / mesh.r**2 + c_theta_bl / mesh.r - omega


def solve_camber(
    mesh: Mesh,
    swirl: np.ndarray,
    c_xi: np.ndarray,
    c_eta: np.ndarray,
    c_theta_bl: np.ndarray,
    omega: float,
    f_leading_edge: np.ndarray,
    le_index: int = 0,
    te_index: int | None = None,
    *,
    safety: float = 1e-9,
) -> np.ndarray:
    """Mittelflaeche integrieren.

    Parameter
    ---------
    c_xi, c_eta : **kontravariante** Gesamtgeschwindigkeit, also mittlere plus
        periodische Komponente an der Schaufel
    c_theta_bl : **physikalische** periodische Tangentialkomponente
    f_leading_edge : Stapelbedingung, Werte von f entlang der Vorderkante
    le_index, te_index : Xi-Indizes von Vorder- und Hinterkante

    Rueckgabe
    ---------
    f auf dem ganzen Gitter; ausserhalb des Schaufelgebiets wird der Randwert
    fortgesetzt.
    """
    n_xi, n_eta = mesh.shape
    te = n_xi - 1 if te_index is None else te_index
    if not 0 <= le_index < te <= n_xi - 1:
        raise ValueError("ungueltige Lage von Vorder- und Hinterkante")
    if f_leading_edge.shape != (n_eta,):
        raise ValueError(f"Stapelbedingung muss Form ({n_eta},) haben")

    rhs = _rhs(mesh, swirl, c_theta_bl, omega)
    f = np.zeros(mesh.shape)
    f[le_index] = f_leading_edge

    for i in range(le_index + 1, te + 1):
        d_xi = mesh.xi[i] - mesh.xi[i - 1]
        v_xi = c_xi[i]
        if np.any(v_xi <= safety):
            schlimmster = float(np.min(v_xi))
            raise BackflowError(
                f"C_xi = {schlimmster:.4e} <= 0 an Iso-Xi-Linie {i}: "
                "die Charakteristik kommt nicht von stromauf. "
                "Belastung, Stapelbedingung oder Unterrelaxation pruefen."
            )

        # Praediktor: Zeitschritt und Ankunftsstelle mit den Knotenwerten
        dt = -d_xi / v_xi
        eta_ziel = mesh.eta + dt * c_eta[i]

        # Korrektor: Geschwindigkeiten auf halbem Weg, an der Ankunftsstelle
        # interpoliert -- das macht den Schritt zweiter Ordnung.
        eta_mitte = 0.5 * (mesh.eta + eta_ziel)
        v_xi_mid = 0.5 * (c_xi[i] + _interp(mesh.eta, c_xi[i - 1], eta_mitte))
        v_eta_mid = 0.5 * (c_eta[i] + _interp(mesh.eta, c_eta[i - 1], eta_mitte))
        if np.any(v_xi_mid <= safety):
            raise BackflowError(f"C_xi im Mittelpunkt <= 0 an Iso-Xi-Linie {i}")

        dt = -d_xi / v_xi_mid
        eta_ziel = mesh.eta + dt * v_eta_mid

        f_prev = _interp(mesh.eta, f[i - 1], eta_ziel)
        rhs_prev = _interp(mesh.eta, rhs[i - 1], eta_ziel)
        f[i] = f_prev + np.abs(dt) * 0.5 * (rhs_prev + rhs[i])

    # ausserhalb des Schaufelgebiets: Randwert fortsetzen
    f[:le_index] = f[le_index]
    f[te + 1 :] = f[te]
    return f


def _interp(x: np.ndarray, y: np.ndarray, ziel: np.ndarray) -> np.ndarray:
    """Formerhaltende Interpolation entlang der Spannweite.

    PCHIP statt kubischem Spline: an Nabe und Kranz darf die Interpolation
    nicht ueberschwingen, sonst wandert die Ankunftsstelle aus dem Kanal.
    Ausserhalb wird auf den Randwert geklemmt -- eine Charakteristik, die die
    Berandung schneidet, kommt physikalisch von dort.
    """
    geklemmt = np.clip(ziel, x[0], x[-1])
    return PchipInterpolator(x, y, extrapolate=False)(geklemmt)


def camber_residual(
    mesh: Mesh,
    f: np.ndarray,
    swirl: np.ndarray,
    c_xi: np.ndarray,
    c_eta: np.ndarray,
    c_theta_bl: np.ndarray,
    omega: float,
) -> np.ndarray:
    """Residuum von Gl. (35) -- unabhaengige Kontrolle der Integration.

    Die Loesung entsteht aus der Integration entlang der Charakteristiken; das
    Residuum wird dagegen aus finiten Differenzen von f gebildet. Zwei
    verschiedene Wege durch dieselbe Gleichung: laufen sie auseinander, ist
    einer von beiden falsch.
    """
    from .fd import d1

    f_xi = d1(f, mesh.xi, axis=0)
    f_eta = d1(f, mesh.eta, axis=1)
    return c_xi * f_xi + c_eta * f_eta - _rhs(mesh, swirl, c_theta_bl, omega)
