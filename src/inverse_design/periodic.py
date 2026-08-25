"""Schicht 4b -- Loeser fuer den periodischen Stroemungsanteil.

Je Harmonische n wird eine Helmholtz-artige Gleichung geloest. Der Operator ist
derselbe wie bei der mittleren Stroemung, mit drei Unterschieden: die
Konvektionskoeffizienten sind mue_schlange und nue_schlange statt mue und nue,
es tritt das Absolutglied -(n B / r)^2 hinzu, und die Randbedingungen sind
andere. Genau dafuer ist der Assemblierer gebaut.

Vorzeichenkonvention -- der wichtigste Punkt dieses Moduls
----------------------------------------------------------
LA20 Gl. (30) schreibt die Gleichung **komplex**; die Aufspaltung in Kosinus-
und Sinusreihe ist daraus nicht eindeutig, und wer sie falsch raet, bekommt eine
spiegelverkehrte Tangentialgeschwindigkeit und eine Mittelflaeche, die in die
falsche Richtung laeuft -- ohne dass die Iteration divergiert.

Maßgeblich sind deshalb die **reellen** Gleichungen von Borges 1990,
Gl. (10a)/(11a), die nichts zu raten lassen
(`Referenz/GLEICHUNGSABGLEICH.md`, Ergebnis 1):

    Kosinus:  RHS = - 2 sin(nBf)/(nB) * Laplace(rCtheta)  -  2 cos(nBf) * zeta
    Sinus:    RHS = + 2 cos(nBf)/(nB) * Laplace(rCtheta)  -  2 sin(nBf) * zeta

mit zeta nach LA20 Gl. (34). Der Faktor 2 stammt aus der Zusammenfassung der
Harmonischen +n und -n (Borges Gl. 3). Die Referenzimplementierung baut ihre
rechten Seiten ebenso auf -- das war die Gegenprobe, die die Konvention
entschieden hat.

Der periodische Anteil sieht die Schaufeldicke **nicht**: es tritt kein
Blockagefaktor auf.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse.linalg as spla

from .fd import d1, d2
from .mesh import Mesh
from .operators import BoundaryCondition, Boundaries, assemble, periodic_coefficients

__all__ = [
    "PeriodicFlow",
    "PhaseResolutionError",
    "max_harmonics",
    "phase_step",
    "solve_periodic",
]


class PhaseResolutionError(ValueError):
    """Die Phase n*B*f ist auf dem Gitter nicht aufgeloest."""


def phase_step(
    mesh: Mesh, wrap_angle: np.ndarray, n_blades: int, n_harmonics: int
) -> float:
    """Groesster Phasensprung von n*B*f zwischen benachbarten Knoten.

    Die Quellterme enthalten cos(nBf) und sin(nBf). Aufgeloest ist das nur,
    solange sich die Phase von Knoten zu Knoten um weniger als pi aendert --
    sonst wird die Schwingung unterabgetastet und der Quellterm liefert
    Aliasing statt Physik.

    Das ist eine **schaerfere** Bedingung als :func:`max_harmonics`: jene zaehlt
    nur Knoten gegen Schaufeln und uebersieht, dass ein stark gewoelbter
    Umschlingungswinkel die Phase zusaetzlich schnell durchlaufen laesst.
    Numerisch faellt der Unterschied auf -- ohne diese Pruefung klingt der
    periodische Anteil ueber der Schaufelzahl zunaechst ab und **waechst dann
    wieder**, was rein numerisch ist.
    """
    arg = n_harmonics * n_blades * np.asarray(wrap_angle, dtype=float)
    d_xi = np.max(np.abs(np.diff(arg, axis=0))) if arg.shape[0] > 1 else 0.0
    d_eta = np.max(np.abs(np.diff(arg, axis=1))) if arg.shape[1] > 1 else 0.0
    return float(max(d_xi, d_eta))


@dataclass(frozen=True)
class PeriodicFlow:
    """Ergebnis der periodischen Rechnung.

    ``c_xi_bl`` und ``c_eta_bl`` sind **kontravariante** Komponenten, auf Xi und
    Eta bezogen; ``c_theta_bl`` ist **physikalisch** (m/s). Die Verwechslung
    dieser beiden Sorten ist die haeufigste stille Fehlerquelle dieser
    Verfahrensfamilie, deshalb die getrennte Benennung.
    """

    phi_cos: list[np.ndarray]
    phi_sin: list[np.ndarray]
    c_xi_bl: np.ndarray
    c_eta_bl: np.ndarray
    c_theta_bl: np.ndarray


def max_harmonics(n_blade_nodes: int, n_blades: int) -> int:
    """Zulaessige Zahl der Harmonischen nach Nyquist-Shannon.

    Die Quellterme sind Exponentialfunktionen der Frequenz n*B ueber der
    Meridiankoordinate. Werden mehr Harmonische mitgenommen, als das Gitter
    aufloest, speisen die Quellterme durch Aliasing falsche Information in die
    periodische Geschwindigkeit ein. Der Zusammenhang erklaert zugleich, warum
    die gemessene Konvergenzordnung des Gesamtverfahrens unter 2 liegt: die
    Zahl der Harmonischen waechst mit der Aufloesung mit.
    """
    return max(1, int(round(1.2 * n_blade_nodes / n_blades)))


def _curvilinear_laplacian(mesh: Mesh, field: np.ndarray) -> np.ndarray:
    """Laplace(field) nach LA20 Gl. (31), mit mue_schlange und nue_schlange."""
    m = mesh.metric
    mu_t, nu_t = periodic_coefficients(m, mesh.r)
    f_xi = d1(field, mesh.xi, axis=0)
    f_eta = d1(field, mesh.eta, axis=1)
    return (
        m.alpha * d2(field, mesh.xi, axis=0)
        + 2.0 * m.beta * d1(f_xi, mesh.eta, axis=1)
        + m.gamma * d2(field, mesh.eta, axis=1)
        + mu_t * f_xi
        + nu_t * f_eta
    )


def _zeta(mesh: Mesh, swirl: np.ndarray, wrap_angle: np.ndarray) -> np.ndarray:
    """zeta nach LA20 Gl. (34) -- das krummlinige Gegenstueck zu grad(f).grad(rCtheta)."""
    m = mesh.metric
    s_xi = d1(swirl, mesh.xi, axis=0)
    s_eta = d1(swirl, mesh.eta, axis=1)
    f_xi = d1(wrap_angle, mesh.xi, axis=0)
    f_eta = d1(wrap_angle, mesh.eta, axis=1)
    return f_xi * (m.alpha * s_xi + m.beta * s_eta) + f_eta * (
        m.gamma * s_eta + m.beta * s_xi
    )


def solve_periodic(
    mesh: Mesh,
    swirl: np.ndarray,
    wrap_angle: np.ndarray,
    n_blades: int,
    n_harmonics: int,
    *,
    check_resolution: bool = True,
    reference_normalisation: bool = False,
) -> PeriodicFlow:
    """Periodischen Anteil loesen und die Geschwindigkeit an der Schaufel bilden.

    Randbedingungen: Ein- und Austritt Phi = 0 (dort ist die Stroemung
    gleichfoermig, der periodische Anteil verschwindet); Nabe und Kranz
    konormal null, also flusslos -- das ist die krummlinige Form von
    dPhi/dn = 0.

    ``check_resolution`` prueft vorab, ob das Gitter die Phase n*B*f aufloest.
    Die Pruefung laesst sich abschalten, aber nicht stillschweigend umgehen --
    stille Begrenzer sind nach `Referenz/ARCHITEKTUR.md` unzulaessig.

    ``reference_normalisation`` -- UNGEKLAERTE FRAGE, siehe
    `Referenz/ORAKELABGLEICH.md`, Ergebnis 6
    -------------------------------------------------------------------------
    Die veroeffentlichten Gleichungen (Borges Gl. 10a/11a, LA20 Gl. 11 und 30)
    und eine eigene Herleitung aus der Fourier-Entwicklung ergeben die rechten
    Seiten **ohne** zusaetzlichen Faktor. Die Referenzimplementierung traegt
    dagegen ein 1/B; ihr Potential ist damit um die Schaufelzahl kleiner.

    Der physikalische Prueffall widerspricht der Herleitung: die Drallbilanz
    des Drehmoments faellt mit der Skalierung der Referenz deutlich besser aus
    (-0,8 % gegen -4,8 %). Die Frage ist damit **offen**.

    Voreinstellung ist die veroeffentlichte Fassung (kein Faktor), weil sie aus
    drei unabhaengigen Quellen uebereinstimmend belegt ist. Mit ``True`` wird
    die Fassung der Referenzimplementierung gerechnet. Entschieden werden soll
    die Frage durch den 2D-Grenzfall gegen AGARD-AG-220, wo die Wirkung der
    endlichen Schaufelzahl unmittelbar messbar ist.
    """
    if n_blades < 1:
        raise ValueError("Schaufelzahl muss positiv sein")
    if n_harmonics < 1:
        raise ValueError("mindestens eine Harmonische")

    if check_resolution:
        schritt = phase_step(mesh, wrap_angle, n_blades, n_harmonics)
        if schritt > np.pi:
            raise PhaseResolutionError(
                f"Phasensprung {schritt:.2f} rad > pi zwischen benachbarten Knoten. "
                f"Gitter verfeinern, Schaufelzahl ({n_blades}) oder Zahl der "
                f"Harmonischen ({n_harmonics}) verringern."
            )

    m = mesh.metric
    mu_t, nu_t = periodic_coefficients(m, mesh.r)
    lap_swirl = _curvilinear_laplacian(mesh, swirl)
    zeta = _zeta(mesh, swirl, wrap_angle)

    bc = Boundaries(
        xi_min=BoundaryCondition("dirichlet", 0.0),
        xi_max=BoundaryCondition("dirichlet", 0.0),
        eta_min=BoundaryCondition("conormal", 0.0),
        eta_max=BoundaryCondition("conormal", 0.0),
    )

    skalierung = 1.0 / n_blades if reference_normalisation else 1.0

    phi_cos: list[np.ndarray] = []
    phi_sin: list[np.ndarray] = []
    for n in range(1, n_harmonics + 1):
        nb = n * n_blades
        absolutglied = -((nb / mesh.r) ** 2)
        arg = nb * wrap_angle
        rhs_cos = skalierung * (
            -2.0 * np.sin(arg) / nb * lap_swirl - 2.0 * np.cos(arg) * zeta
        )
        rhs_sin = skalierung * (
            +2.0 * np.cos(arg) / nb * lap_swirl - 2.0 * np.sin(arg) * zeta
        )

        for rhs, ziel in ((rhs_cos, phi_cos), (rhs_sin, phi_sin)):
            a, b = assemble(m, mesh.xi, mesh.eta, mu_t, nu_t, absolutglied, bc, rhs)
            ziel.append(spla.spsolve(a.tocsc(), b).reshape(mesh.shape))

    c_xi = np.zeros_like(mesh.r)
    c_eta = np.zeros_like(mesh.r)
    c_theta = np.zeros_like(mesh.r)
    for k in range(n_harmonics):
        nb = (k + 1) * n_blades
        arg = nb * wrap_angle
        cos_a, sin_a = np.cos(arg), np.sin(arg)
        pc, ps = phi_cos[k], phi_sin[k]
        pc_xi, pc_eta = d1(pc, mesh.xi, axis=0), d1(pc, mesh.eta, axis=1)
        ps_xi, ps_eta = d1(ps, mesh.xi, axis=0), d1(ps, mesh.eta, axis=1)

        # LA20 Gl. (36)/(37): kontravariante Komponenten
        c_xi += (m.alpha * pc_xi + m.beta * pc_eta) * cos_a + (
            m.alpha * ps_xi + m.beta * ps_eta
        ) * sin_a
        c_eta += (m.beta * pc_xi + m.gamma * pc_eta) * cos_a + (
            m.beta * ps_xi + m.gamma * ps_eta
        ) * sin_a
        # LA20 Gl. (38): physikalische Tangentialkomponente
        c_theta += nb / mesh.r * (ps * cos_a - pc * sin_a)

    return PeriodicFlow(
        phi_cos=phi_cos,
        phi_sin=phi_sin,
        c_xi_bl=c_xi,
        c_eta_bl=c_eta,
        c_theta_bl=c_theta,
    )
