"""Schicht 5 -- aeussere Iteration.

Je Durchlauf: Dicke und Blockage aus dem aktuellen f, dann mittlere Stroemung,
dann periodischer Anteil, dann Mittelflaeche; anschliessend Relaxation,
Glaettung und Konvergenzpruefung.

Zwei Festlegungen gegen die Referenzimplementierung
----------------------------------------------------
1. **Keine spannweitige Polynomglaettung.** Die Referenz ersetzt f in jeder
   Iteration durch ein Polynom 6. Grades ueber die Spannweite. Das beschneidet
   den Loesungsraum genau dort, wo unser Entwicklungsanteil liegt: eine
   f-Verteilung, die kein Polynom 6. Grades ist, kann gar nicht herauskommen.
   Stattdessen Tikhonov-Regularisierung der zweiten Ableitung -- sie daempft
   Rauschen, ohne eine Form vorzuschreiben.

   Zangeneh berichtet unabhaengig, dass die spannweitige Reihenentwicklung von f
   ein Gibbs-Phaenomen an den Berandungen erzeugt
   (`Referenz/GLEICHUNGSABGLEICH.md`, Ergebnis 8.4). Zwei Quellen, dasselbe
   Ergebnis: Reihen- und Polynomansaetze fuer f ueber die Spannweite sind zu
   vermeiden.

2. **Keine stillen Begrenzer.** Jede Daempfung, Abschneidung und Absenkung wird
   im Protokoll vermerkt. Ein aktiver Begrenzer im konvergierten Zustand ist
   ein Befund, kein Betriebsgeraeusch.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .camber import solve_camber
from .fd import d1, d2_matrix
from .fields import blockage_factor, tangential_thickness
from .mesh import Mesh
from .meanflow import MeanFlow, solve_mean_flow
from .periodic import PeriodicFlow, solve_periodic

__all__ = ["IterationRecord", "DesignResult", "smooth_spanwise", "run_design"]


@dataclass(frozen=True)
class IterationRecord:
    iteration: int
    df_l2_deg: float
    df_max_deg: float
    dc_rel: float
    relax_f: float
    relax_c: float
    limiters: tuple[str, ...] = ()


@dataclass
class DesignResult:
    f: np.ndarray
    mean: MeanFlow
    periodic: PeriodicFlow
    blockage: np.ndarray
    converged: bool
    history: list[IterationRecord] = field(default_factory=list)

    @property
    def limiters_active(self) -> tuple[str, ...]:
        """Begrenzer, die in der letzten Iteration noch gewirkt haben."""
        return self.history[-1].limiters if self.history else ()


def smooth_spanwise(f: np.ndarray, eta: np.ndarray, strength: float) -> np.ndarray:
    """Tikhonov-Glaettung der zweiten Ableitung ueber die Spannweite.

    Geloest wird (I + s * D2^T D2) f_glatt = f, spaltenweise ueber Xi. Fuer
    s -> 0 bleibt f unveraendert, fuer s -> unendlich geht es gegen eine
    Gerade in Eta -- die Glaettung hat also keine bevorzugte Ordnung und
    erzwingt keine Polynomform.
    """
    if strength <= 0.0:
        return f.copy()
    n = eta.size
    d2 = d2_matrix(eta)
    a = (sp.identity(n, format="csc") + strength * (d2.T @ d2)).tocsc()
    loeser = spla.factorized(a)
    out = np.empty_like(f)
    for i in range(f.shape[0]):
        out[i] = loeser(f[i])
    return out


def _relaxation_factor(df_l2_deg: float, df_max_deg: float) -> float:
    """Adaptiver Relaxationsfaktor nach LA20 Gl. (40).

    Der Faktor ist umgekehrt proportional zur Groesse der f-Aenderung, gemessen
    ueber Mittel und Maximum. Typisch liegt er bei etwa 0,5.
    """
    a = max(0.60 - df_l2_deg**0.6 / 25.0, 0.05)
    b = max(0.60 - df_max_deg**0.4 / 10.0, 0.10)
    return float(min(a, b))


def run_design(
    mesh: Mesh,
    swirl: np.ndarray,
    thickness_normal: np.ndarray,
    f_leading_edge: np.ndarray,
    n_blades: int,
    omega: float,
    discharge: float,
    *,
    le_index: int = 0,
    te_index: int | None = None,
    n_harmonics: int = 1,
    max_iterations: int = 40,
    tol_f_deg: float = 0.1,
    tol_c_rel: float = 1e-3,
    smoothing: float = 0.0,
    blockage_on_rhs: bool = True,
    reference_normalisation: bool = False,
    periodic_ramp: int = 10,
) -> DesignResult:
    """Inverse Iteration ausfuehren.

    ``periodic_ramp`` faehrt den periodischen Anteil von der Haelfte auf den
    vollen Wert hoch; das entspricht dem Vorgehen der Referenz und stabilisiert
    die ersten Durchlaeufe.
    """
    te = mesh.shape[0] - 1 if te_index is None else te_index
    blatt = slice(le_index, te + 1)

    f = np.repeat(f_leading_edge[None, :], mesh.shape[0], axis=0)
    c_alt: np.ndarray | None = None
    history: list[IterationRecord] = []
    converged = False
    mean = periodic = blockage = None

    for it in range(1, max_iterations + 1):
        limiters: list[str] = []

        f_xi = d1(f, mesh.xi, axis=0)
        f_eta = d1(f, mesh.eta, axis=1)
        t_theta = tangential_thickness(thickness_normal, mesh.r, mesh.metric, f_xi, f_eta)
        blade_region = np.zeros(mesh.shape, dtype=bool)
        blade_region[blatt] = True
        blockage = blockage_factor(t_theta, mesh.r, n_blades, blade_region=blade_region)

        mean = solve_mean_flow(
            mesh, swirl, f, blockage, discharge, blockage_on_rhs=blockage_on_rhs
        )

        relax_c = min(1.0, 0.5 + 0.5 * (it - 1) / max(1, periodic_ramp - 1))
        if relax_c < 1.0:
            limiters.append(f"periodischer Anteil auf {relax_c:.2f} gedaempft")
        periodic = solve_periodic(
            mesh, swirl, f, n_blades, n_harmonics,
            reference_normalisation=reference_normalisation,
        )

        c_xi = mean.c_xi + relax_c * periodic.c_xi_bl
        c_eta = mean.c_eta + relax_c * periodic.c_eta_bl
        c_theta = relax_c * periodic.c_theta_bl

        f_neu = solve_camber(
            mesh, swirl, c_xi, c_eta, c_theta, omega, f_leading_edge,
            le_index=le_index, te_index=te,
        )

        df = f_neu[blatt] - f[blatt]
        df_l2 = float(np.degrees(np.sqrt(np.mean(df**2))))
        df_max = float(np.degrees(np.max(np.abs(df))))
        relax_f = _relaxation_factor(df_l2, df_max)
        if relax_f <= 0.11:
            limiters.append(f"f-Relaxation am Anschlag ({relax_f:.2f})")

        f = relax_f * f_neu + (1.0 - relax_f) * f
        if smoothing > 0.0:
            f = smooth_spanwise(f, mesh.eta, smoothing)
            f[le_index] = f_leading_edge  # Stapelbedingung bleibt exakt

        c_neu = np.sqrt(mean.c_r**2 + mean.c_z**2)
        if c_alt is None:
            dc = np.inf
        else:
            skala = max(1e-30, float(np.sqrt(np.mean(c_neu**2))))
            dc = float(np.sqrt(np.mean((c_neu - c_alt) ** 2)) / skala)
        c_alt = c_neu

        history.append(
            IterationRecord(it, df_l2, df_max, dc, relax_f, relax_c, tuple(limiters))
        )
        if df_l2 < tol_f_deg and dc < tol_c_rel:
            converged = True
            break

    return DesignResult(
        f=f,
        mean=mean,
        periodic=periodic,
        blockage=blockage,
        converged=converged,
        history=history,
    )
