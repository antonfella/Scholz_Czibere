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
from .vortex import ConvectedSwirl, convected_vorticity, fully_developed_psi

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
    free_vorticity: bool = False,
) -> DesignResult:
    """Inverse Iteration ausfuehren.

    ``periodic_ramp`` faehrt den periodischen Anteil von der Haelfte auf den
    vollen Wert hoch; das entspricht dem Vorgehen der Referenz und stabilisiert
    die ersten Durchlaeufe.

    ``free_vorticity`` -- Modellerweiterung freie Wirbelstaerke, Stufe A
    (`Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`, Abschn. 10):
    spannweitig veraenderlicher Eintrittsdrall bei gleichfoermig drallfreiem
    Austritt. Die mittlere Stroemung bekommt den konvektierten Wirbelterm
    (Gl. 10.2/10.3) und die voll ausgebildeten Ein-/Austritts-Psi-Profile;
    der Schichtterm und die periodischen Quellen werden auf den Blattbereich
    beschraenkt (Secondary-Flow-Approximation nach Zangeneh 1996, siehe
    ``solve_periodic``). Die psi-Abhaengigkeit der
    neuen Terme wird als Fixpunkt in dieser aeusseren Iteration mitgefuehrt:
    ausgewertet wird am psi-Feld des vorigen Durchlaufs, im ersten Durchlauf
    wirkt nur die Quellenmaske. Beim Freiwirbel (Eintrittsdrall konstant
    ueber die Spannweite) sind alle neuen Terme exakt null; die
    Voreinstellung ``False`` laesst jeden bisherigen Pfad unveraendert (K1).
    """
    te = mesh.shape[0] - 1 if te_index is None else te_index
    blatt = slice(le_index, te + 1)

    f = np.repeat(f_leading_edge[None, :], mesh.shape[0], axis=0)
    c_alt: np.ndarray | None = None
    psi_alt: np.ndarray | None = None
    upstream = np.zeros(mesh.shape, dtype=bool)
    upstream[:le_index] = True
    psi_b = discharge / (2.0 * np.pi)
    history: list[IterationRecord] = []
    converged = False
    mean = periodic = blockage = None

    for it in range(1, max_iterations + 1):
        limiters: list[str] = []
        relax_w = 1.0

        f_xi = d1(f, mesh.xi, axis=0)
        f_eta = d1(f, mesh.eta, axis=1)
        t_theta = tangential_thickness(thickness_normal, mesh.r, mesh.metric, f_xi, f_eta)
        blade_region = np.zeros(mesh.shape, dtype=bool)
        blade_region[blatt] = True
        blockage = blockage_factor(t_theta, mesh.r, n_blades, blade_region=blade_region)

        # Bei exakt konstantem Eintrittsdrall ist die Erweiterung exakt der
        # Standardpfad (K1): alle Wirbelterme sind null, und das bisherige
        # Randprofil gleichfoermiger Normalgeschwindigkeit ist die exakte
        # Loesung der Gl. (10.3). Der Vergleich auf ptp = 0 ist kein
        # Toleranzbegrenzer, sondern der exakte Grenzfall.
        variabel = float(np.ptp(swirl[le_index])) > 0.0
        if free_vorticity and variabel and psi_alt is not None:
            # Konvektierte Zustroem-Wirbelstaerke am psi-Feld des vorigen
            # Durchlaufs (Fixpunkt); s_in(psi) aus den Stuetzpaaren an der
            # Vorderkantenlinie, wo der Drall die Entwurfsvorgabe ist.
            # Der Term wird wie der periodische Anteil ueber die ersten
            # Durchlaeufe hochgefahren -- volles Aufschalten in Durchlauf 2
            # trifft auf ein noch nicht angepasstes f und reisst das
            # Charakteristikenverfahren (beobachtet am Schwesterfall).
            # Konvergenz zaehlt erst, wenn die Rampe bei 1 angekommen ist.
            relax_w = min(1.0, (it - 1) / max(1, periodic_ramp - 1))
            if relax_w < 1.0:
                limiters.append(f"Wirbelterm auf {relax_w:.2f} gedaempft")
            dist = ConvectedSwirl(psi_alt[le_index], swirl[le_index])
            extra = relax_w * convected_vorticity(
                mesh.r, psi_alt, dist, omega, upstream)
            psi_in = fully_developed_psi(
                mesh.r[0],
                lambda rr, p: -relax_w * dist(p) * dist.d(p), psi_b)
            psi_out = fully_developed_psi(
                mesh.r[-1],
                lambda rr, p: -relax_w * rr**2 * omega * dist.d(p), psi_b)
            # Modellgrenze, kein stiller Begrenzer: ein nicht monotones
            # Randprofil heisst Rueckstroemung im voll ausgebildeten
            # Zustand -- die Arbeitsvariation ist fuer Variante (a)
            # (gleichfoermig drallfreier Austritt) zu stark.
            for name, profil in (("Einlauf", psi_in), ("Auslauf", psi_out)):
                if np.any(np.diff(profil) < 0.0):
                    raise RuntimeError(
                        f"{name}-Randprofil nicht monoton (Rueckstroemung im "
                        f"voll ausgebildeten Profil): die spannweitige "
                        f"Arbeitsvariation ueberschreitet die Stufe-A-Grenze."
                    )
            mean = solve_mean_flow(
                mesh, swirl, f, blockage, discharge,
                blockage_on_rhs=blockage_on_rhs,
                extra_vorticity=extra, sheet_region=blade_region,
                psi_inlet=psi_in, psi_outlet=psi_out,
            )
        elif free_vorticity and variabel:
            # erster Durchlauf: noch kein psi-Feld -- nur die Quellenmaske
            mean = solve_mean_flow(
                mesh, swirl, f, blockage, discharge,
                blockage_on_rhs=blockage_on_rhs, sheet_region=blade_region,
            )
        else:
            mean = solve_mean_flow(
                mesh, swirl, f, blockage, discharge, blockage_on_rhs=blockage_on_rhs
            )
        # psi-Fixpunkt fuer den Wirbelterm mit halber Schrittweite: der
        # Wirbelterm wird am psi des vorigen Durchlaufs ausgewertet, und
        # volle Schritte koennen dabei in einen stationaeren Zweierzyklus
        # laufen (beobachtet am H15-Fall: df friert oberhalb der Toleranz
        # ein, ohne zu fallen oder zu wachsen).
        psi_alt = mean.psi if psi_alt is None else 0.5 * (mean.psi + psi_alt)

        relax_c = min(1.0, 0.5 + 0.5 * (it - 1) / max(1, periodic_ramp - 1))
        if relax_c < 1.0:
            limiters.append(f"periodischer Anteil auf {relax_c:.2f} gedaempft")
        periodic = solve_periodic(
            mesh, swirl, f, n_blades, n_harmonics,
            reference_normalisation=reference_normalisation,
            source_region=blade_region if (free_vorticity and variabel) else None,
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

        # Grenzzyklus-Brecher (nur Modellerweiterung; Standardpfad bitgleich):
        # nahe der Machbarkeitsgrenze kann die f<->Periodik-Kopplung in einen
        # stationaeren Zyklus laufen -- df friert oberhalb der Toleranz ein,
        # ohne zu fallen oder zu wachsen (beobachtet am H15-nu-0,45-Fall,
        # HERLEITUNG Abschn. 12.4). Erkannt wird Stagnation ueber vier
        # Durchlaeufe; gebrochen wird durch Mittelung mit der Voriteration
        # (daempft die Zyklus-Mode exakt) -- protokolliert, kein stiller
        # Begrenzer.
        zyklus = (free_vorticity and len(history) >= 3
                  and df_l2 > tol_f_deg
                  and all(abs(h.df_l2_deg - df_l2) < 0.05 * df_l2
                          for h in history[-3:]))
        f_voriteration = f

        f = relax_f * f_neu + (1.0 - relax_f) * f
        if zyklus:
            f = 0.5 * (f + f_voriteration)
            limiters.append("Grenzzyklus erkannt: f mit Voriteration gemittelt")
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
        if df_l2 < tol_f_deg and dc < tol_c_rel and relax_w >= 1.0:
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
