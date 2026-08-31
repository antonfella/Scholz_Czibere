"""Inverses 3D-Designverfahren fuer axiale und diagonale Wasserturbinen.

Clean-Room-Implementierung aus den Gleichungen der Primaerliteratur; die
GPL-Referenzimplementierung wird ausschliesslich als Vergleichsorakel
ausgefuehrt, nicht als Vorlage gelesen (Entscheidung D4, 13.08.2026 --
siehe `Referenz/PHASE0_Referenzimplementierung.md`, Abschnitt 1).

Aufbau nach `Referenz/ARCHITEKTUR.md`.
"""

from .fd import d1, d1_matrix, d1_mixed, d2, d2_matrix
from .fields import (
    BlockageError,
    blockage_factor,
    swirl_from_extraction,
    tangential_thickness,
    thickness_profile,
)
from .loading import LoadingParameters, SpanwiseLoading, blend_weight
from .mesh import Mesh, Metric, build_metric
from .operators import (
    Boundaries,
    BoundaryCondition,
    assemble,
    mean_flow_coefficients,
    periodic_coefficients,
)

__all__ = [
    # Schicht 1 -- Gitter und Metrik
    "Mesh",
    "Metric",
    "build_metric",
    # Schicht 2 -- Vorgaben und Felder
    "LoadingParameters",
    "SpanwiseLoading",
    "blend_weight",
    "swirl_from_extraction",
    "thickness_profile",
    "tangential_thickness",
    "blockage_factor",
    "BlockageError",
    # Schicht 3 -- Operatoren
    "d1",
    "d2",
    "d1_mixed",
    "d1_matrix",
    "d2_matrix",
    "assemble",
    "Boundaries",
    "BoundaryCondition",
    "mean_flow_coefficients",
    "periodic_coefficients",
    # Schicht 0 -- Geometrie
    "Channel",
    "MeridionalContour",
    "chord_from_span_angle",
    "edge_fractions",
    "relative_flow_angle",
    "span_angle_from_chord",
    "span_angle_of_blade",
    "annular_duct",
    "bladed_mesh",
    "build_channel_mesh",
    # Schicht 4 -- Loeser
    "solve_mean_flow",
    "solve_periodic",
    "solve_camber",
    "max_harmonics",
    "phase_step",
    "BackflowError",
    "PhaseResolutionError",
    # Schicht 4c -- freie Wirbelstaerke (Stufe A)
    "ConvectedSwirl",
    "convected_vorticity",
    "fully_developed_psi",
    "quintic_step",
    # Schicht 5 -- Iteration
    "run_design",
    "smooth_spanwise",
    "DesignResult",
    # Schicht 6 -- Bewertung
    "pressure_difference",
    "torque_from_pressure",
    "torque_from_euler",
    "physical_periodic_velocity",
    # Schicht 7 -- Geometrie und Ausgabe
    "build_blade",
    "blade_angle",
    "write_surface_points",
    "BladeSurfaces",
    # Nachgeschaltete CFD-Geometrie
    "ConicalDraftTube",
]

from .camber import BackflowError, solve_camber  # noqa: E402
from .preliminary import (  # noqa: E402
    chord_from_span_angle,
    edge_fractions,
    relative_flow_angle,
    span_angle_from_chord,
    span_angle_of_blade,
)
from .channel import (  # noqa: E402
    Channel,
    MeridionalContour,
    annular_duct,
    bladed_mesh,
    build_channel_mesh,
)
from .geometry import (  # noqa: E402
    BladeSurfaces,
    blade_angle,
    build_blade,
    write_surface_points,
)
from .iterate import DesignResult, run_design, smooth_spanwise  # noqa: E402
from .loads import (  # noqa: E402
    physical_periodic_velocity,
    pressure_difference,
    torque_from_euler,
    torque_from_pressure,
)
from .meanflow import solve_mean_flow  # noqa: E402
from .vortex import (  # noqa: E402
    ConvectedSwirl,
    convected_vorticity,
    fully_developed_psi,
    quintic_step,
)
from .periodic import (  # noqa: E402
    PhaseResolutionError,
    max_harmonics,
    phase_step,
    solve_periodic,
)
from .draft_tube import ConicalDraftTube  # noqa: E402
