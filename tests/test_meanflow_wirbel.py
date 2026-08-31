"""K2-Abnahme der erweiterten mittleren Stroemung (freie Wirbelstaerke).

Der 2D-Loeser mit ``extra_vorticity`` muss im schaufellosen Ringkanal die
unabhaengige Bragg-Hawthorne-Referenz treffen
(Referenz/_wirbel/bragg_hawthorne.py; HERLEITUNG_FREIE_WIRBELSTAERKE.md,
Abschn. 9 K2 und 10.6). Die Referenz teilt keine Zwischengroesse mit dem
Loeser: anderes Gitter (1D), anderer Aufbau (Newton auf der (r)-Form),
geschlossene Loesungen als Anker.
"""

import os
import sys

import numpy as np

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.meanflow import solve_mean_flow

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "Referenz", "_wirbel"))

from bragg_hawthorne import bessel_referenz, scher_referenz  # noqa: E402

R_HUB, R_SHROUD, LENGTH = 0.5, 1.0, 0.8
PSI_B = 1.0
Q = 2.0 * np.pi * PSI_B


def _kanal(n_xi=41, n_eta=81):
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=301),
                              n_xi, n_eta)
    null = np.zeros(mesh.shape)
    eins = np.ones(mesh.shape)
    kein_blatt = np.zeros(mesh.shape, dtype=bool)
    return mesh, null, eins, kein_blatt


def test_scherfall_trifft_die_referenz():
    """s = 0, H'(psi) = c: omega_theta = -r*c, psi-unabhaengig (ein Loesen)."""
    c = -4.0
    mesh, null, eins, kein_blatt = _kanal()
    r_linie = mesh.r[0]
    exakt = scher_referenz(r_linie, R_HUB, R_SHROUD, c, PSI_B)

    mean = solve_mean_flow(mesh, null, null, eins, Q,
                           extra_vorticity=-mesh.r * c,
                           sheet_region=kein_blatt,
                           psi_inlet=exakt, psi_outlet=exakt)
    fehler = float(np.max(np.abs(mean.psi[mesh.shape[0] // 2] - exakt)))
    assert fehler < 1e-4, fehler


def test_besselfall_trifft_die_referenz():
    """s(psi) = k*psi, H = const: omega_theta = k^2 psi / r, Fixpunkt."""
    k = 3.0
    mesh, null, eins, kein_blatt = _kanal()
    r_linie = mesh.r[0]
    exakt = bessel_referenz(r_linie, R_HUB, R_SHROUD, k, PSI_B)

    psi = np.broadcast_to(
        PSI_B * (r_linie**2 - R_HUB**2) / (R_SHROUD**2 - R_HUB**2),
        mesh.shape).copy()
    relax = 0.8
    for _ in range(120):
        mean = solve_mean_flow(mesh, null, null, eins, Q,
                               extra_vorticity=k**2 * psi / mesh.r,
                               sheet_region=kein_blatt,
                               psi_inlet=exakt, psi_outlet=exakt)
        neu = relax * mean.psi + (1.0 - relax) * psi
        delta = float(np.max(np.abs(neu - psi)))
        psi = neu
        if delta < 1e-10 * PSI_B:
            break
    else:
        raise AssertionError(f"Fixpunkt nicht konvergiert, delta={delta:.2e}")

    fehler = float(np.max(np.abs(psi[mesh.shape[0] // 2] - exakt)))
    assert fehler < 2e-4, fehler


def test_voreinstellung_bleibt_bitidentisch():
    """K1-Wächter auf Funktionsebene: die neuen Parameter in neutraler
    Stellung liefern bitgleich dieselbe Loesung wie die Voreinstellung."""
    mesh, null, eins, _ = _kanal(n_xi=21, n_eta=17)
    swirl = 0.7 * np.ones(mesh.shape) * mesh.r  # irgendein glattes Feld
    f = 0.05 * np.broadcast_to(mesh.xi[:, None], mesh.shape)

    alt = solve_mean_flow(mesh, swirl, f, eins, Q)
    neu = solve_mean_flow(mesh, swirl, f, eins, Q,
                          extra_vorticity=np.zeros(mesh.shape),
                          sheet_region=np.ones(mesh.shape, dtype=bool))
    assert np.array_equal(alt.psi, neu.psi)
