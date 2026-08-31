"""Abnahme Schicht 4c -- Verdrahtung der freien Wirbelstaerke (Stufe A).

Geprueft wird auf drei Ebenen:

1. Das voll ausgebildete Randprofil (`fully_developed_psi`) gegen die
   geschlossenen Ankerloesungen der K2-Referenz (Bessel- und Scherfall) --
   dieselben Anker, an denen `Referenz/_wirbel/bragg_hawthorne.py`
   selbstverifiziert ist.
2. Der Freiwirbel-Grenzfall **exakt** (K1 auf Termebene): konstanter
   Eintrittsdrall macht alle neuen Terme zu Nullfeldern, und das Randprofil
   faellt auf psi ~ r^2 zurueck -- identisch zum bisherigen Profil aus
   gleichfoermiger Normalgeschwindigkeit.
3. `run_design` mit ``free_vorticity=True`` bei konstantem Drall gegen die
   Voreinstellung (K1 auf Iterationsebene): gleiche Loesung bis auf
   Rundung der unterschiedlich aufgebauten, analytisch identischen
   Randprofile.
"""

import os
import sys

import numpy as np
import pytest

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.fields import swirl_from_extraction, thickness_profile
from inverse_design.iterate import run_design
from inverse_design.loading import LoadingParameters, SpanwiseLoading
from inverse_design.periodic import solve_periodic
from inverse_design.vortex import (
    ConvectedSwirl,
    convected_vorticity,
    fully_developed_psi,
    quintic_step,
)

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "Referenz", "_wirbel"))

from bragg_hawthorne import bessel_referenz, scher_referenz  # noqa: E402

R_HUB, R_SHROUD = 0.5, 1.0
PSI_B = 1.0


# ------------------------------------------------- Randprofil (Codestelle 4)

def test_randprofil_trifft_den_besselfall():
    """s(psi) = k*psi, H = const -- geschlossene Loesung r*[A J1 + B Y1]."""
    k = 3.0
    r = np.linspace(R_HUB, R_SHROUD, 81)
    psi = fully_developed_psi(r, lambda rr, p: -k**2 * p, PSI_B, n_grid=801)
    exakt = bessel_referenz(r, R_HUB, R_SHROUD, k, PSI_B)
    assert float(np.max(np.abs(psi - exakt))) < 2e-5


def test_randprofil_trifft_den_scherfall():
    """s = 0, H'(psi) = c -- die Struktur der Stufe-A-Abstroemung."""
    c = -4.0
    r = np.linspace(R_HUB, R_SHROUD, 81)
    psi = fully_developed_psi(r, lambda rr, p: c * rr**2, PSI_B, n_grid=801)
    exakt = scher_referenz(r, R_HUB, R_SHROUD, c, PSI_B)
    assert float(np.max(np.abs(psi - exakt))) < 2e-5


def test_randprofil_freiwirbel_ist_das_bisherige_profil():
    """rhs = 0 gibt psi ~ r^2 -- das Profil gleichfoermiger Normalgeschwindigkeit.

    r^2 liegt im Nullraum des Differenzensterns (zweite Ordnung, exakt fuer
    Polynome bis Grad 2), also muss das auf Maschinengenauigkeit stimmen --
    K1 auf Gleichungsebene, nicht nur "klein".
    """
    r = np.linspace(R_HUB, R_SHROUD, 81)
    psi = fully_developed_psi(r, lambda rr, p: np.zeros_like(rr), PSI_B)
    exakt = PSI_B * (r**2 - R_HUB**2) / (R_SHROUD**2 - R_HUB**2)
    assert float(np.max(np.abs(psi - exakt))) < 1e-12 * PSI_B


# ------------------------------------------- konvektierter Term (Gl. 10.2/3)

def test_konvektierter_term_verschwindet_beim_freiwirbel_exakt():
    """K1: konstantes s_in macht das omega_theta-Feld zum exakten Nullfeld."""
    psi_le = np.linspace(0.0, PSI_B, 17)
    dist = ConvectedSwirl(psi_le, np.full(17, 3.0))
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, 0.6, n=201), 21, 17)
    psi = np.broadcast_to(np.linspace(0.0, PSI_B, 17)[None, :], mesh.shape)
    upstream = np.zeros(mesh.shape, dtype=bool)
    upstream[:5] = True
    feld = convected_vorticity(mesh.r, psi, dist, 15.0, upstream)
    assert np.all(feld == 0.0)


def test_konvektierter_term_hat_die_richtige_form():
    """Lineares s_in(psi): stromauf s*s'/r, sonst r*omega*s', punktweise."""
    omega = 15.0
    k = 2.0
    psi_le = np.linspace(0.0, PSI_B, 33)
    dist = ConvectedSwirl(psi_le, 1.0 + k * psi_le)
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, 0.6, n=201), 21, 17)
    psi = np.broadcast_to(
        PSI_B * (mesh.r[0]**2 - R_HUB**2)[None, :]
        / (R_SHROUD**2 - R_HUB**2), mesh.shape)
    upstream = np.zeros(mesh.shape, dtype=bool)
    upstream[:5] = True
    feld = convected_vorticity(mesh.r, psi, dist, omega, upstream)
    s = 1.0 + k * psi
    soll = np.where(upstream, s * k / mesh.r, mesh.r * omega * k)
    np.testing.assert_allclose(feld, soll, rtol=1e-10)


def test_nicht_monotones_psi_wird_gemeldet():
    """Kein stiller Begrenzer: unphysikalisches psi an der VK ist ein Befund."""
    psi_le = np.array([0.0, 0.5, 0.4, 1.0])
    with pytest.raises(ValueError, match="monoton"):
        ConvectedSwirl(psi_le, np.ones(4))


def test_glatte_stufe_hat_nullsteigung_an_den_raendern():
    """Randabflachung (K6): Werte 0/1, Steigung 0 an beiden Enden."""
    x = np.linspace(0.0, 1.0, 1001)
    y = quintic_step(x)
    assert y[0] == 0.0 and y[-1] == 1.0
    h = x[1] - x[0]
    assert abs((y[1] - y[0]) / h) < 1e-4
    assert abs((y[-1] - y[-2]) / h) < 1e-4
    assert np.all(np.diff(y) >= 0.0)


# ------------------------------------------------ Quellenmaske (periodisch)

def _periodik_fall():
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, 0.6, n=201), 41, 17)
    le, te = 8, 32
    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    # spannweitig veraenderlicher Drall, ausserhalb des Blattes konstant
    # fortgesetzt -- genau die Lage, in der Phantomquellen entstehen
    rcu = 2.0 + 1.0 * mesh.eta
    swirl = (1.0 - frac[:, None]) * rcu[None, :]
    f = 0.3 * np.broadcast_to(frac[:, None], mesh.shape)
    blatt = np.zeros(mesh.shape, dtype=bool)
    blatt[le:te + 1] = True
    return mesh, swirl, f, blatt


def test_quellenmaske_voreinstellung_ist_bitidentisch():
    mesh, swirl, f, blatt = _periodik_fall()
    alt = solve_periodic(mesh, swirl, f, 6, 1)
    neu = solve_periodic(mesh, swirl, f, 6, 1,
                         source_region=np.ones(mesh.shape, dtype=bool))
    assert np.array_equal(alt.phi_cos[0], neu.phi_cos[0])
    assert np.array_equal(alt.phi_sin[0], neu.phi_sin[0])


def test_quellenmaske_entfernt_phantomquellen():
    """Bei veraenderlichem Drall muss die Maske die Loesung veraendern --
    sonst schaltet sie die Phantomquellen gar nicht ab.

    Stromauf ist f = 0, also nBf = 0: die Kosinus-Quelle (~sin(nBf))
    verschwindet dort von selbst, die Phantomquelle sitzt in der
    **Sinus**-Komponente (~cos(nBf) * Laplace(rCtheta) / nB).
    """
    mesh, swirl, f, blatt = _periodik_fall()
    alt = solve_periodic(mesh, swirl, f, 6, 1)
    neu = solve_periodic(mesh, swirl, f, 6, 1, source_region=blatt)
    assert not np.allclose(alt.phi_sin[0], neu.phi_sin[0])


# ------------------------------------------ run_design im Freiwirbel-Grenzfall

def test_run_design_freiwirbel_grenzfall(n_xi=41, n_eta=17):
    """K1 auf Iterationsebene: free_vorticity=True bei konstantem Drall
    liefert dieselbe Loesung wie die Voreinstellung."""
    mesh = build_channel_mesh(annular_duct(0.30, 0.55, 0.60, n=301), n_xi, n_eta)
    le, te = int(0.15 * n_xi), int(0.85 * n_xi)
    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(frac[:, None], mesh.shape)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.1),
        shroud=LoadingParameters(0.22, 0.78, 0.4),
    )
    swirl = swirl_from_extraction(load.normalized(M, S, 3.0, axis=0), M, 3.0, axis=0)
    t_n = thickness_profile(
        np.array([0.0, 0.02, 0.30, 0.75, 1.0]),
        np.array([0.0, 0.03, 0.07, 0.04, 0.006]),
        M, reference_length=0.25,
    )
    t_n[:le] = 0.0
    t_n[te + 1:] = 0.0

    alt = run_design(mesh, swirl, t_n, np.zeros(n_eta), 13, 15.0, 4.0,
                     le_index=le, te_index=te)
    neu = run_design(mesh, swirl, t_n, np.zeros(n_eta), 13, 15.0, 4.0,
                     le_index=le, te_index=te, free_vorticity=True)
    assert alt.converged and neu.converged
    # bitgenau: bei konstantem Eintrittsdrall ist die Erweiterung exakt
    # der Standardpfad (alle Terme exakt null, Randprofile unveraendert)
    assert np.array_equal(neu.f, alt.f)
    assert np.array_equal(neu.mean.psi, alt.mean.psi)
