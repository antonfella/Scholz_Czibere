"""Abnahme der abgeleiteten Felder (Schicht 2).

Abnahmekriterien nach `Referenz/ARCHITEKTUR.md`: Euler-Bilanz strukturell
geschlossen, keine negativen Dicken, Blockage ueber der Grenze.
"""

import numpy as np
import pytest

from inverse_design.fields import (
    BlockageError,
    blockage_factor,
    swirl_from_extraction,
    tangential_thickness,
    thickness_profile,
)
from inverse_design.loading import LoadingParameters, SpanwiseLoading
from inverse_design.mesh import build_metric

C_SHEAR = 0.35


def _gitter(n_xi=61, n_eta=41):
    xi = np.linspace(0.4, 1.4, n_xi)
    eta = np.linspace(0.0, 1.0, n_eta)
    XI, ET = np.meshgrid(xi, eta, indexing="ij")
    return XI, ET + C_SHEAR * XI**2, xi, eta


# --------------------------------------------------------------- Drallfeld


def test_euler_bilanz_ist_strukturell_geschlossen():
    """Der Austrittsdrall trifft den Sollwert exakt -- ohne Assertion."""
    mhat = np.linspace(0.0, 1.0, 401)
    span = np.linspace(0.0, 1.0, 21)
    M, S = np.meshgrid(mhat, span, indexing="ij")

    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.2),
        shroud=LoadingParameters(0.18, 0.80, 0.8),
    )
    ein = 42.0
    extraction = load.normalized(M, S, ein, axis=0)  # ganzer Drall wird entnommen
    swirl = swirl_from_extraction(extraction, M, ein, axis=0)

    np.testing.assert_allclose(swirl[0, :], ein, rtol=1e-12)
    np.testing.assert_allclose(swirl[-1, :], 0.0, atol=1e-9)


def test_drall_faellt_monoton_bei_positiver_entnahme():
    mhat = np.linspace(0.0, 1.0, 201)
    span = np.linspace(0.0, 1.0, 9)
    M, S = np.meshgrid(mhat, span, indexing="ij")
    load = SpanwiseLoading(LoadingParameters(0.25, 0.75), LoadingParameters(0.25, 0.75))
    swirl = swirl_from_extraction(load.normalized(M, S, 10.0, axis=0), M, 10.0, axis=0)
    assert np.all(np.diff(swirl, axis=0) <= 1e-12)


def test_restdrall_am_austritt_ist_vorgebbar():
    """Aufhebung der Annahme 'drallfreier Austritt' braucht keinen Umbau."""
    mhat = np.linspace(0.0, 1.0, 201)
    span = np.linspace(0.0, 1.0, 9)
    M, S = np.meshgrid(mhat, span, indexing="ij")
    load = SpanwiseLoading(LoadingParameters(0.25, 0.75), LoadingParameters(0.25, 0.75))
    ein, aus = 30.0, 4.5
    extraction = load.normalized(M, S, ein - aus, axis=0)
    swirl = swirl_from_extraction(extraction, M, ein, axis=0)
    np.testing.assert_allclose(swirl[-1, :], aus, atol=1e-9)


# --------------------------------------------------------------- Dicke


def test_dickenverteilung_ohne_ueberschwinger():
    """PCHIP darf zwischen den Stuetzstellen nicht unter null gehen."""
    nodes = np.array([0.0, 0.015, 0.18, 0.70, 1.0])
    vals = np.array([0.0, 0.046, 0.104, 0.064, 0.010])
    m = np.linspace(0.0, 1.0, 2001)
    t = thickness_profile(nodes, vals, m, reference_length=0.5)
    assert np.all(t >= 0.0), "negative Dicke"
    assert np.max(t) <= 0.5 * np.max(vals) * (1.0 + 1e-9), "Ueberschwinger nach oben"


def test_dickenverteilung_trifft_die_stuetzstellen():
    nodes = np.array([0.0, 0.2, 0.6, 1.0])
    vals = np.array([0.0, 0.08, 0.05, 0.01])
    t = thickness_profile(nodes, vals, nodes, reference_length=2.0)
    np.testing.assert_allclose(t, 2.0 * vals, rtol=1e-12)


def test_negative_dickenvorgabe_wird_abgewiesen():
    with pytest.raises(ValueError, match="negative"):
        thickness_profile(np.array([0.0, 1.0]), np.array([0.1, -0.01]), np.array([0.5]), 1.0)


# --------------------------------------------------------------- t_theta


def test_tangentialdicke_bei_ungewoelbter_mittelflaeche():
    """f = const -> Faktor eins, t_theta = t_n."""
    r, z, xi, eta = _gitter(21, 17)
    m = build_metric(r, z, xi, eta)
    t_n = np.full_like(r, 0.03)
    null = np.zeros_like(r)
    np.testing.assert_allclose(tangential_thickness(t_n, r, m, null, null), t_n, rtol=1e-14)


def test_tangentialdicke_waechst_mit_der_woelbung():
    r, z, xi, eta = _gitter(21, 17)
    m = build_metric(r, z, xi, eta)
    t_n = np.full_like(r, 0.03)
    null = np.zeros_like(r)
    schwach = tangential_thickness(t_n, r, m, np.full_like(r, 0.2), null)
    stark = tangential_thickness(t_n, r, m, np.full_like(r, 1.0), null)
    assert np.all(stark > schwach)
    assert np.all(schwach >= t_n)


def test_tangentialdicke_gegen_geschlossene_formel():
    """Auf dem analytischen Gitter ist alpha = 1, beta = -2cr, gamma = 1+4c^2r^2."""
    r, z, xi, eta = _gitter(25, 21)
    m = build_metric(r, z, xi, eta)
    t_n = np.full_like(r, 0.02)
    f_xi = 0.7 * np.ones_like(r)
    f_eta = -0.4 * np.ones_like(r)
    quad = 1.0 * f_xi**2 + 2.0 * (-2 * C_SHEAR * r) * f_xi * f_eta + (
        1.0 + 4 * C_SHEAR**2 * r**2
    ) * f_eta**2
    soll = t_n * np.sqrt(1.0 + r**2 * quad)
    np.testing.assert_allclose(
        tangential_thickness(t_n, r, m, f_xi, f_eta), soll, rtol=1e-10
    )


# --------------------------------------------------------------- Blockage


def test_blockage_ist_eins_ohne_dicke():
    r = np.full((5, 4), 0.4)
    bf = blockage_factor(np.zeros_like(r), r, n_blades=13)
    np.testing.assert_allclose(bf, 1.0, rtol=1e-14)


def test_blockage_faellt_mit_schaufelzahl():
    r = np.full((5, 4), 0.4)
    t = np.full_like(r, 0.01)
    assert np.all(blockage_factor(t, r, 20) < blockage_factor(t, r, 8))


def test_zu_hohe_blockage_wird_abgewiesen():
    r = np.full((5, 4), 0.30)
    t = np.full_like(r, 0.12)  # sehr dick
    with pytest.raises(BlockageError, match="Blockage"):
        blockage_factor(t, r, n_blades=16)


def test_blockage_grenze_nur_im_schaufelbereich():
    """Ausserhalb der Schaufel darf die Blockage beliebig sein -- dort ist sie eins."""
    r = np.full((6, 4), 0.30)
    t = np.zeros_like(r)
    t[2:4] = 0.12  # nur dort dick
    bereich = np.zeros_like(r, dtype=bool)
    bereich[0:2] = True  # Schaufelbereich liegt woanders
    bf = blockage_factor(t, r, 16, blade_region=bereich)
    assert np.all(bf[bereich] > 0.20)
    assert np.any(bf[2:4] < 0.20)
