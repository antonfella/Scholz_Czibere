"""Abnahme von Schicht 5 -- aeussere Iteration."""

import numpy as np
import pytest

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.fields import swirl_from_extraction, thickness_profile
from inverse_design.iterate import run_design, smooth_spanwise
from inverse_design.loading import LoadingParameters, SpanwiseLoading

# Auslegungspunkt eines kleinen Axiallaufrads. Die Werte sind nicht beliebig:
# bei zu schwerer Belastung kehrt die Meridiangeschwindigkeit um und der
# Mittelflaechenloeser meldet zu Recht Rueckstroemung. Hier gilt
# C_m = 5,99 m/s, C_theta = 7,1 m/s am Bezugsradius, H = E/g = 4,6 m.
R_HUB, R_SHROUD, LENGTH = 0.30, 0.55, 0.60
Q, OMEGA, B = 4.0, 15.0, 13


def _fall(n_xi=41, n_eta=25, drall_ein=3.0):
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=201), n_xi, n_eta)
    le, te = 6, n_xi - 7
    mhat = np.zeros(mesh.shape)
    frac = np.clip(
        (mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0
    )
    mhat[:] = frac[:, None]
    span = np.broadcast_to(mesh.eta[None, :], mesh.shape)

    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.1),
        shroud=LoadingParameters(0.22, 0.78, 0.4),
    )
    extraction = load.normalized(mhat, span, drall_ein, axis=0)
    extraction[:le] = 0.0
    extraction[te + 1 :] = 0.0
    swirl = swirl_from_extraction(extraction, mhat, drall_ein, axis=0)

    t_n = thickness_profile(
        np.array([0.0, 0.02, 0.30, 0.75, 1.0]),
        np.array([0.0, 0.03, 0.07, 0.04, 0.006]),
        mhat,
        reference_length=0.25,
    )
    t_n[:le] = 0.0
    t_n[te + 1 :] = 0.0
    return mesh, swirl, t_n, le, te


# ----------------------------------------------------------------- Glaettung


def test_glaettung_laesst_geraden_unveraendert():
    """Tikhonov auf die zweite Ableitung: Geraden sind im Nullraum."""
    eta = np.linspace(0.0, 1.0, 33)
    f = np.tile(2.0 - 3.0 * eta, (5, 1))
    np.testing.assert_allclose(smooth_spanwise(f, eta, 1e-3), f, atol=1e-8)


def test_glaettung_daempft_rauschen():
    rng = np.random.default_rng(0)
    eta = np.linspace(0.0, 1.0, 65)
    glatt = np.sin(2.0 * eta)[None, :].repeat(3, axis=0)
    rauh = glatt + 0.02 * rng.standard_normal(glatt.shape)
    aus = smooth_spanwise(rauh, eta, 1e-6)
    assert np.max(np.abs(aus - glatt)) < np.max(np.abs(rauh - glatt))


def test_glaettung_erzwingt_keine_polynomform():
    """Anders als der Polynomfit der Referenz bleibt eine feine Struktur erhalten.

    Eine Funktion mit sieben Halbwellen laesst sich durch ein Polynom
    6. Grades nicht darstellen; die Regularisierung muss sie im Wesentlichen
    durchlassen.
    """
    eta = np.linspace(0.0, 1.0, 129)
    f = np.sin(7.0 * np.pi * eta)[None, :].repeat(2, axis=0)
    aus = smooth_spanwise(f, eta, 1e-9)
    assert np.max(np.abs(aus - f)) / np.max(np.abs(f)) < 0.05

    passung = np.polyfit(eta, f[0], 6)
    polynom = np.polyval(passung, eta)
    assert np.max(np.abs(polynom - f[0])) / np.max(np.abs(f[0])) > 0.5


# ----------------------------------------------------------------- Iteration


def test_iteration_konvergiert():
    mesh, swirl, t_n, le, te = _fall()
    f_le = np.zeros(mesh.shape[1])
    erg = run_design(
        mesh, swirl, t_n, f_le, B, OMEGA, Q,
        le_index=le, te_index=te, max_iterations=40,
    )
    assert erg.converged, [
        (h.iteration, round(h.df_l2_deg, 3), round(h.dc_rel, 5)) for h in erg.history
    ]
    assert erg.history[-1].df_l2_deg < 0.1
    assert len(erg.history) < 40


def test_konvergenz_ist_im_wesentlichen_monoton():
    mesh, swirl, t_n, le, te = _fall()
    erg = run_design(
        mesh, swirl, t_n, np.zeros(mesh.shape[1]), B, OMEGA, Q,
        le_index=le, te_index=te,
    )
    df = [h.df_l2_deg for h in erg.history]
    # ab dem dritten Durchlauf darf es nicht mehr ansteigen
    assert all(a >= b * 0.99 for a, b in zip(df[2:], df[3:])), df


def test_stapelbedingung_ueberlebt_die_iteration():
    mesh, swirl, t_n, le, te = _fall()
    f_le = 0.25 * np.sin(np.pi * mesh.eta)
    erg = run_design(
        mesh, swirl, t_n, f_le, B, OMEGA, Q, le_index=le, te_index=te, smoothing=1e-7
    )
    np.testing.assert_allclose(erg.f[le], f_le, atol=1e-12)


def test_begrenzer_werden_protokolliert():
    """Keine stillen Begrenzer -- die Daempfung des periodischen Anteils
    muss in den ersten Durchlaeufen sichtbar sein und spaeter verschwinden."""
    mesh, swirl, t_n, le, te = _fall()
    erg = run_design(
        mesh, swirl, t_n, np.zeros(mesh.shape[1]), B, OMEGA, Q,
        le_index=le, te_index=te, periodic_ramp=10,
    )
    assert any("periodisch" in s for s in erg.history[0].limiters)
    if erg.converged and len(erg.history) >= 10:
        assert erg.limiters_active == () or all(
            "periodisch" not in s for s in erg.limiters_active
        )


# Leichter belasteter Punkt fuer Vergleichsrechnungen. Noetig, weil Varianten
# mit weniger Blockage naeher an der Rueckstroemgrenze liegen -- die
# Querschnittsverengung durch die Schaufeldicke beschleunigt die
# Meridianstroemung und stabilisiert damit die Charakteristikenintegration.
OMEGA_LEICHT, DRALL_LEICHT = 8.0, 1.5


def test_blockage_wirkt_auf_das_ergebnis():
    mesh, swirl, t_n, le, te = _fall(drall_ein=DRALL_LEICHT)
    f_le = np.zeros(mesh.shape[1])
    duenn = run_design(
        mesh, swirl, 0.1 * t_n, f_le, B, OMEGA_LEICHT, Q, le_index=le, te_index=te
    )
    dick = run_design(
        mesh, swirl, t_n, f_le, B, OMEGA_LEICHT, Q, le_index=le, te_index=te
    )
    assert np.max(np.abs(dick.f - duenn.f)) > 1e-3
    assert dick.blockage.min() < duenn.blockage.min()


def test_pruefpunkt_blockage_auf_der_rechten_seite_durchgereicht():
    """Der offene Punkt aus dem Gleichungsabgleich bleibt bis oben schaltbar.

    Entschieden wird er nicht hier, sondern am Orakel -- geprueft wird nur, dass
    der Schalter bis in das Ergebnis durchgereicht wird und wirkt.
    """
    mesh, swirl, t_n, le, te = _fall(drall_ein=DRALL_LEICHT)
    f_le = np.zeros(mesh.shape[1])
    a = run_design(mesh, swirl, t_n, f_le, B, OMEGA_LEICHT, Q,
                   le_index=le, te_index=te, blockage_on_rhs=True)
    b = run_design(mesh, swirl, t_n, f_le, B, OMEGA_LEICHT, Q,
                   le_index=le, te_index=te, blockage_on_rhs=False)
    assert np.max(np.abs(a.f - b.f)) > 1e-6


def test_nicht_konvergierter_lauf_wird_gemeldet():
    mesh, swirl, t_n, le, te = _fall()
    erg = run_design(
        mesh, swirl, t_n, np.zeros(mesh.shape[1]), B, OMEGA, Q,
        le_index=le, te_index=te, max_iterations=2,
    )
    assert not erg.converged
    assert len(erg.history) == 2
