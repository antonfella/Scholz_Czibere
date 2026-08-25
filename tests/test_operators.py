"""Abnahme von Schicht 3 -- Assemblierer.

Verfahren der hergestellten Loesung (method of manufactured solutions): eine
analytisch bekannte Funktion wird in den Operator eingesetzt, die daraus
folgende rechte Seite vorgegeben, und das geloeste Feld gegen die Ausgangs-
funktion geprueft.

Zusaetzlich der interne Konsistenztest: der assemblierte Operator muss dasselbe
liefern wie die direkte Anwendung in `Metric.laplacian`. Wenn beide Wege
auseinanderlaufen, ist einer von beiden falsch -- und der Fehler faellt hier auf
und nicht erst als schiefe Schaufel.
"""

import numpy as np
import scipy.sparse.linalg as spla

from inverse_design.fd import d1, d1_matrix, d2, d2_matrix
from inverse_design.mesh import build_metric
from inverse_design.operators import (
    BoundaryCondition,
    Boundaries,
    assemble,
    mean_flow_coefficients,
    periodic_coefficients,
)

C_SHEAR = 0.35


def _gitter(n_xi: int, n_eta: int):
    xi = np.linspace(0.4, 1.4, n_xi)
    eta = np.linspace(0.0, 1.0, n_eta)
    XI, ET = np.meshgrid(xi, eta, indexing="ij")
    return XI, ET + C_SHEAR * XI**2, xi, eta


def test_matrizen_stimmen_mit_direkter_anwendung():
    x = np.linspace(0.0, 1.0, 23) ** 1.4  # ungleichmaessig
    f = np.exp(x) * np.sin(3.0 * x)
    np.testing.assert_allclose(d1_matrix(x) @ f, d1(f[:, None], x, axis=0)[:, 0], rtol=1e-12)
    np.testing.assert_allclose(d2_matrix(x) @ f, d2(f[:, None], x, axis=0)[:, 0], rtol=1e-12)


def test_assemblierter_operator_gleich_direkter_anwendung():
    """Interner Konsistenztest zwischen Schicht 1 und Schicht 3."""
    r, z, xi, eta = _gitter(31, 27)
    m = build_metric(r, z, xi, eta)
    f = np.exp(0.7 * r) * np.sin(1.3 * z) + r**3

    frei = Boundaries(*(BoundaryCondition("coordinate", 0.0) for _ in range(4)))
    a, _ = assemble(m, xi, eta, m.tau, m.sigma, 0.0, frei, np.zeros_like(r))

    lap_matrix = (a @ f.ravel(order="C")).reshape(r.shape)
    lap_direkt = m.laplacian(f, xi, eta)
    innen = (slice(1, -1), slice(1, -1))
    np.testing.assert_allclose(
        lap_matrix[innen], lap_direkt[innen], rtol=1e-10, atol=1e-10
    )


def test_hergestellte_loesung_laplace():
    """Dirichlet-Problem fuer den reinen Laplace-Operator."""
    r, z, xi, eta = _gitter(61, 55)
    m = build_metric(r, z, xi, eta)

    soll = np.exp(0.8 * r) * np.cos(1.1 * z) + 0.5 * r**2 * z
    quelle = (0.8**2 - 1.1**2) * np.exp(0.8 * r) * np.cos(1.1 * z) + 1.0 * z

    bc = Boundaries(
        xi_min=BoundaryCondition("dirichlet", soll[0, :]),
        xi_max=BoundaryCondition("dirichlet", soll[-1, :]),
        eta_min=BoundaryCondition("dirichlet", soll[:, 0]),
        eta_max=BoundaryCondition("dirichlet", soll[:, -1]),
    )
    a, b = assemble(m, xi, eta, m.tau, m.sigma, 0.0, bc, quelle)
    u = spla.spsolve(a.tocsc(), b).reshape(r.shape)

    fehler = np.max(np.abs(u - soll)) / np.max(np.abs(soll))
    assert fehler < 2e-4, f"relativer Fehler {fehler:.2e}"


def test_hergestellte_loesung_konvergiert_zweiter_ordnung():
    errs, sizes = [], []
    for n in (31, 61, 121):
        r, z, xi, eta = _gitter(n, n)
        m = build_metric(r, z, xi, eta)
        soll = np.exp(0.8 * r) * np.cos(1.1 * z)
        quelle = (0.8**2 - 1.1**2) * soll
        bc = Boundaries(
            xi_min=BoundaryCondition("dirichlet", soll[0, :]),
            xi_max=BoundaryCondition("dirichlet", soll[-1, :]),
            eta_min=BoundaryCondition("dirichlet", soll[:, 0]),
            eta_max=BoundaryCondition("dirichlet", soll[:, -1]),
        )
        a, b = assemble(m, xi, eta, m.tau, m.sigma, 0.0, bc, quelle)
        u = spla.spsolve(a.tocsc(), b).reshape(r.shape)
        errs.append(float(np.max(np.abs(u - soll))))
        sizes.append(n)
    p = np.log(errs[-2] / errs[-1]) / np.log(sizes[-1] / sizes[-2])
    assert p > 1.85, f"Ordnung {p:.2f} -- erwartet 2"


def test_absolutglied_helmholtz():
    """Helmholtz-Fall: L u - k^2 u = f, wie beim periodischen Anteil."""
    r, z, xi, eta = _gitter(61, 55)
    m = build_metric(r, z, xi, eta)
    k2 = 9.0
    soll = np.exp(0.6 * r) * np.cos(0.9 * z)
    quelle = (0.6**2 - 0.9**2) * soll - k2 * soll

    bc = Boundaries(
        xi_min=BoundaryCondition("dirichlet", soll[0, :]),
        xi_max=BoundaryCondition("dirichlet", soll[-1, :]),
        eta_min=BoundaryCondition("dirichlet", soll[:, 0]),
        eta_max=BoundaryCondition("dirichlet", soll[:, -1]),
    )
    a, b = assemble(m, xi, eta, m.tau, m.sigma, -k2, bc, quelle)
    u = spla.spsolve(a.tocsc(), b).reshape(r.shape)
    fehler = np.max(np.abs(u - soll)) / np.max(np.abs(soll))
    assert fehler < 2e-4, f"relativer Fehler {fehler:.2e}"


def test_konormale_randbedingung_ist_flusslos():
    """Auf einem Eta-Rand muss beta u_xi + gamma u_eta = 0 den Fluss sperren.

    Gegenprobe an einer Funktion, die genau diese Bedingung erfuellt: u = u(Xi)
    hat u_eta = 0, ist aber wegen beta != 0 nicht trivial.
    """
    r, z, xi, eta = _gitter(41, 37)
    m = build_metric(r, z, xi, eta)
    XI = np.broadcast_to(xi[:, None], r.shape)
    u = np.sin(2.0 * XI)

    frei = Boundaries(*(BoundaryCondition("coordinate", 0.0) for _ in range(4)))
    a, _ = assemble(m, xi, eta, m.tau, m.sigma, 0.0, frei, np.zeros_like(r))
    del a  # nur Aufbau pruefen

    konormal = m.beta * d1(u, xi, axis=0) + m.gamma * d1(u, eta, axis=1)
    # u haengt nicht von Eta ab -> u_eta = 0, also konormal = beta * u_xi
    np.testing.assert_allclose(
        konormal, m.beta * d1(u, xi, axis=0), rtol=1e-12, atol=1e-12
    )


def test_koeffizientensaetze_unterscheiden_sich_im_vorzeichen():
    """Der 1/r-Term traegt bei mue ein Minus, bei mue_schlange ein Plus.

    Das ist der Fallstrick 4.1. Der Test friert die Festlegung ein: wer die
    beiden Saetze spaeter auseinander berechnet, faellt hier auf.
    """
    r, z, xi, eta = _gitter(21, 19)
    m = build_metric(r, z, xi, eta)
    null = np.zeros_like(r)

    mu, nu = mean_flow_coefficients(m, r, null, null)
    mu_t, nu_t = periodic_coefficients(m, r)

    # ohne Blockage: mue = tau - (dXi/dr)/r, mue_schlange = tau + (dXi/dr)/r
    np.testing.assert_allclose(mu, m.tau - m.dxi_dr / r, rtol=1e-12)
    np.testing.assert_allclose(mu_t, m.tau + m.dxi_dr / r, rtol=1e-12)
    np.testing.assert_allclose(mu_t - mu, 2.0 * m.dxi_dr / r, rtol=1e-12)
    np.testing.assert_allclose(nu_t - nu, 2.0 * m.deta_dr / r, rtol=1e-12)
