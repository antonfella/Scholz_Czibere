"""Abnahme von Schicht 1 -- Gitter und Metrik.

Drei Tests, alle ohne Stroemungsloeser (`Referenz/ARCHITEKTUR.md`, Schicht 1):

  1. analytisches Testgitter mit geschlossen bekannter Metrik
  2. Skaleninvarianz gegen Umparametrisierung von Xi und Eta
  3. Ordnungsmessung des krummlinigen Laplace-Operators

Das analytische Gitter ist die Scherung

    r = Xi,   z = Eta + c * Xi^2

mit geschlossener Loesung

    dXi/dr = 1        dXi/dz  = 0
    dEta/dr = -2 c r  dEta/dz = 1
    alpha = 1         beta = -2 c r      gamma = 1 + 4 c^2 r^2
    J = 1             tau = 0            sigma = -2 c

Sie ist bewusst gewaehlt: beta und sigma sind ungleich null und gamma haengt vom
Ort ab, so dass Vorzeichen- und Skalierungsfehler auffallen. Zugleich ist J = 1
konstant, was Fehler in der Determinante nicht maskiert.
"""

import numpy as np
import pytest

from inverse_design.mesh import build_metric

C_SHEAR = 0.35


def _gitter(n_xi: int, n_eta: int, xi_max: float = 1.0, eta_max: float = 1.0):
    xi = np.linspace(0.4, 0.4 + xi_max, n_xi)
    eta = np.linspace(0.0, eta_max, n_eta)
    XI, ET = np.meshgrid(xi, eta, indexing="ij")
    r = XI
    z = ET + C_SHEAR * XI**2
    return r, z, xi, eta


def _soll(r):
    eins = np.ones_like(r)
    return {
        "dxi_dr": eins,
        "dxi_dz": np.zeros_like(r),
        "deta_dr": -2.0 * C_SHEAR * r,
        "deta_dz": eins,
        "alpha": eins,
        "beta": -2.0 * C_SHEAR * r,
        "gamma": 1.0 + 4.0 * C_SHEAR**2 * r**2,
        "jacobian": eins,
        "tau": np.zeros_like(r),
        "sigma": -2.0 * C_SHEAR * eins,
    }


def test_analytisches_testgitter():
    r, z, xi, eta = _gitter(41, 37)
    m = build_metric(r, z, xi, eta)
    soll = _soll(r)
    for name, erwartet in soll.items():
        ist = getattr(m, name)
        skala = max(1.0, float(np.max(np.abs(erwartet))))
        fehler = np.max(np.abs(ist - erwartet)) / skala
        assert fehler < 1e-10, f"{name}: relativer Fehler {fehler:.2e}"


def test_vorzeichen_von_beta():
    """Eigener Test, weil beta die haeufigste Fehlerquelle ist.

    Zangeneh 1991 fuehrt beta mit umgekehrtem Vorzeichen und zusaetzlich um J^2
    skaliert; ein termweises Mischen der Quellen faellt genau hier auf.
    """
    r, z, xi, eta = _gitter(25, 21)
    m = build_metric(r, z, xi, eta)
    assert np.all(m.beta < 0.0), "beta muss bei positiver Scherung negativ sein"
    np.testing.assert_allclose(m.beta, -2.0 * C_SHEAR * r, rtol=1e-10)


def test_skaleninvarianz():
    """Der Laplace-Operator ist physikalisch, also unabhaengig von (Xi, Eta).

    Dieselben Knoten, zweimal verschieden parametrisiert -- das Ergebnis muss
    identisch sein. Ein billiger, scharfer Test des gesamten Metrikapparats:
    er faellt bei jedem vergessenen J-Faktor und jeder inkonsistenten Skalierung.
    """
    r, z, xi, eta = _gitter(45, 41)
    m1 = build_metric(r, z, xi, eta)

    # Umparametrisierung: Xi auf [0,1], Eta um Faktor 7 gestreckt und verschoben
    xi2 = (xi - xi[0]) / (xi[-1] - xi[0])
    eta2 = 7.0 * eta - 3.0
    m2 = build_metric(r, z, xi2, eta2)

    f = np.exp(0.7 * r) * np.sin(1.3 * z) + r**3 - 2.0 * z**2
    lap1 = m1.laplacian(f, xi, eta)
    lap2 = m2.laplacian(f, xi2, eta2)

    innen = (slice(2, -2), slice(2, -2))
    skala = np.max(np.abs(lap1[innen]))
    fehler = np.max(np.abs(lap1[innen] - lap2[innen])) / skala
    assert fehler < 1e-8, f"Skaleninvarianz verletzt, relativer Fehler {fehler:.2e}"


def test_harmonische_funktion_gibt_null():
    """Laplace einer harmonischen Funktion muss numerisch verschwinden."""
    r, z, xi, eta = _gitter(81, 71)
    m = build_metric(r, z, xi, eta)
    f = np.exp(r) * np.sin(z)  # exakt harmonisch in (r, z)
    lap = m.laplacian(f, xi, eta)
    innen = (slice(2, -2), slice(2, -2))
    skala = np.max(np.abs(f[innen]))
    assert np.max(np.abs(lap[innen])) / skala < 5e-3


@pytest.mark.parametrize("feld", ["polynom", "transzendent"])
def test_laplace_konvergenzordnung(feld):
    """Ordnungsmessung des krummlinigen Operators. Zielordnung 2."""
    sizes, errs = [], []
    for n in (41, 81, 161):
        r, z, xi, eta = _gitter(n, n)
        m = build_metric(r, z, xi, eta)
        if feld == "polynom":
            f = r**3 + z**3
            soll = 6.0 * r + 6.0 * z
        else:
            f = np.exp(0.8 * r) * np.cos(1.1 * z)
            soll = (0.8**2 - 1.1**2) * f
        lap = m.laplacian(f, xi, eta)
        innen = (slice(2, -2), slice(2, -2))
        errs.append(float(np.max(np.abs(lap[innen] - soll[innen]))))
        sizes.append(n)
    p = np.log(errs[-2] / errs[-1]) / np.log(sizes[-1] / sizes[-2])
    assert p > 1.85, f"Ordnung {p:.2f} fuer {feld} -- erwartet 2"


def test_entartetes_gitter_wird_erkannt():
    xi = np.linspace(0.0, 1.0, 9)
    eta = np.linspace(0.0, 1.0, 9)
    XI, ET = np.meshgrid(xi, eta, indexing="ij")
    r = XI
    z = XI  # z haengt nicht von Eta ab -> Determinante null
    with pytest.raises(ValueError, match="entartet"):
        build_metric(r, z, xi, eta)
