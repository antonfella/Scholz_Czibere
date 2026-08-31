"""Dauertest des K2-Referenzloesers (Referenz/_wirbel/bragg_hawthorne.py).

Der Loeser ist das Abnahmeinstrument K2 der Modellerweiterung freie
Wirbelstaerke (Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md, Abschn. 9/10.6).
Er teilt keine Zwischengroesse mit `src/`; getestet wird gegen die beiden
geschlossenen Loesungen und die Konvergenzordnung des nichtlinearen Falls.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "Referenz", "_wirbel"))

from bragg_hawthorne import (  # noqa: E402
    bessel_referenz,
    glatte_stufe,
    loese_ringkanal,
    scher_referenz,
)

A, B, PSI_B = 0.5, 1.0, 1.0


def test_besselfall_trifft_die_geschlossene_loesung():
    k = 3.0
    r = np.linspace(A, B, 201)
    psi = loese_ringkanal(r, lambda rr, p: -k**2 * p, PSI_B)
    exakt = bessel_referenz(r, A, B, k, PSI_B)
    assert float(np.max(np.abs(psi - exakt))) < 5e-6


def test_scherfall_trifft_die_geschlossene_loesung():
    c = -4.0
    r = np.linspace(A, B, 201)
    psi = loese_ringkanal(r, lambda rr, p: c * rr**2, PSI_B)
    exakt = scher_referenz(r, A, B, c, PSI_B)
    assert float(np.max(np.abs(psi - exakt))) < 1e-6


def test_nichtlinearer_fall_konvergiert_zweiter_ordnung():
    def rhs(rr, p):
        return -8.0 * p**3 / PSI_B**2

    loesungen = {n: loese_ringkanal(np.linspace(A, B, n), rhs, PSI_B)
                 for n in (101, 201, 401)}
    d1 = float(np.max(np.abs(loesungen[201][::2] - loesungen[101])))
    d2 = float(np.max(np.abs(loesungen[401][::2] - loesungen[201])))
    assert np.log2(d1 / d2) > 1.9


def test_glatte_stufe_hat_randabflachung():
    """d s/d n = 0 an beiden Enden -- die Formvorgabe der Wandbedingung."""
    x = np.array([0.0, 1e-6, 0.5, 1.0 - 1e-6, 1.0])
    g = glatte_stufe(x)
    assert g[0] == 0.0 and g[-1] == 1.0
    assert abs(g[1] - g[0]) < 1e-11 and abs(g[-1] - g[-2]) < 1e-11
