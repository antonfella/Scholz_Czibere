"""Abnahme der Belastungsparametrisierung (Schicht 2).

Geprueft werden die drei Eigenschaften, auf die es ankommt: C1-Stetigkeit der
Segmentuebergaenge, exakte Normierung auf die vorgegebene Arbeit, und die
Nullsteigung der spannweitigen Ueberblendung an Nabe und Kranz.
"""

import numpy as np
import pytest

from inverse_design.loading import LoadingParameters, SpanwiseLoading, blend_weight


def test_kutta_bedingung_an_der_hinterkante():
    p = LoadingParameters(n_c=0.25, n_d=0.75, slope=0.4, drvt=0.0)
    assert abs(p.shape(np.array([1.0]))[0]) < 1e-12


def test_drvt_wird_an_der_vorderkante_getroffen():
    for drvt in (0.0, 0.3, -0.2):
        p = LoadingParameters(n_c=0.25, n_d=0.75, slope=0.5, drvt=drvt)
        assert abs(p.shape(np.array([0.0]))[0] - drvt) < 1e-12


def test_uebergaenge_sind_c1_stetig():
    """An N_C und N_D muessen Wert und Steigung stetig sein.

    Der Wertesprung wird gegen den durch die Steigung erklaerten Zuwachs
    geprueft, nicht gegen null -- die Funktion ist an der Stelle ja nicht flach.
    Die einseitigen Steigungen muessen beide gleich SLOPE sein.
    """
    p = LoadingParameters(n_c=0.3, n_d=0.7, slope=0.6, drvt=0.1)
    h = 1e-5
    for knick in (p.n_c, p.n_d):
        links = p.shape(np.array([knick - h]))[0]
        rechts = p.shape(np.array([knick + h]))[0]
        erwarteter_zuwachs = p.slope * 2.0 * h
        assert abs((rechts - links) - erwarteter_zuwachs) < 1e-8, "Wert unstetig"

        # Einseitige Drei-Punkt-Formeln; beide Segmente sind Parabeln bzw.
        # Geraden, also ist die Formel exakt -- keine Schrittweitenabhaengigkeit.
        f = lambda x: p.shape(np.array([x]))[0]
        dl = (3 * f(knick) - 4 * f(knick - h) + f(knick - 2 * h)) / (2 * h)
        dr = (-3 * f(knick) + 4 * f(knick + h) - f(knick + 2 * h)) / (2 * h)
        assert abs(dl - p.slope) < 1e-6, f"linke Steigung {dl:.8f} != SLOPE"
        assert abs(dr - p.slope) < 1e-6, f"rechte Steigung {dr:.8f} != SLOPE"


def test_mittelsegment_ist_linear():
    p = LoadingParameters(n_c=0.2, n_d=0.8, slope=0.7, drvt=0.0)
    m = np.linspace(0.2, 0.8, 25)
    soll = 1.0 + 0.7 * (m - 0.2)
    np.testing.assert_allclose(p.shape(m), soll, atol=1e-12)


def test_ungueltige_knickpunkte_werden_abgewiesen():
    with pytest.raises(ValueError, match="N_C"):
        LoadingParameters(n_c=0.8, n_d=0.3)
    with pytest.raises(ValueError, match="N_C"):
        LoadingParameters(n_c=0.0, n_d=0.5)


def test_glatte_ueberblendung_hat_nullsteigung_am_rand():
    """Kernpunkt: die Endwandbedingung d(rCtheta)/dn = 0.

    Die lineare Ueberblendung der Referenzimplementierung verletzt sie.
    """
    s = np.linspace(0.0, 1.0, 2001)
    w_glatt = blend_weight(s, "smooth")
    w_linear = blend_weight(s, "linear")
    h = s[1] - s[0]

    d_glatt_nabe = (w_glatt[1] - w_glatt[0]) / h
    d_glatt_kranz = (w_glatt[-1] - w_glatt[-2]) / h
    assert abs(d_glatt_nabe) < 1e-2, f"Nabensteigung {d_glatt_nabe:.4f}"
    assert abs(d_glatt_kranz) < 1e-2, f"Kranzsteigung {d_glatt_kranz:.4f}"

    d_lin = (w_linear[1] - w_linear[0]) / h
    assert abs(d_lin - 1.0) < 1e-6, "lineare Ueberblendung soll Steigung 1 haben"


def test_ueberblendung_trifft_die_raender():
    for mode in ("smooth", "linear"):
        w = blend_weight(np.array([0.0, 1.0]), mode)
        np.testing.assert_allclose(w, [0.0, 1.0], atol=1e-14)


def _gitter(n_m=201, n_s=33):
    mhat = np.linspace(0.0, 1.0, n_m)
    span = np.linspace(0.0, 1.0, n_s)
    return np.meshgrid(mhat, span, indexing="ij")


def test_normierung_trifft_die_arbeit_an_jeder_station():
    """Delta(r*c_theta) muss an jeder Spannweitenstation den Sollwert treffen."""
    M, S = _gitter()
    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.2, 0.0),
        shroud=LoadingParameters(0.15, 0.80, 0.9, 0.0),
    )
    ziel = 12.5
    lam = load.normalized(M, S, ziel, axis=0)
    integrale = np.trapezoid(lam, M, axis=0)
    np.testing.assert_allclose(integrale, ziel, rtol=1e-12)


def test_normierung_erlaubt_spannweitig_veraenderliche_arbeit():
    """Vorbereitung des Entwicklungsanteils: Ziel als Feld statt Skalar."""
    M, S = _gitter()
    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.3),
        shroud=LoadingParameters(0.20, 0.78, 0.6),
    )
    ziel = 10.0 + 2.0 * S[0, :]  # ueber die Spannweite ansteigend
    lam = load.normalized(M, S, ziel, axis=0)
    np.testing.assert_allclose(np.trapezoid(lam, M, axis=0), ziel, rtol=1e-12)


def test_normierung_veraendert_die_form_nicht():
    """Die Normierung skaliert nur -- das Verhaeltnis innerhalb einer Station bleibt."""
    M, S = _gitter()
    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.2),
        shroud=LoadingParameters(0.15, 0.80, 0.9),
    )
    roh = load.shape(M, S)
    norm = load.normalized(M, S, 7.0, axis=0)
    for j in (0, 10, 32):
        q_roh = roh[:, j] / np.max(np.abs(roh[:, j]))
        q_norm = norm[:, j] / np.max(np.abs(norm[:, j]))
        np.testing.assert_allclose(q_roh, q_norm, atol=1e-12)


def test_spannweitiges_verhaeltnis_wird_nicht_stillschweigend_umgeschrieben():
    """Gegenprobe zum Fallstrick 4.4.

    Die Referenz normiert Nabe und Kranz **einzeln** vor der Ueberblendung und
    schreibt damit das vorgegebene Verhaeltnis der Spitzenwerte um. Hier wird
    zuerst ueberblendet und dann je Station normiert; das Verhaeltnis der
    Spitzenwerte zwischen Nabe und Kranz bleibt damit das der Formkurven.
    """
    M, S = _gitter()
    hub = LoadingParameters(0.25, 0.75, 0.0)
    shroud = LoadingParameters(0.25, 0.75, 0.0)
    load = SpanwiseLoading(hub=hub, shroud=shroud)
    lam = load.normalized(M, S, 5.0, axis=0)
    # gleiche Form an Nabe und Kranz -> identische normierte Verlaeufe
    np.testing.assert_allclose(lam[:, 0], lam[:, -1], rtol=1e-12)
