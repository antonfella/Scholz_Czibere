"""Abnahme von Schicht 4c -- Mittelflaeche.

Der analytische Pruefstein ist der gerade Ringkanal ohne periodischen Anteil:
dort ist C_eta = 0, die Charakteristiken laufen exakt entlang Xi, und mit
konstantem Drall und omega = 0 ist f linear in Xi mit geschlossen bekannter
Steigung.
"""

import numpy as np
import pytest

from inverse_design.camber import BackflowError, camber_residual, solve_camber
from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.meanflow import solve_mean_flow

R_HUB, R_SHROUD, LENGTH, Q = 0.30, 0.55, 0.60, 4.0


def _aufbau(n_xi=41, n_eta=33, drall=6.0):
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=201), n_xi, n_eta)
    eins = np.ones_like(mesh.r)
    swirl = np.full(mesh.shape, drall)
    stroemung = solve_mean_flow(mesh, swirl, np.zeros(mesh.shape), eins, Q)
    return mesh, swirl, stroemung


def test_stapelbedingung_bleibt_erhalten():
    mesh, swirl, mf = _aufbau()
    f_le = 0.3 * np.sin(np.pi * mesh.eta)
    f = solve_camber(
        mesh, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0, f_le
    )
    np.testing.assert_allclose(f[0], f_le, rtol=1e-14)


def test_analytischer_fall_f_linear_in_xi():
    """C_eta = 0, konstanter Drall, omega = 0 -> f linear in Xi.

    Aus (35) folgt df/dXi = (rCtheta / r^2) / C_xi, und da beide Groessen von Xi
    unabhaengig sind, ist die Steigung konstant.
    """
    mesh, swirl, mf = _aufbau(41, 33, drall=6.0)
    assert np.max(np.abs(mf.c_eta)) < 1e-8, "Testaufbau: C_eta muss verschwinden"

    f_le = np.zeros(mesh.shape[1])
    f = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0, f_le)

    steigung_soll = (swirl / mesh.r**2) / mf.c_xi
    for j in (0, mesh.shape[1] // 2, -1):
        soll = steigung_soll[0, j] * (mesh.xi - mesh.xi[0])
        fehler = np.max(np.abs(f[:, j] - soll)) / max(1e-30, np.max(np.abs(soll)))
        assert fehler < 1e-10, f"Spannweitenstation {j}: relativer Fehler {fehler:.2e}"


def test_residuum_verschwindet():
    """Gegenprobe ueber finite Differenzen statt Charakteristiken."""
    mesh, swirl, mf = _aufbau(61, 41, drall=6.0)
    f_le = 0.2 * mesh.eta**2
    f = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0, f_le)
    res = camber_residual(mesh, f, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0)
    skala = np.max(np.abs(swirl / mesh.r**2))
    assert np.max(np.abs(res[1:-1, 1:-1])) / skala < 1e-8


def test_drehzahl_verschiebt_die_woelbung():
    """omega geht linear in die rechte Seite ein und dreht sie ins Negative.

    Der Umschlagpunkt liegt dort, wo rCtheta / r^2 = omega ist -- bei kleinem
    Radius also spaeter als bei grossem. Geprueft wird deshalb die
    **Verschiebung**, nicht das Vorzeichen an einer einzelnen Station.
    """
    mesh, swirl, mf = _aufbau()
    f_le = np.zeros(mesh.shape[1])
    null = np.zeros(mesh.shape)
    ruhend = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, null, 0.0, f_le)
    drehend = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, null, 25.0, f_le)
    assert np.all(np.diff(ruhend[:, 5]) > 0), "ohne Drehung muss f steigen"
    assert np.all(drehend[1:] < ruhend[1:]), "Drehung muss f durchgehend absenken"

    # bei hinreichend grossem omega faellt f an jeder Station
    schnell = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, null, 200.0, f_le)
    assert np.all(np.diff(schnell, axis=0) < 0)


def test_rueckstroemung_wird_gemeldet():
    """Kein stiller Begrenzer: C_xi <= 0 ist ein Fehler, keine Randnotiz."""
    mesh, swirl, mf = _aufbau(21, 17)
    f_le = np.zeros(mesh.shape[1])
    kaputt = mf.c_xi.copy()
    kaputt[10, 5] = -0.5
    with pytest.raises(BackflowError, match="stromauf"):
        solve_camber(mesh, swirl, kaputt, mf.c_eta, np.zeros(mesh.shape), 0.0, f_le)


def test_schaufelgebiet_wird_beachtet():
    mesh, swirl, mf = _aufbau(41, 33)
    f_le = np.full(mesh.shape[1], 0.1)
    le, te = 8, 30
    f = solve_camber(
        mesh, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0, f_le,
        le_index=le, te_index=te,
    )
    # vor der Vorderkante und hinter der Hinterkante konstant fortgesetzt
    assert np.max(np.abs(f[:le] - f[le][None, :])) < 1e-14
    assert np.max(np.abs(f[te + 1 :] - f[te][None, :])) < 1e-14
    assert np.max(np.abs(f[te] - f[le])) > 1e-3, "im Schaufelgebiet muss f sich aendern"


def test_periodischer_anteil_wirkt_auf_die_mittelflaeche():
    mesh, swirl, mf = _aufbau()
    f_le = np.zeros(mesh.shape[1])
    ohne = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0, f_le)
    c_th = np.full(mesh.shape, 0.8)
    mit = solve_camber(mesh, swirl, mf.c_xi, mf.c_eta, c_th, 0.0, f_le)
    assert np.max(np.abs(mit - ohne)) > 1e-3


def test_ungueltige_stapelbedingung():
    mesh, swirl, mf = _aufbau(21, 17)
    with pytest.raises(ValueError, match="Stapelbedingung"):
        solve_camber(
            mesh, swirl, mf.c_xi, mf.c_eta, np.zeros(mesh.shape), 0.0, np.zeros(5)
        )
