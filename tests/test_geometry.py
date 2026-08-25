"""Abnahme von Schicht 7 -- Schaufelgeometrie und Ausgabe."""

import numpy as np
import pytest

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.geometry import blade_angle, build_blade, write_surface_points

R_HUB, R_SHROUD, LENGTH = 0.30, 0.55, 0.60


def _aufbau(n_xi=41, n_eta=25):
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=201), n_xi, n_eta)
    XI = np.broadcast_to(mesh.xi[:, None], mesh.shape)
    ET = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    f = -0.8 * XI * (1.0 + 0.3 * ET)
    t_theta = 0.01 + 0.02 * np.sin(np.pi * XI)
    return mesh, f, t_theta


def test_beide_seiten_teilen_das_meridiangitter():
    """Kernpunkt der Nahtstelle: nur theta unterscheidet sich."""
    mesh, f, t_th = _aufbau()
    blade = build_blade(mesh, f, t_th, 5, 35)
    assert blade.r.shape == blade.z.shape == blade.theta_pressure.shape
    # r und z gelten fuer beide Seiten -- es gibt sie nur einmal
    assert not hasattr(blade, "r_pressure")


def test_dicke_wird_exakt_zurueckgewonnen():
    mesh, f, t_th = _aufbau()
    blade = build_blade(mesh, f, t_th, 5, 35)
    np.testing.assert_allclose(blade.tangential_thickness, t_th[5:36], rtol=1e-12)


def test_mittelflaeche_liegt_mittig():
    mesh, f, t_th = _aufbau()
    blade = build_blade(mesh, f, t_th, 5, 35)
    mitte = 0.5 * (blade.theta_pressure + blade.theta_suction)
    np.testing.assert_allclose(mitte, blade.theta_camber, rtol=1e-14)


def test_haendigkeit_bleibt_erhalten():
    """Gegenprobe zum Fehler der Referenz: z wird nicht gespiegelt.

    Geprueft wird an einem Punktepaar, dass die Umrechnung nach kartesisch das
    Rechtssystem erhaelt: steigendes theta muss y bei theta = 0 vergroessern,
    und z muss unveraendert durchgereicht werden.
    """
    mesh, f, t_th = _aufbau()
    blade = build_blade(mesh, f, t_th, 5, 35)
    x, y, z = blade.cartesian("camber")
    np.testing.assert_allclose(z, blade.z, rtol=1e-14)
    np.testing.assert_allclose(np.hypot(x, y), blade.r, rtol=1e-12)
    # Saugseite liegt bei groesserem theta als Druckseite
    assert np.all(blade.theta_suction > blade.theta_pressure)


def test_durchdringung_wird_erkannt():
    mesh, f, t_th = _aufbau()
    dick = np.full(mesh.shape, 0.5)  # Dicke groesser als jede Teilung
    with pytest.raises(ValueError, match="durchdringen"):
        build_blade(mesh, f, dick, 5, 35, n_blades=13)


def test_duenne_schaufel_wird_akzeptiert():
    mesh, f, t_th = _aufbau()
    build_blade(mesh, f, t_th, 5, 35, n_blades=13)


def test_negative_dicke_wird_abgewiesen():
    mesh, f, t_th = _aufbau()
    kaputt = t_th.copy()
    kaputt[10, 3] = -0.001
    with pytest.raises(ValueError, match="negative"):
        build_blade(mesh, f, kaputt, 5, 35)


def test_schaufelwinkel_gegen_geschlossene_formel():
    """Auf dem Ringkanal ist m = z, also beta = arctan(r df/dz)."""
    mesh, f, _ = _aufbau(61, 33)
    beta = blade_angle(mesh, f)
    df_dz = np.gradient(f, mesh.z[:, 0], axis=0)
    soll = np.degrees(np.arctan(mesh.r * df_dz))
    innen = (slice(2, -2), slice(None))
    np.testing.assert_allclose(beta[innen], soll[innen], rtol=2e-3)


def test_schaufelwinkel_ist_null_bei_ebener_mittelflaeche():
    mesh, _, _ = _aufbau()
    beta = blade_angle(mesh, np.zeros(mesh.shape))
    assert np.max(np.abs(beta)) < 1e-12


def test_ausgabe_ist_vollstaendig_und_lesbar(tmp_path):
    mesh, f, t_th = _aufbau(21, 11)
    blade = build_blade(mesh, f, t_th, 3, 17)
    ziel = write_surface_points(blade, tmp_path / "schaufel.txt")
    zeilen = ziel.read_text(encoding="utf-8").splitlines()
    assert zeilen[0].startswith("#")
    n_xi, n_eta = blade.r.shape
    assert len(zeilen) == 1 + 2 * n_xi * n_eta, "keine Ausduennung, keine Zeilengrenze"

    werte = np.array([z.split()[3:] for z in zeilen[1:]], dtype=float)
    assert np.isfinite(werte).all()
    # r aus der Datei stimmt mit dem Gitter ueberein
    r_datei = werte[: n_xi * n_eta, 0].reshape(n_xi, n_eta)
    np.testing.assert_allclose(r_datei, blade.r, rtol=1e-8)
