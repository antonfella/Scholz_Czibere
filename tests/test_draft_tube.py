"""Geometrische Tests fuer Nabenkonus und konisches Saugrohr."""

import numpy as np
import pytest

from inverse_design.draft_tube import ConicalDraftTube


@pytest.fixture
def rohr():
    return ConicalDraftTube(3.31, 4.4639, 0.378, 0.840, 4.0, 4.65)


def test_radien_sind_vor_dem_start_unveraendert(rohr):
    assert rohr.hub_radius_at(3.0) == pytest.approx(0.378)
    assert rohr.shroud_radius_at(3.0) == pytest.approx(0.840)


def test_nabenkonus_trifft_die_achse(rohr):
    assert rohr.hub_radius_at(rohr.hub_apex_z) == pytest.approx(0.0)
    assert rohr.hub_radius_at(rohr.hub_apex_z + 0.1) == pytest.approx(0.0)
    assert rohr.hub_radius_at(rohr.z_outlet) > 0.0


def test_aussenradius_folgt_dem_halbwinkel(rohr):
    soll = 0.840 + np.tan(np.radians(4.0)) * (rohr.z_outlet - rohr.z_start)
    assert rohr.outlet_radius == pytest.approx(soll)


def test_querschnitt_waechst_monoton(rohr):
    z = np.linspace(rohr.z_start, rohr.z_outlet, 101)
    assert np.all(np.diff(rohr.flow_area(z)) > 0.0)
    assert rohr.area_ratio > 1.0
    assert rohr.ideal_recovery_head(12.0) > 0.0


@pytest.mark.parametrize("kwargs", [
    {"hub_apex_z": 3.2},
    {"shroud_half_angle_deg": 0.0},
    {"shroud_half_angle_deg": 12.0},
    {"hub_radius": 0.9},
])
def test_unzulaessige_geometrie_wird_abgewiesen(kwargs):
    basis = dict(z_start=3.31, z_outlet=4.4639, hub_radius=0.378,
                 shroud_radius=0.840, shroud_half_angle_deg=4.0,
                 hub_apex_z=4.65)
    basis.update(kwargs)
    with pytest.raises(ValueError):
        ConicalDraftTube(**basis)


def test_geometrie_aus_austrittsgeschwindigkeit_trifft_vorgabe():
    rohr = ConicalDraftTube.from_outlet_velocity(
        z_start=3.4059,
        hub_radius=0.378,
        shroud_radius=0.840,
        discharge=12.0,
        outlet_velocity=4.60,
        shroud_half_angle_deg=4.0,
        hub_apex_z=4.65,
    )
    assert rohr.mean_velocity(rohr.z_outlet, 12.0) == pytest.approx(4.60)
    assert rohr.z_outlet == pytest.approx(4.45291, abs=1e-5)


def test_geometrie_aus_austrittsgeschwindigkeit_verlangt_diffusor():
    with pytest.raises(ValueError, match="kleiner als"):
        ConicalDraftTube.from_outlet_velocity(
            z_start=3.4059,
            hub_radius=0.378,
            shroud_radius=0.840,
            discharge=12.0,
            outlet_velocity=7.0,
            shroud_half_angle_deg=4.0,
            hub_apex_z=4.65,
        )
