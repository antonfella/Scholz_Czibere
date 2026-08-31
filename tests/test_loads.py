"""Abnahme von Schicht 6 -- Belastung und Drehmoment.

Der zentrale Test ist der Drehmomentvergleich: einmal aus der Drallbilanz, einmal
durch Integration der Druckdifferenz ueber die Schaufel. Beide Wege teilen keine
Zwischengroesse -- der eine kennt nur Ein- und Austrittsdrall, der andere das
gesamte Stroemungsfeld. Stimmen sie ueberein, ist die ganze Kette in Ordnung.
Die Referenzimplementierung fuehrt denselben Vergleich als Konsistenzpruefung.
"""

import numpy as np
import pytest

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.fields import swirl_from_extraction, thickness_profile
from inverse_design.iterate import run_design
from inverse_design.loading import LoadingParameters, SpanwiseLoading
from inverse_design.loads import (
    physical_periodic_velocity,
    pressure_difference,
    torque_from_euler,
    torque_from_pressure,
)

R_HUB, R_SHROUD, LENGTH = 0.30, 0.55, 0.60
Q, OMEGA, B, RHO = 4.0, 15.0, 13, 998.0
DRALL = 3.0


def _entwurf(n_xi=61, n_eta=33):
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=401), n_xi, n_eta)
    le, te = int(0.15 * n_xi), int(0.85 * n_xi)
    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(frac[:, None], mesh.shape)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)

    load = SpanwiseLoading(
        hub=LoadingParameters(0.25, 0.75, 0.1),
        shroud=LoadingParameters(0.22, 0.78, 0.4),
    )
    swirl = swirl_from_extraction(load.normalized(M, S, DRALL, axis=0), M, DRALL, axis=0)
    t_n = thickness_profile(
        np.array([0.0, 0.02, 0.30, 0.75, 1.0]),
        np.array([0.0, 0.03, 0.07, 0.04, 0.006]),
        M,
        reference_length=0.25,
    )
    t_n[:le] = 0.0
    t_n[te + 1 :] = 0.0

    erg = run_design(
        mesh, swirl, t_n, np.zeros(n_eta), B, OMEGA, Q, le_index=le, te_index=te
    )
    assert erg.converged
    return mesh, swirl, erg, le, te


def _druckdifferenz(mesh, swirl, erg, le, te):
    c_r_bl, c_z_bl = physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl
    )
    bereich = np.zeros(mesh.shape, dtype=bool)
    bereich[le : te + 1] = True
    return pressure_difference(
        mesh, swirl, erg.mean.c_r, erg.mean.c_z, c_r_bl, c_z_bl,
        erg.blockage, B, RHO, blade_region=bereich,
    )


def test_drehmoment_stimmt_auf_beiden_wegen():
    """Der schaerfste Selbsttest des Verfahrens."""
    mesh, swirl, erg, le, te = _entwurf()
    dp = _druckdifferenz(mesh, swirl, erg, le, te)

    t_druck = torque_from_pressure(mesh, dp, B, le, te)
    t_euler = torque_from_euler(
        RHO, Q, float(np.mean(swirl[le])), float(np.mean(swirl[te]))
    )
    abweichung = abs(t_druck - t_euler) / abs(t_euler)
    assert abweichung < 0.05, (
        f"Drehmoment aus Druck {t_druck:.1f} Nm, aus Drallbilanz {t_euler:.1f} Nm, "
        f"Abweichung {abweichung:.1%}"
    )


def test_blockage_darf_die_druckdifferenz_nicht_verfaelschen():
    """Ohne die Multiplikation mit Bf laufen die beiden Drehmomente auseinander.

    Gegenprobe zum Kommentar der Referenz: 'without disregarding the blockage
    effect on the dp equation above, the pressure difference and torque are
    considerably overpredicted'.
    """
    mesh, swirl, erg, le, te = _entwurf()
    c_r_bl, c_z_bl = physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl
    )
    bereich = np.zeros(mesh.shape, dtype=bool)
    bereich[le : te + 1] = True
    eins = np.ones_like(mesh.r)

    richtig = pressure_difference(
        mesh, swirl, erg.mean.c_r, erg.mean.c_z, c_r_bl, c_z_bl,
        erg.blockage, B, RHO, blade_region=bereich,
    )
    falsch = pressure_difference(
        mesh, swirl, erg.mean.c_r, erg.mean.c_z, c_r_bl, c_z_bl,
        eins, B, RHO, blade_region=bereich,
    )
    t_euler = torque_from_euler(
        RHO, Q, float(np.mean(swirl[le])), float(np.mean(swirl[te]))
    )
    f_richtig = abs(torque_from_pressure(mesh, richtig, B, le, te) - t_euler) / abs(t_euler)
    f_falsch = abs(torque_from_pressure(mesh, falsch, B, le, te) - t_euler) / abs(t_euler)
    assert f_richtig < f_falsch, (f_richtig, f_falsch)
    assert f_falsch > 0.05, "ohne Bf muesste der Fehler deutlich groesser sein"


def test_druckdifferenz_verschwindet_ausserhalb_der_schaufel():
    mesh, swirl, erg, le, te = _entwurf()
    dp = _druckdifferenz(mesh, swirl, erg, le, te)
    assert np.all(dp[:le] == 0.0)
    assert np.all(dp[te + 1 :] == 0.0)


def test_druckdifferenz_verschwindet_an_der_hinterkante():
    """Kutta-Bedingung: die Belastung laeuft an der Hinterkante auf null."""
    mesh, swirl, erg, le, te = _entwurf()
    dp = _druckdifferenz(mesh, swirl, erg, le, te)
    skala = np.max(np.abs(dp))
    assert np.max(np.abs(dp[te])) / skala < 0.05


def test_mittlerer_anteil_trifft_die_drallbilanz():
    """Zerlegung des Druckintegrals (Befund 4, aufgeloest 29.08.2026).

    dp ist linear in den Geschwindigkeiten; der Anteil der mittleren
    Stroemung ist ueber die Stromfunktion exakt an die Drallbilanz gekoppelt
    (Bf*r*c_mittel . grad(s) = J(Psi, s), Gebietsintegral = Randintegral =
    rho*Q*ds mit dPsi-gewichteten Mittelwerten). Er muss die Bilanz treffen,
    unabhaengig von der Belastungshoehe -- das ist der scharfe Waechter.
    Der periodische Anteil ist der Rest zweiter Ordnung der Linearisierung
    und darf bei starker Belastung mehrere Prozent tragen; er wird deshalb
    nicht gegen null geprueft, nur die Zerlegung selbst.
    """
    mesh, swirl, erg, le, te = _entwurf()
    bereich = np.zeros(mesh.shape, dtype=bool)
    bereich[le : te + 1] = True
    null = np.zeros(mesh.shape)

    dp_gesamt = _druckdifferenz(mesh, swirl, erg, le, te)
    dp_mittel = pressure_difference(
        mesh, swirl, erg.mean.c_r, erg.mean.c_z, null, null,
        erg.blockage, B, RHO, blade_region=bereich,
    )
    t_gesamt = torque_from_pressure(mesh, dp_gesamt, B, le, te)
    t_mittel = torque_from_pressure(mesh, dp_mittel, B, le, te)

    # Drallbilanz mit dPsi-Gewichtung (exakte Gewichtung des Randintegrals)
    def dpsi_mittel(i):
        dpsi = np.diff(erg.mean.psi[i])
        return float(np.sum(0.5 * (swirl[i, 1:] + swirl[i, :-1]) * dpsi)
                     / np.sum(dpsi))

    t_euler = torque_from_euler(RHO, Q, dpsi_mittel(0), dpsi_mittel(-1))

    assert abs(t_mittel - t_euler) / abs(t_euler) < 0.005, (
        f"mittlerer Anteil {t_mittel:.1f} Nm gegen Drallbilanz "
        f"{t_euler:.1f} Nm: {abs(t_mittel - t_euler) / abs(t_euler):.2%}"
    )
    # Linearitaet der Zerlegung: mittel + periodisch = gesamt
    t_per = torque_from_pressure(
        mesh,
        pressure_difference(mesh, swirl, null, null,
                            *physical_periodic_velocity(
                                mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl),
                            erg.blockage, B, RHO, blade_region=bereich),
        B, le, te,
    )
    np.testing.assert_allclose(t_mittel + t_per, t_gesamt, rtol=1e-9)


def test_drehmoment_ist_proportional_zum_drall():
    t1 = torque_from_euler(RHO, Q, 3.0, 0.0)
    t2 = torque_from_euler(RHO, Q, 6.0, 0.0)
    assert abs(t2 / t1 - 2.0) < 1e-12


def test_umrechnung_kontravariant_physikalisch():
    """Auf dem Ringkanal ist die Umrechnung geschlossen bekannt."""
    mesh = build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=201), 21, 17)
    c_xi = np.full(mesh.shape, 2.0)
    c_eta = np.full(mesh.shape, 3.0)
    c_r, c_z = physical_periodic_velocity(mesh, c_xi, c_eta)
    # r haengt nur von Eta ab, z nur von Xi
    np.testing.assert_allclose(c_r, 3.0 * (R_SHROUD - R_HUB), rtol=1e-10)
    np.testing.assert_allclose(c_z, 2.0 * LENGTH, rtol=1e-10)
