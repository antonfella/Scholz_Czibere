"""Abnahme von Schicht 4a -- umfangsgemittelte Stroemung.

Abnahmekriterien nach `Referenz/ARCHITEKTUR.md`: Massenbilanz geschlossen,
schaufelloser Grenzfall reproduziert, und der offene Pruefpunkt zum
Blockagefaktor auf der rechten Seite.

Der analytische Pruefstein ist der gerade Ringkanal: bei gleichfoermiger
Axialgeschwindigkeit ist die Stromfunktion geschlossen bekannt,

    Psi(r) = C_z (r^2 - r_nabe^2) / 2 ,

denn C_z = (1 / (r Bf)) dPsi/dr mit Bf = 1.
"""

import numpy as np

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.meanflow import solve_mean_flow

R_HUB, R_SHROUD, LENGTH = 0.30, 0.55, 0.60
Q = 4.0


def _ringkanal(n_xi=41, n_eta=33):
    kanal = annular_duct(R_HUB, R_SHROUD, LENGTH, n=201)
    return build_channel_mesh(kanal, n_xi, n_eta)


def test_schaufelloser_grenzfall_gegen_geschlossene_loesung():
    """rCtheta = const und f = const -> rechte Seite null -> Potentialloesung."""
    mesh = _ringkanal(41, 33)
    eins = np.ones_like(mesh.r)
    loesung = solve_mean_flow(
        mesh,
        swirl=np.full_like(mesh.r, 7.0),
        wrap_angle=np.zeros_like(mesh.r),
        blockage=eins,
        discharge=Q,
    )
    c_z_soll = Q / (np.pi * (R_SHROUD**2 - R_HUB**2))
    psi_soll = c_z_soll * (mesh.r**2 - R_HUB**2) / 2.0

    fehler = np.max(np.abs(loesung.psi - psi_soll)) / np.max(np.abs(psi_soll))
    assert fehler < 1e-10, f"Psi-Fehler {fehler:.2e}"

    np.testing.assert_allclose(loesung.c_z, c_z_soll, rtol=1e-8)
    assert np.max(np.abs(loesung.c_r)) < 1e-8 * c_z_soll


def test_massenbilanz_ist_ueber_alle_stationen_geschlossen():
    mesh = _ringkanal(41, 33)
    eins = np.ones_like(mesh.r)
    loesung = solve_mean_flow(
        mesh,
        swirl=np.full_like(mesh.r, 3.0),
        wrap_angle=np.zeros_like(mesh.r),
        blockage=eins,
        discharge=Q,
    )
    fluesse = [loesung.meridional_flux(mesh, eins, i) for i in range(2, mesh.shape[0] - 2)]
    spanne = (max(fluesse) - min(fluesse)) / Q
    assert spanne < 1e-6, f"Massenbilanz schwankt um {spanne:.2e} relativ"
    assert abs(np.mean(fluesse) - Q) / Q < 1e-6


def test_blockage_beschleunigt_die_mittlere_stroemung():
    """Bf < 1 verengt den Querschnitt -- C_z muss steigen."""
    mesh = _ringkanal(41, 33)
    eins = np.ones_like(mesh.r)
    frei = solve_mean_flow(
        mesh, np.full_like(mesh.r, 2.0), np.zeros_like(mesh.r), eins, Q
    )
    verengt = solve_mean_flow(
        mesh, np.full_like(mesh.r, 2.0), np.zeros_like(mesh.r), np.full_like(mesh.r, 0.8), Q
    )
    assert np.mean(verengt.c_z) > np.mean(frei.c_z)
    np.testing.assert_allclose(np.mean(verengt.c_z), np.mean(frei.c_z) / 0.8, rtol=2e-3)


def test_schaufelkraft_erzeugt_meridiane_umverteilung():
    """Mit rCtheta-Gradient und gewoelbter Mittelflaeche wird die RHS aktiv."""
    mesh = _ringkanal(51, 41)
    eins = np.ones_like(mesh.r)
    XI = np.broadcast_to(mesh.xi[:, None], mesh.r.shape)
    ET = np.broadcast_to(mesh.eta[None, :], mesh.r.shape)

    swirl = 20.0 * (1.0 - XI)
    f = -1.5 * XI * (1.0 + 0.4 * ET)

    ohne = solve_mean_flow(mesh, np.full_like(mesh.r, 20.0), np.zeros_like(mesh.r), eins, Q)
    mit = solve_mean_flow(mesh, swirl, f, eins, Q)

    aenderung = np.max(np.abs(mit.psi - ohne.psi)) / np.max(np.abs(ohne.psi))
    assert aenderung > 1e-3, "Schaufelkraft zeigt keine Wirkung"
    # Rand bleibt fest: Nabe 0, Kranz Q/2pi
    np.testing.assert_allclose(mit.psi[:, 0], 0.0, atol=1e-9)
    np.testing.assert_allclose(mit.psi[:, -1], Q / (2 * np.pi), rtol=1e-9)


def test_pruefpunkt_blockage_auf_der_rechten_seite():
    """Die offene Sachdifferenz Z91 gegen LA20 ist umschaltbar und wirkt.

    Der Test entscheidet die Frage **nicht** -- das geschieht am Orakel. Er
    stellt nur sicher, dass der Schalter wirklich etwas aendert und die
    Groessenordnung der Differenz sichtbar bleibt.
    """
    mesh = _ringkanal(51, 41)
    XI = np.broadcast_to(mesh.xi[:, None], mesh.r.shape)
    ET = np.broadcast_to(mesh.eta[None, :], mesh.r.shape)
    swirl = 20.0 * (1.0 - XI)
    f = -1.5 * XI * (1.0 + 0.4 * ET)
    bf = np.full_like(mesh.r, 0.85)

    mit = solve_mean_flow(mesh, swirl, f, bf, Q, blockage_on_rhs=True)
    ohne = solve_mean_flow(mesh, swirl, f, bf, Q, blockage_on_rhs=False)

    unterschied = np.max(np.abs(mit.psi - ohne.psi)) / np.max(np.abs(mit.psi))
    assert unterschied > 1e-4, "Schalter ohne Wirkung -- Verdrahtung pruefen"
    assert unterschied < 0.5, "unplausibel grosser Unterschied"


def test_gitterkonvergenz_der_stromfunktion():
    errs, sizes = [], []
    c_z_soll = Q / (np.pi * (R_SHROUD**2 - R_HUB**2))
    for n in (21, 41, 81):
        mesh = _ringkanal(n, n)
        eins = np.ones_like(mesh.r)
        loesung = solve_mean_flow(
            mesh, np.full_like(mesh.r, 5.0), np.zeros_like(mesh.r), eins, Q
        )
        psi_soll = c_z_soll * (mesh.r**2 - R_HUB**2) / 2.0
        errs.append(float(np.max(np.abs(loesung.psi - psi_soll))) / (Q / (2 * np.pi)))
        sizes.append(n)
    # Psi ist hier quadratisch in Eta und damit von den Stencils **exakt**
    # darstellbar; es gibt keinen Diskretisierungsfehler. Was bleibt, ist
    # Rundung, die mit der Kondition des Systems langsam waechst -- kein
    # Konvergenzverhalten, sondern dessen Abwesenheit.
    assert max(errs) < 1e-8, f"relative Fehler {errs}"
    assert errs[-1] / errs[0] < 1e3, "Fehler waechst zu stark -- Konditionierung pruefen"
