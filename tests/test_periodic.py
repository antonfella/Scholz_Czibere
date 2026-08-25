"""Abnahme von Schicht 4b -- periodischer Anteil.

Die volle Abnahme ist der 2D-Grenzfall gegen das durchgerechnete Beispiel in
AGARD-AG-220 Abschnitt 4.1.6.2; der braucht die Mittelflaeche und steht noch
aus. Hier werden die Eigenschaften geprueft, die ohne sie zugaenglich sind:
Grenzfaelle, die Vorzeichenkonvention, und das Verhalten ueber der Schaufelzahl.
"""

import numpy as np
import pytest

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.periodic import (
    PhaseResolutionError,
    max_harmonics,
    phase_step,
    solve_periodic,
)

R_HUB, R_SHROUD, LENGTH = 0.30, 0.55, 0.60


def _mesh(n_xi=41, n_eta=33):
    return build_channel_mesh(annular_duct(R_HUB, R_SHROUD, LENGTH, n=201), n_xi, n_eta)


def _felder(mesh, drall=20.0, woelbung=-1.5):
    XI = np.broadcast_to(mesh.xi[:, None], mesh.shape)
    ET = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    swirl = drall * (1.0 - XI) * (1.0 + 0.15 * ET)
    f = woelbung * XI * (1.0 + 0.3 * ET)
    return swirl, f


def test_konstanter_drall_erzeugt_keinen_periodischen_anteil():
    """rCtheta = const -> Laplace und zeta null -> Phi = 0.

    Physikalisch: ohne Drallgradient gibt es keine gebundene Wirbelstaerke,
    also auch keine periodische Stoerung.
    """
    mesh = _mesh()
    swirl = np.full(mesh.shape, 12.0)
    _, f = _felder(mesh)
    loesung = solve_periodic(mesh, swirl, f, n_blades=13, n_harmonics=2)
    for phi in loesung.phi_cos + loesung.phi_sin:
        assert np.max(np.abs(phi)) < 1e-10
    assert np.max(np.abs(loesung.c_theta_bl)) < 1e-9


def test_periodischer_anteil_faellt_mit_der_schaufelzahl():
    """Grenzfall unendlich vieler Schaufeln: die Loesung geht in den
    achsensymmetrischen Aktuatorkanal ueber, der periodische Anteil verschwindet.
    """
    mesh = _mesh()
    swirl, f = _felder(mesh)
    zahlen = (6, 12, 24, 48)
    amplituden = []
    for b in zahlen:
        loesung = solve_periodic(mesh, swirl, f, n_blades=b, n_harmonics=1)
        amplituden.append(np.max(np.abs(loesung.c_theta_bl)))
    assert all(a > b for a, b in zip(amplituden, amplituden[1:])), amplituden

    # Erwartete Rate: fuer grosses nB dominiert das Absolutglied, also
    # Phi ~ RHS * r^2 / (nB)^2. Die rechte Seite wird vom zeta-Term getragen,
    # der **nicht** mit nB skaliert; mit c_theta ~ (nB/r) Phi folgt c_theta ~ 1/(nB).
    # Geprueft wird nur die Groessenordnung des Exponenten, nicht sein Wert.
    p = np.polyfit(np.log(zahlen), np.log(amplituden), 1)[0]
    assert -1.6 < p < -0.4, f"Abklingexponent {p:.2f} unplausibel"


def test_randbedingungen_werden_eingehalten():
    mesh = _mesh()
    swirl, f = _felder(mesh)
    loesung = solve_periodic(mesh, swirl, f, n_blades=13, n_harmonics=1)
    m = mesh.metric
    from inverse_design.fd import d1

    for phi in (loesung.phi_cos[0], loesung.phi_sin[0]):
        # Ein- und Austritt: Dirichlet null. Geprueft wird **relativ** zur
        # Amplitude der Loesung; absolut bleibt das Residuum des linearen
        # Loesers stehen.
        skala = max(1e-30, np.max(np.abs(phi)))
        assert np.max(np.abs(phi[0, :])) / skala < 1e-8
        assert np.max(np.abs(phi[-1, :])) / skala < 1e-8
        # Nabe und Kranz: konormale Ableitung null
        p_xi = d1(phi, mesh.xi, axis=0)
        p_eta = d1(phi, mesh.eta, axis=1)
        konormal = m.beta * p_xi + m.gamma * p_eta
        skala = max(1e-30, np.max(np.abs(konormal)))
        assert np.max(np.abs(konormal[:, 0])) / skala < 1e-9
        assert np.max(np.abs(konormal[:, -1])) / skala < 1e-9


def test_vorzeichenkonvention_nach_borges():
    """Friert die Festlegung aus dem Gleichungsabgleich ein.

    Bei **konstantem** Umschlingungswinkel f ist zeta = 0, und die rechten
    Seiten reduzieren sich auf

        cos:  -2 sin(nBf)/(nB) * Laplace(rCtheta)
        sin:  +2 cos(nBf)/(nB) * Laplace(rCtheta)

    Fuer f = 0 verschwindet damit die Kosinusreihe vollstaendig, die Sinusreihe
    aber nicht. Wer die Reihen vertauscht oder ein Vorzeichen dreht, faellt hier
    auf -- und zwar ohne dass die Iteration divergieren wuerde.
    """
    mesh = _mesh(31, 25)
    XI = np.broadcast_to(mesh.xi[:, None], mesh.shape)
    swirl = 20.0 * (1.0 - XI) ** 2  # Laplace ungleich null
    f_null = np.zeros(mesh.shape)

    loesung = solve_periodic(mesh, swirl, f_null, n_blades=13, n_harmonics=1)
    assert np.max(np.abs(loesung.phi_cos[0])) < 1e-12, "Kosinusreihe muss verschwinden"
    assert np.max(np.abs(loesung.phi_sin[0])) > 1e-6, "Sinusreihe darf nicht verschwinden"


def test_konstantes_f_ungleich_null_aktiviert_beide_reihen():
    mesh = _mesh(31, 25)
    XI = np.broadcast_to(mesh.xi[:, None], mesh.shape)
    swirl = 20.0 * (1.0 - XI) ** 2
    b = 13
    # f so waehlen, dass n*B*f weder Vielfaches von pi noch von pi/2 ist
    f = np.full(mesh.shape, 0.3 / b)
    loesung = solve_periodic(mesh, swirl, f, n_blades=b, n_harmonics=1)
    assert np.max(np.abs(loesung.phi_cos[0])) > 1e-7
    assert np.max(np.abs(loesung.phi_sin[0])) > 1e-7


def test_hoehere_harmonische_sind_kleiner():
    mesh = _mesh(51, 41)
    swirl, f = _felder(mesh)
    loesung = solve_periodic(mesh, swirl, f, n_blades=9, n_harmonics=3)
    amp = [np.max(np.abs(p)) for p in loesung.phi_cos]
    assert amp[0] > amp[1] > amp[2], amp


def test_nyquist_grenze():
    assert max_harmonics(n_blade_nodes=120, n_blades=13) == 11
    assert max_harmonics(n_blade_nodes=10, n_blades=40) == 1


def test_unaufgeloeste_phase_wird_abgewiesen():
    """Der Phasenwaechter faengt, was die reine Knotenzaehlung uebersieht.

    Numerischer Befund, der zu dieser Pruefung gefuehrt hat: ohne sie klingt der
    periodische Anteil ueber der Schaufelzahl zunaechst ab und **waechst bei
    B = 96 wieder an** -- reines Aliasing des Quellterms.
    """
    mesh = _mesh(41, 33)
    swirl, f = _felder(mesh)
    # B = 96 bei dieser Woelbung: Phase laeuft rund 23 Perioden ueber 41 Knoten
    assert phase_step(mesh, f, 96, 1) > np.pi
    with pytest.raises(PhaseResolutionError, match="Phasensprung"):
        solve_periodic(mesh, swirl, f, n_blades=96, n_harmonics=1)

    # abschaltbar, aber nicht stillschweigend
    loesung = solve_periodic(mesh, swirl, f, 96, 1, check_resolution=False)
    assert np.isfinite(loesung.c_theta_bl).all()


def test_phasenwaechter_laesst_aufgeloeste_faelle_durch():
    mesh = _mesh(41, 33)
    swirl, f = _felder(mesh)
    assert phase_step(mesh, f, 13, 1) < np.pi
    solve_periodic(mesh, swirl, f, n_blades=13, n_harmonics=1)


def test_normierungsschalter_wirkt_und_zwar_um_die_schaufelzahl():
    """Die offene Frage aus dem Orakelabgleich bleibt beidseitig rechenbar.

    Der Schalter darf die Loesung genau um den Faktor B skalieren -- nicht mehr
    und nicht weniger. Entschieden wird die Frage nicht hier, sondern durch den
    2D-Grenzfall gegen AGARD-AG-220 (`Referenz/ORAKELABGLEICH.md`, Ergebnis 6).
    """
    mesh = _mesh(31, 25)
    swirl, f = _felder(mesh)
    b = 11
    veroeff = solve_periodic(mesh, swirl, f, b, 1)
    referenz = solve_periodic(mesh, swirl, f, b, 1, reference_normalisation=True)
    for a, c in ((veroeff.phi_cos[0], referenz.phi_cos[0]),
                 (veroeff.phi_sin[0], referenz.phi_sin[0]),
                 (veroeff.c_theta_bl, referenz.c_theta_bl)):
        # Toleranz an der Feldgroesse ausgerichtet: einzelne Knoten liegen auf
        # Rundungsniveau, dort ist ein relativer Vergleich sinnlos.
        skala = np.max(np.abs(a))
        assert np.max(np.abs(a - b * c)) / skala < 1e-9


def test_ungueltige_eingaben():
    mesh = _mesh(21, 17)
    swirl, f = _felder(mesh)
    with pytest.raises(ValueError, match="Schaufelzahl"):
        solve_periodic(mesh, swirl, f, n_blades=0, n_harmonics=1)
    with pytest.raises(ValueError, match="Harmonische"):
        solve_periodic(mesh, swirl, f, n_blades=13, n_harmonics=0)
