"""Schicht 0 -- Vorauslegung der Kantenlage aus dem Schaufelspannwinkel.

Die tragende Pruefung ist :func:`test_formel_reproduziert_die_vorlageschaufel`:
sie misst die Beziehung an einer **gebauten Maschine** nach. Alles andere sind
Konsistenz- und Umkehrproben.
"""

import os

import numpy as np
import pytest

from inverse_design.preliminary import (
    chord_from_span_angle,
    edge_fractions,
    relative_flow_angle,
    span_angle_from_chord,
    span_angle_of_blade,
)
from inverse_design.rtzt import read_rtzt

G = 9.806
# Betriebspunkt MHN-1680
D_A, NU, N_RPM, H, Q, B, ETA_H = 1.680, 0.45, 200.0, 5.2, 12.0, 6, 0.92
OMEGA = 2 * np.pi * N_RPM / 60.0
RCU_EIN = ETA_H * G * H / OMEGA
C_M = Q / (np.pi * ((0.5 * D_A) ** 2 - (0.5 * NU * D_A) ** 2))

VORLAGE = os.path.join(os.path.dirname(__file__), "..", "Referenz", "_mhn",
                       "vorlage_MHN1550.rtzt")


def _vorlage():
    """Vorlageschaufel in unserer Achsenrichtung, auf D_a skaliert."""
    b = read_rtzt(VORLAGE)
    return b.flipped_axis().scaled(0.5 * D_A / b.radii.max())


# --------------------------------------------------------------- Kernpruefung

def test_formel_reproduziert_die_vorlageschaufel():
    """Sehne aus phi_r trifft die gebaute Schaufel auf rund 1 Prozent.

    Das ist der Beleg, dass die Beziehung traegt: aus dem gemessenen
    Spannwinkel jedes Schnitts, dem Betriebspunkt und sonst nichts entsteht die
    Sehnenlaenge der bestehenden Maschine. Zugleich zeigt es, dass die Vorlage
    praktisch stossfrei auf die mittlere Relativstroemung gestaffelt ist.
    """
    b = _vorlage()
    r = b.radii
    phi = span_angle_of_blade(b.theta)

    umfang = r[:, None] * b.theta
    sehne_ist = np.hypot(b.z[:, -1] - b.z[:, 0], umfang[:, -1] - umfang[:, 0])

    sehne, _lm, _beta = chord_from_span_angle(r, phi, C_M, OMEGA, RCU_EIN, 0.0)
    fehler = 100.0 * (sehne / sehne_ist - 1.0)

    assert np.sqrt(np.mean(fehler**2)) < 1.5, "Effektivwert des Fehlers zu gross"
    assert np.max(np.abs(fehler)) < 2.5, "Maximalfehler zu gross"


def test_meridianprojektion_trifft_die_axiale_erstreckung():
    """Bei zylindrischer Kontur ist die Meridianprojektion die axiale Sehne.

    **Sie trifft deutlich schlechter als die Sehne selbst** -- hier bis 9 %
    gegen 1,5 %. Das ist keine Schwaeche der Rechnung, sondern der Hebel der
    Staffelung: ein Fehler d(beta) wirkt auf beide Groessen verschieden stark,

        Sehne          l   = phi*r / cos(b)   ->  dl/l   = tan(b) * db
        Meridianteil   l_m = phi*r * tan(b)   ->  dlm/lm = db / (sin(b) cos(b))

    Am Kranz (b = 22,7 Grad) sind das je 2 Grad Staffelungsfehler 1,5 % auf die
    Sehne, aber 9,8 % auf die Meridianprojektion. Weil gerade die
    Meridianprojektion die **Kantenlage** bestimmt, ist das die praktisch
    massgebliche Unsicherheit der Abschaetzung: rund 10 %, nicht 1 %.
    """
    b = _vorlage()
    r = b.radii
    phi = span_angle_of_blade(b.theta)
    l_ax_ist = np.abs(b.z[:, -1] - b.z[:, 0])

    _l, lm, _beta = chord_from_span_angle(r, phi, C_M, OMEGA, RCU_EIN, 0.0)
    fehler = 100.0 * (lm / l_ax_ist - 1.0)
    assert np.sqrt(np.mean(fehler**2)) < 5.0
    assert np.max(np.abs(fehler)) < 10.0


def test_anstellwinkel_der_vorlage_ist_klein():
    """Die gebaute Schaufel folgt der mittleren Relativstroemung auf wenige Grad.

    Waere das nicht so, traege die Sehnenformel nicht -- die beiden Aussagen
    sind dieselbe.
    """
    b = _vorlage()
    r = b.radii
    umfang = r[:, None] * b.theta
    beta_geo = np.arctan2(np.abs(b.z[:, -1] - b.z[:, 0]),
                          np.abs(umfang[:, -1] - umfang[:, 0]))
    beta_stroemung = relative_flow_angle(r, C_M, OMEGA, RCU_EIN, 0.0)
    delta = np.degrees(beta_geo - beta_stroemung)
    assert np.abs(np.mean(delta)) < 1.5
    assert np.max(np.abs(delta)) < 3.0


# ------------------------------------------------------------------- Umkehrung

def test_umkehrung_ist_konsistent():
    r = np.linspace(0.38, 0.84, 11)
    phi_soll = 66.5
    _l, lm, _b = chord_from_span_angle(r, phi_soll, C_M, OMEGA, RCU_EIN, 0.0)
    phi_zurueck = span_angle_from_chord(r, lm, C_M, OMEGA, RCU_EIN, 0.0)
    assert np.allclose(phi_zurueck, phi_soll, rtol=1e-12)


def test_spannwinkel_der_vorlage_liegt_im_erwarteten_band():
    """Anhaltswert, auf den sich die Vorbelegung stuetzt: rund 66,5 Grad."""
    phi = span_angle_of_blade(_vorlage().theta)
    assert phi.mean() == pytest.approx(66.5, abs=0.5)
    assert 55.0 < phi.min() < phi.max() < 75.0


# ------------------------------------------------------- Verhalten der Formel

def test_sehne_waechst_mit_dem_spannwinkel():
    r = np.array([0.5])
    l1, _m1, _b1 = chord_from_span_angle(r, 50.0, C_M, OMEGA, RCU_EIN, 0.0)
    l2, _m2, _b2 = chord_from_span_angle(r, 70.0, C_M, OMEGA, RCU_EIN, 0.0)
    assert l2[0] / l1[0] == pytest.approx(70.0 / 50.0, rel=1e-12)


def test_sehne_ist_am_kranz_laenger_als_an_der_nabe():
    """Bei konstantem Spannwinkel waechst die wahre Sehne mit dem Radius --
    die **axiale** Erstreckung faellt dagegen, weil die Staffelung flacher wird.
    Genau dieses Gegenlaeufige zeigt die gebaute Schaufel auch."""
    r = np.array([0.38, 0.84])
    l, lm, _b = chord_from_span_angle(r, 66.5, C_M, OMEGA, RCU_EIN, 0.0)
    assert l[1] > l[0]
    assert lm[1] < lm[0]


def test_stroemungswinkel_faellt_nach_aussen():
    r = np.linspace(0.38, 0.84, 9)
    beta = relative_flow_angle(r, C_M, OMEGA, RCU_EIN, 0.0)
    assert np.all(np.diff(beta) < 0.0)


def test_stumpfe_eintrittswinkel_sind_zulaessig():
    """beta_1 > 90 Grad muss durchgehen -- der Normalfall an stark belasteten Naben.

    Sobald c_theta,ein die Umfangsgeschwindigkeit uebersteigt, eilt die
    Absolutstroemung der Schaufel voraus und der relative Eintrittswinkel wird
    stumpf. Das ist **kein** Fehlerzustand. Geprueft am Betriebspunkt
    D_a = 2,4 m, n = 160 min^-1, H = 14 m, Q = 17 m^3/s: dort ist an der Nabe
    c_theta,ein/u = 1,54 und beta_1 = 136 Grad.

    Dieser Test haelt fest, dass die Abschaetzung solche Faelle **nicht**
    zurueckweist -- eine Auslegung darf an der Solidity scheitern, nicht am
    Stroemungswinkel.
    """
    omega = 2 * np.pi * 160.0 / 60.0
    rcu = 0.92 * G * 14.0 / omega
    r = np.array([0.54])
    c_m = 17.0 / (np.pi * (1.2**2 - 0.54**2))

    u = omega * r
    beta_1 = np.degrees(np.arctan2(c_m, u - rcu / r))
    assert beta_1[0] > 90.0, "Testfall trifft die Bedingung nicht mehr"
    assert (rcu / r / u)[0] > 1.0

    laenge, l_m, beta_inf = chord_from_span_angle(r, 66.5, c_m, omega, rcu, 0.0)
    assert np.all(np.isfinite(laenge)) and np.all(laenge > 0)
    assert np.all(l_m > 0)
    assert 0.0 < np.degrees(beta_inf[0]) < 90.0


def test_meridionale_mittelstroemung_wird_als_grenze_gemeldet():
    """beta_unendlich >= 90 Grad ist die Grenze der Naeherung -- mit klarer Meldung.

    Konstruiert: sehr kleiner Radius bei hohem Drall, so dass die **mittlere**
    Umfangskomponente die Umfangsgeschwindigkeit uebersteigt.
    """
    with pytest.raises(ValueError, match="beta_unendlich"):
        chord_from_span_angle(np.array([0.05]), 66.5, C_M, OMEGA, RCU_EIN, 0.0)


@pytest.mark.parametrize("phi", [0.0, -5.0])
def test_unsinniger_spannwinkel_wird_zurueckgewiesen(phi):
    with pytest.raises(ValueError):
        chord_from_span_angle(np.array([0.5]), phi, C_M, OMEGA, RCU_EIN, 0.0)


def test_radius_null_wird_zurueckgewiesen():
    with pytest.raises(ValueError):
        relative_flow_angle(np.array([0.0]), C_M, OMEGA, RCU_EIN, 0.0)


# ------------------------------------------------------------- Kantenanteile

def test_kantenanteile_bei_radialer_hinterkante():
    """Hinterkante fest, Vorderkante folgt der Sehne -- so wie die Vorlage es macht."""
    r = np.linspace(0.38, 0.84, 9)
    _l, lm, _b = chord_from_span_angle(r, 66.5, C_M, OMEGA, RCU_EIN, 0.0)
    L = np.full_like(r, 2.5)
    lef, tef = edge_fractions(lm, L, te_fraction=0.62)
    assert np.allclose(tef, 0.62)
    assert np.all(lef < tef)
    # Vorderkante an der Nabe weiter stromauf als am Kranz -> gepfeilt
    assert lef[0] < lef[-1]
    assert np.allclose(tef - lef, lm / L)


def test_zu_lange_sehne_wird_zurueckgewiesen():
    r = np.array([0.38, 0.84])
    _l, lm, _b = chord_from_span_angle(r, 66.5, C_M, OMEGA, RCU_EIN, 0.0)
    with pytest.raises(ValueError, match="Vorderkante"):
        edge_fractions(lm, np.full_like(r, 0.5), te_fraction=0.5)


def test_hinterkante_hinter_dem_gebiet_wird_zurueckgewiesen():
    r = np.array([0.5])
    _l, lm, _b = chord_from_span_angle(r, 30.0, C_M, OMEGA, RCU_EIN, 0.0)
    with pytest.raises(ValueError, match="Hinterkante"):
        edge_fractions(lm, np.array([3.0]), te_fraction=1.4)
