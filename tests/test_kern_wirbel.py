"""Abnahme der kern-Verdrahtung der Modellerweiterung (Stufe A).

Geprueft wird die neue Drall-Familie "nabenentlastung" (Randabflachung K6)
und die Durchreichung des Wirbelmodells durch `entwerfen` -- der
Freiwirbel-Grenzfall auf Kettenebene (K1) und ein konvergierender
Entwurf mit entlasteter Nabe samt scharfem Bilanzwaechter.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "app"))

from kern import (  # noqa: E402
    Belastung,
    Betriebspunkt,
    Drall,
    Rechenoptionen,
    entwerfen,
)


def test_nabenentlastung_profil_erfuellt_k6():
    """Randabflachung: d(r*c_theta)/dr = 0 an Nabe und Kranz; Normierung
    durchflussgewichtet; Naben-/Kranzverhaeltnis = 1 - entlastung."""
    d = Drall("nabenentlastung", entlastung=0.4)
    r = np.linspace(0.5, 1.2, 401)
    p = d.profil(r, 5.0)

    h = r[1] - r[0]
    skala = (p[-1] - p[0]) / (r[-1] - r[0])   # mittlere Steigung als Massstab
    assert abs((p[1] - p[0]) / h) < 1e-3 * abs(skala)
    assert abs((p[-1] - p[-2]) / h) < 1e-3 * abs(skala)

    # durchflussgewichtet (c_m konstant angenommen -> Gewicht r)
    s = np.linspace(0.0, 1.0, r.size)
    mittel = np.trapezoid(p * r, s) / np.trapezoid(r, s)
    assert abs(mittel - 5.0) < 1e-12 * 5.0

    assert abs(p[0] / p[-1] - (1.0 - 0.4)) < 1e-12
    assert np.all(np.diff(p) >= 0.0)


def test_entlastungszone_lokalisiert_und_erfuellt_k6():
    """Revision B (30.08.2026): `breite` begrenzt die Entlastung auf die
    nabenseitige Zone; oberhalb bleibt das Profil exakt flach (kein
    Arbeit-Schieben an den Kranz ueber das Freiwirbelniveau der Zone
    hinaus), und die Randabflachung (K6) gilt weiterhin an beiden Waenden
    samt glattem Zonenuebergang."""
    d = Drall("nabenentlastung", entlastung=0.4, breite=0.3)
    r = np.linspace(0.5, 1.2, 701)
    p = d.profil(r, 5.0)

    h = r[1] - r[0]
    aussen = p[-1]
    # oberhalb der Zone exakt flach
    span = (r - r.min()) / (r.max() - r.min())
    oben = span >= 0.3
    assert np.all(np.abs(p[oben] - aussen) < 1e-12 * aussen)
    # Naben-Randabflachung und Absenkung (1 - a) gegen das Aussenniveau
    assert abs((p[1] - p[0]) / h) < 1e-3 * abs(aussen - p[0]) / (r[-1] - r[0]) * 100
    assert abs(p[0] / aussen - 0.6) < 1e-12
    # Zonenuebergang glatt: keine Steigungsspitze am Rand der Zone
    dp = np.diff(p) / h
    k = int(np.argmin(np.abs(span - 0.3)))
    assert abs(dp[k]) < 0.05 * np.max(np.abs(dp))
    # breite = 1 ist exakt die bisherige Vollspannweiten-Rampe
    alt = Drall("nabenentlastung", entlastung=0.4, breite=1.0).profil(r, 5.0)
    span_form = 1.0 - 0.4 * (1.0 - (span**3 * (10 + span * (-15 + 6 * span))))
    s = np.linspace(0.0, 1.0, r.size)
    norm = np.trapezoid(span_form * r, s) / np.trapezoid(r, s)
    np.testing.assert_allclose(alt, span_form * 5.0 / norm, rtol=1e-12)


def test_nabenentlastung_aktiviert_wirbelmodell_automatisch():
    assert Drall("nabenentlastung").aktiviert_wirbelmodell
    assert not Drall().aktiviert_wirbelmodell
    assert not Drall("exponent", exponent=1.0).aktiviert_wirbelmodell
    assert Drall("exponent", exponent=1.0, wirbelmodell=True).aktiviert_wirbelmodell


def test_entlastung_null_ist_der_freiwirbel_grenzfall():
    """K1 auf Kettenebene, **bitgenau**: nabenentlastung mit entlastung = 0
    rechnet mit aktivem Wirbelmodell exakt den Freiwirbel-Standardpfad --
    bei konstantem Eintrittsdrall sind alle Erweiterungsterme exakt null
    und das bisherige Randprofil ist die exakte Loesung der Gl. (10.3)."""
    bp, bel, opt = Betriebspunkt(), Belastung(), Rechenoptionen.stufe("grob")
    alt = entwerfen(bp, bel, opt)
    neu = entwerfen(bp, bel, opt, drall=Drall("nabenentlastung", entlastung=0.0))
    assert alt.erg.converged and neu.erg.converged
    assert np.array_equal(neu.erg.f, alt.erg.f)
    assert np.array_equal(neu.erg.mean.psi, alt.erg.mean.psi)
    assert neu.moment_druck == alt.moment_druck
    assert neu.moment_euler == alt.moment_euler


def test_entwurf_mit_nabenentlastung_konvergiert_und_bilanziert():
    """Integration: Standard-Betriebspunkt mit 35 % Nabenentlastung.

    Der scharfe Waechter ist die Kennzahl "Abweichung mittlerer Anteil"
    (Befund 4): der mittlere Anteil des Druckintegrals muss die
    dPsi-gewichtete Drallbilanz treffen -- auch mit konvektierter
    Wirbelstaerke. Der Linearisierungsrest ist Belastungsindikator,
    kein Abnahmekriterium.
    """
    e = entwerfen(Betriebspunkt(), Belastung(), Rechenoptionen.stufe("grob"),
                  drall=Drall("nabenentlastung", entlastung=0.35))
    kz = e.kennzahlen
    assert kz["konvergiert"]
    assert kz["Abweichung mittlerer Anteil [%]"] < 0.5
    # Austrittsdrall bleibt strukturell null (Stufe A: Variante a)
    assert kz["Austrittsdrall max"] < 1e-10
    # Vorgabe kommt an: Nabe traegt (1 - entlastung) des Kranzdralls
    assert abs(e.swirl[e.le, 0] / e.swirl[e.le, -1] - 0.65) < 1e-9


def test_unbekannte_verteilung_wird_gemeldet():
    assert Drall("quatsch").pruefen()
    assert Drall("nabenentlastung", entlastung=1.0).pruefen()
    assert not Drall("nabenentlastung", entlastung=0.5).pruefen()
