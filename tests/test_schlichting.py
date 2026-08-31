"""Schlichting-Gitteranalyse (AGARD-Abnahme) -- Verifikationstests.

Die tragende Pruefung ist die dreistufige Verifikation am publizierten
Rechenbeispiel NACA 8410 (t/l = 0,75, lambda = 30 Grad): Matrix gegen
Tafel 4.9, Loesungen gegen Tafel 4.9, Endgroessen gegen die publizierten
Werte. Dazu der analytische Grenzfall der ebenen Platte als Einzelprofil.

Errata der Quelle, die diese Tests mit belegen, stehen im Modulkopf von
`Referenz/_agard/schlichting.py`.
"""

import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "Referenz", "_agard"))

from schlichting import (  # noqa: E402
    GitterDaten, NACA8410_BEISPIEL, TAFEL_4_9_GEDRUCKT_43, TAFEL_4_9_LOESUNG_0,
    TAFEL_4_9_MATRIX, analysiere, matrix_aufbauen, verifikation,
)


def test_dreistufige_verifikation_am_beispiel():
    """Matrix, Loesungen und Endgroessen treffen das publizierte Beispiel."""
    protokoll = verifikation()
    assert len(protokoll) >= 5


def test_erratum_in_tafel_4_9_ist_belegt():
    """Mit dem gedruckten Wert -0,1003 verfehlt die Tafelmatrix ihre eigenen
    Loesungen; mit der Korrektur -1,1003 trifft sie sie um Groessenordnungen
    besser. Das belegt den Druckfehler unabhaengig von unserer Formel-Lesart."""
    d = NACA8410_BEISPIEL
    rhs = np.r_[d.dyf, d.dyd]
    gut = np.max(np.abs(np.linalg.solve(TAFEL_4_9_MATRIX, rhs)
                        - TAFEL_4_9_LOESUNG_0))
    m = TAFEL_4_9_MATRIX.copy()
    m[4, 3] = TAFEL_4_9_GEDRUCKT_43
    schlecht = np.max(np.abs(np.linalg.solve(m, rhs) - TAFEL_4_9_LOESUNG_0))
    assert gut < 4e-4
    assert schlecht > 5e-2


def test_ebene_platte_als_einzelprofil_ist_exakt():
    """Grenzfall ohne Gitterwirkung: duennes ungewoelbtes Profil.

    Alle Abwindfunktionen null (t/l -> unendlich), Skelett und Dicke eben:
    das System entkoppelt, A1 = A2 = B = 0, und der Auftrieb ist die exakte
    Duennprofil-Loesung c_A = 2 pi sin(alpha).
    """
    d = GitterDaten.einzelprofil((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    e = analysiere(d)
    assert np.allclose(e.x0, 0.0, atol=1e-14)
    assert e.xa[0] == pytest.approx(1.0, abs=1e-12)          # A0alpha/2
    assert np.allclose(e.xa[1:], 0.0, atol=1e-12)
    for a in (0.0, 5.0, -10.0):
        assert e.c_auftrieb(a) == pytest.approx(
            2.0 * math.pi * math.sin(math.radians(a)), abs=1e-12)


def test_matrixaufbau_liefert_die_rechten_seiten_der_quelle():
    """System 1: dy_f/dx bzw. dy_d/dx; System 2: -1 bzw. 0 (Gl. 4.77)."""
    m, rhs0, rhsa = matrix_aufbauen(NACA8410_BEISPIEL)
    assert m.shape == (6, 6)
    assert np.allclose(rhs0, np.r_[NACA8410_BEISPIEL.dyf, NACA8410_BEISPIEL.dyd])
    assert np.allclose(rhsa, [-1, -1, -1, 0, 0, 0])


def test_schiedsspruch_faktor_b_diskriminiert():
    """Der Schiedsspruch der Faktor-B-Frage als Dauertest (verkleinert).

    Asymmetrisch belasteter 2D-Grenzfall bei festem Betriebspunkt nahe
    t/l = 0,75, beta_S = 60 Grad: die Schlichting-Analyse der entworfenen
    Skelettlinie muss mit der publizierten Skalierung die Sollumlenkung
    nahezu treffen und mit der 1/B-Skalierung um die klassische
    Minderumlenkung verfehlen. Referenzwerte des vollen, eingestellten
    Schiedsspruchs (321 Knoten): +0,36 % gegen -20,8 %
    (`Referenz/AGARD_ABNAHME.md`, Schritt 4).
    """
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                    "Referenz", "_agard"))
    from schiedsspruch import ASYMMETRISCH, entwurf_2d, vermesse

    res = {}
    for ref in (False, True):
        mesh, erg, swirl, le, te = entwurf_2d(5.6, 4.9, ASYMMETRISCH, ref,
                                              n_xi=121, n_eta=9, n_harm=1)
        assert erg.converged
        res[ref] = vermesse(mesh, erg, swirl, le, te).residuum
    assert res[False] > -0.06, "publizierte Skalierung verfehlt die Umlenkung"
    assert res[True] < -0.13, "1/B-Skalierung zeigt keine Minderumlenkung mehr"
    assert res[False] - res[True] > 0.12
