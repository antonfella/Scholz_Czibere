"""Ordnungsnachweis der Differenzenoperatoren.

Abnahme zu Schritt 3 der Aufbaureihenfolge (`Referenz/ARCHITEKTUR.md`).
Der Punkt ist nicht akademisch: die Referenzimplementierung erreicht im Inneren
nur erste Ordnung, weil sie den Mittelterm der Zweipunktform weglaesst, und ihr
Gitter hat Spruenge genau an Vorder- und Hinterkante.
"""

import numpy as np
import pytest

from inverse_design.fd import d1, d2


def _nonuniform(n: int, a: float = 0.0, b: float = 1.0) -> np.ndarray:
    """Bewusst ungleichmaessiges Gitter -- hier trennt sich 1. von 2. Ordnung."""
    s = np.linspace(0.0, 1.0, n)
    return a + (b - a) * (s + 0.3 * np.sin(np.pi * s) ** 2) / (1.0 + 0.0)


def _order(errors: list[float], sizes: list[int]) -> float:
    """Beobachtete Konvergenzordnung aus zwei Aufloesungen."""
    return np.log(errors[-2] / errors[-1]) / np.log(sizes[-1] / sizes[-2])


@pytest.mark.parametrize("gitter", ["aequidistant", "nicht-aequidistant"])
def test_erste_ableitung_zweite_ordnung(gitter):
    sizes, errs = [], []
    for n in (41, 81, 161):
        x = np.linspace(0.0, 1.0, n) if gitter == "aequidistant" else _nonuniform(n)
        f = np.exp(x) * np.sin(3.0 * x)
        soll = np.exp(x) * (np.sin(3.0 * x) + 3.0 * np.cos(3.0 * x))
        errs.append(np.max(np.abs(d1(f[:, None], x, axis=0)[:, 0] - soll)))
        sizes.append(n)
    p = _order(errs, sizes)
    assert p > 1.9, f"Ordnung {p:.2f} auf {gitter}em Gitter -- erwartet 2"


def test_zweite_ableitung_zweite_ordnung_aequidistant():
    sizes, errs = [], []
    for n in (41, 81, 161):
        x = np.linspace(0.0, 1.0, n)
        f = np.exp(x) * np.sin(3.0 * x)
        soll = np.exp(x) * (6.0 * np.cos(3.0 * x) - 8.0 * np.sin(3.0 * x))
        errs.append(np.max(np.abs(d2(f[:, None], x, axis=0)[:, 0] - soll)))
        sizes.append(n)
    p = _order(errs, sizes)
    assert p > 1.9, f"Ordnung {p:.2f} -- erwartet 2"


def test_polynome_werden_exakt_differenziert():
    """Zweite Ordnung heisst: Polynome bis Grad 2 exakt, auch am Rand."""
    x = _nonuniform(17)
    f = (2.0 - 3.0 * x + 4.0 * x**2)[:, None]
    np.testing.assert_allclose(d1(f, x, axis=0)[:, 0], -3.0 + 8.0 * x, atol=1e-11)
    np.testing.assert_allclose(d2(f, x, axis=0)[:, 0], 8.0, atol=1e-9)


def test_mittelterm_ist_vorhanden():
    """Gegenprobe zum Fallstrick: die Zweipunktform ohne Mittelterm scheitert hier.

    Auf stark ungleichmaessigem Gitter differenziert sie eine Parabel nicht mehr
    exakt. Wenn dieser Test faellt, wurde der v(i)-Term entfernt.
    """
    x = np.array([0.0, 0.1, 0.5, 1.2, 2.0])
    f = (x**2)[:, None]
    exakt = d1(f, x, axis=0)[:, 0]
    naiv = np.empty_like(exakt)
    naiv[1:-1] = (f[2:, 0] - f[:-2, 0]) / (x[2:] - x[:-2])
    naiv[0], naiv[-1] = exakt[0], exakt[-1]
    np.testing.assert_allclose(exakt, 2.0 * x, atol=1e-12)
    assert np.max(np.abs(naiv[1:-1] - 2.0 * x[1:-1])) > 1e-3
