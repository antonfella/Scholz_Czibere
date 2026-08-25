"""Finite Differenzen auf nicht-aequidistanten Gittern.

Schicht 3 der Architektur (`Referenz/ARCHITEKTUR.md`), hier vorgezogen, weil die
Metrik in Schicht 1 sie bereits braucht.

Alle Formeln sind **kompakte Drei-Punkt-Stencils zweiter Ordnung**. Das ist eine
bewusste Abweichung von der Referenzimplementierung, die im Inneren die
Zweipunktform (v(+) - v(-)) / (x(+) - x(-)) ohne den v(i)-Term verwendet; die ist
auf nicht-aequidistantem Gitter nur erster Ordnung, und das Gitter hat Spruenge
genau an Vorder- und Hinterkante (Fallstrick 4.5 in
`Referenz/PHASE0_Referenzimplementierung.md`).

Zweite Ableitungen werden **nicht** durch zweimalige Anwendung der ersten
gebildet: das ergaebe einen Fuenf-Punkt-Traeger, entkoppelte gerade und ungerade
Knoten und einen unsymmetrischen Mischterm.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

__all__ = ["d1", "d2", "d1_mixed", "d1_matrix", "d2_matrix"]


def _d1_rows(x: np.ndarray):
    """Zeilen (Index, Spalten, Gewichte) des Operators der ersten Ableitung."""
    n = x.size
    hm = x[1:-1] - x[:-2]
    hp = x[2:] - x[1:-1]
    rows = [
        (np.arange(1, n - 1), np.arange(0, n - 2), -hp / (hm * (hm + hp))),
        (np.arange(1, n - 1), np.arange(1, n - 1), (hp - hm) / (hm * hp)),
        (np.arange(1, n - 1), np.arange(2, n), hm / (hp * (hm + hp))),
    ]
    for idx, (i0, i1, i2) in ((0, (0, 1, 2)), (n - 1, (n - 1, n - 2, n - 3))):
        a, b = x[i1] - x[i0], x[i2] - x[i0]
        w = (-(a + b) / (a * b), b / (a * (b - a)), a / (b * (a - b)))
        for col, val in zip((i0, i1, i2), w):
            rows.append((np.array([idx]), np.array([col]), np.array([val])))
    return rows


def _d2_rows(x: np.ndarray):
    """Zeilen des Operators der zweiten Ableitung."""
    n = x.size
    hm = x[1:-1] - x[:-2]
    hp = x[2:] - x[1:-1]
    rows = [
        (np.arange(1, n - 1), np.arange(0, n - 2), 2.0 / (hm * (hm + hp))),
        (np.arange(1, n - 1), np.arange(1, n - 1), -2.0 / (hm * hp)),
        (np.arange(1, n - 1), np.arange(2, n), 2.0 / (hp * (hm + hp))),
    ]
    ends = ((0, (0, 1, 2, 3)), (n - 1, (n - 1, n - 2, n - 3, n - 4)))
    for idx, (i0, i1, i2, i3) in ends:
        a, b, c = x[i1] - x[i0], x[i2] - x[i0], x[i3] - x[i0]
        w = (
            2.0 * (a + b + c) / (a * b * c),
            -2.0 * (b + c) / (a * (a - b) * (a - c)),
            -2.0 * (a + c) / (b * (b - a) * (b - c)),
            -2.0 * (a + b) / (c * (c - a) * (c - b)),
        )
        for col, val in zip((i0, i1, i2, i3), w):
            rows.append((np.array([idx]), np.array([col]), np.array([val])))
    return rows


def _to_csr(rows, n: int) -> sp.csr_matrix:
    i = np.concatenate([r[0] for r in rows])
    j = np.concatenate([r[1] for r in rows])
    v = np.concatenate([np.asarray(r[2], dtype=float).ravel() for r in rows])
    return sp.csr_matrix((v, (i, j)), shape=(n, n))


def d1_matrix(x: np.ndarray) -> sp.csr_matrix:
    """Differentiationsmatrix der ersten Ableitung, identisch zu :func:`d1`."""
    x = np.asarray(x, dtype=float)
    if x.size < 3:
        raise ValueError("mindestens drei Stuetzstellen noetig")
    return _to_csr(_d1_rows(x), x.size)


def d2_matrix(x: np.ndarray) -> sp.csr_matrix:
    """Differentiationsmatrix der zweiten Ableitung, identisch zu :func:`d2`."""
    x = np.asarray(x, dtype=float)
    if x.size < 4:
        raise ValueError("mindestens vier Stuetzstellen noetig")
    return _to_csr(_d2_rows(x), x.size)


def _check(x: np.ndarray, f: np.ndarray, axis: int) -> None:
    if x.ndim != 1:
        raise ValueError("Koordinatenvektor muss eindimensional sein")
    if x.size < 3:
        raise ValueError("mindestens drei Stuetzstellen noetig")
    if f.shape[axis] != x.size:
        raise ValueError(
            f"Feldachse {axis} hat Laenge {f.shape[axis]}, "
            f"Koordinatenvektor hat Laenge {x.size}"
        )
    if not np.all(np.diff(x) > 0):
        raise ValueError("Koordinaten muessen streng monoton steigen")


def _bcast(w: np.ndarray, ndim: int, axis: int) -> np.ndarray:
    """Gewichtsvektor auf die Feldform aufblasen."""
    shape = [1] * ndim
    shape[axis] = w.size
    return w.reshape(shape)


def d1(f: np.ndarray, x: np.ndarray, axis: int = 0) -> np.ndarray:
    """Erste Ableitung, zweite Ordnung, nicht-aequidistant.

    Innen der volle Drei-Punkt-Stencil einschliesslich des Mittelterms:

        f'(i) = -hp/(hm*(hm+hp)) * f(i-1)
                + (hp-hm)/(hm*hp) * f(i)
                + hm/(hp*(hm+hp)) * f(i+1)

    mit hm = x(i)-x(i-1) und hp = x(i+1)-x(i). Fuer hm = hp geht das in die
    zentrale Differenz ueber; der Mittelterm verschwindet dann.

    Am Rand einseitig, ebenfalls zweite Ordnung (exakte Lagrange-Ableitung
    ueber drei Punkte).
    """
    f = np.asarray(f, dtype=float)
    x = np.asarray(x, dtype=float)
    _check(x, f, axis)

    out = np.empty_like(f)
    fm = np.moveaxis(f, axis, 0)
    om = np.moveaxis(out, axis, 0)

    hm = x[1:-1] - x[:-2]
    hp = x[2:] - x[1:-1]
    w_m = _bcast(-hp / (hm * (hm + hp)), fm.ndim, 0)
    w_0 = _bcast((hp - hm) / (hm * hp), fm.ndim, 0)
    w_p = _bcast(hm / (hp * (hm + hp)), fm.ndim, 0)
    om[1:-1] = w_m * fm[:-2] + w_0 * fm[1:-1] + w_p * fm[2:]

    # Rand: exakte Ableitung des Lagrange-Polynoms durch drei Punkte
    om[0] = _one_sided(fm[0], fm[1], fm[2], x[0], x[1], x[2])
    om[-1] = _one_sided(fm[-1], fm[-2], fm[-3], x[-1], x[-2], x[-3])
    return out


def _one_sided(f0, f1, f2, x0, x1, x2):
    """Ableitung bei x0 aus den Punkten x0, x1, x2 (Lagrange, exakt)."""
    a = x1 - x0
    b = x2 - x0
    return (-(a + b) / (a * b)) * f0 + (b / (a * (b - a))) * f1 + (a / (b * (a - b))) * f2


def d2(f: np.ndarray, x: np.ndarray, axis: int = 0) -> np.ndarray:
    """Zweite Ableitung, kompakter Drei-Punkt-Stencil, nicht-aequidistant.

        f''(i) = 2/(hm*(hm+hp)) * f(i-1)
                 - 2/(hm*hp)    * f(i)
                 + 2/(hp*(hm+hp))* f(i+1)

    Auf aequidistantem Gitter zweite Ordnung, auf nicht-aequidistantem erste --
    das ist die uebliche und unvermeidliche Eigenschaft des kompakten Stencils.
    Am Rand vier Punkte.
    """
    f = np.asarray(f, dtype=float)
    x = np.asarray(x, dtype=float)
    _check(x, f, axis)
    if x.size < 4:
        raise ValueError("zweite Ableitung braucht mindestens vier Stuetzstellen")

    out = np.empty_like(f)
    fm = np.moveaxis(f, axis, 0)
    om = np.moveaxis(out, axis, 0)

    hm = x[1:-1] - x[:-2]
    hp = x[2:] - x[1:-1]
    w_m = _bcast(2.0 / (hm * (hm + hp)), fm.ndim, 0)
    w_0 = _bcast(-2.0 / (hm * hp), fm.ndim, 0)
    w_p = _bcast(2.0 / (hp * (hm + hp)), fm.ndim, 0)
    om[1:-1] = w_m * fm[:-2] + w_0 * fm[1:-1] + w_p * fm[2:]

    om[0] = _one_sided_d2(fm[0], fm[1], fm[2], fm[3], x[0], x[1], x[2], x[3])
    om[-1] = _one_sided_d2(fm[-1], fm[-2], fm[-3], fm[-4], x[-1], x[-2], x[-3], x[-4])
    return out


def _one_sided_d2(f0, f1, f2, f3, x0, x1, x2, x3):
    """Zweite Ableitung bei x0 aus vier Punkten (Lagrange, exakt)."""
    # Lagrange-Basis L_k(t) mit t = x - x0; benoetigt wird L_k''(0).
    # Fuer L0 ist der Zaehler (t-a)(t-b)(t-c), also L0''(0) = 2(a+b+c)/(abc).
    a, b, c = x1 - x0, x2 - x0, x3 - x0
    w0 = 2.0 * (a + b + c) / (a * b * c)
    w1 = -2.0 * (b + c) / (a * (a - b) * (a - c))
    w2 = -2.0 * (a + c) / (b * (b - a) * (b - c))
    w3 = -2.0 * (a + b) / (c * (c - a) * (c - b))
    return w0 * f0 + w1 * f1 + w2 * f2 + w3 * f3


def d1_mixed(f: np.ndarray, x0: np.ndarray, x1: np.ndarray) -> np.ndarray:
    """Gemischte Ableitung d2f/(dx0 dx1) durch Hintereinanderausfuehrung.

    Fuer den Mischterm ist das zulaessig und symmetrisch, weil beide Richtungen
    denselben Drei-Punkt-Stencil verwenden -- anders als bei der zweiten
    Ableitung in einer Richtung, wo die Hintereinanderausfuehrung den Traeger
    aufweitet und gerade von ungeraden Knoten entkoppelt.
    """
    return d1(d1(f, x0, axis=0), x1, axis=1)
