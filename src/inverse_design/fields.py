"""Schicht 2 -- abgeleitete Felder: Drall, Tangentialdicke, Blockage.

Einheitendisziplin
------------------
Alle Groessen hier sind **physikalisch** (m, m/s, m^2/s), nicht auf Xi/Eta
bezogen. Kontravariante Komponenten treten erst in Schicht 4 auf und werden dort
eigens gekennzeichnet. Die Verwechslung der beiden ist in dieser
Verfahrensfamilie der haeufigste stille Fehler.

Zwei Normierungen, die leicht falsch gelesen werden (Fallstrick 4.8):

* ``t_n`` ist auf **eine skalare** Bezugslaenge fuer alle Spannweiten bezogen,
  nicht auf die jeweilige Sehnenlaenge.
* ``mhat`` ist eine Xi-normierte, **spannweitenunabhaengige** Koordinate, nicht
  die Bogenlaenge der jeweiligen Stromlinie.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator

from .mesh import Metric

__all__ = [
    "swirl_from_extraction",
    "thickness_profile",
    "tangential_thickness",
    "blockage_factor",
    "BlockageError",
]


class BlockageError(ValueError):
    """Blockage unter der zulaessigen Grenze -- Auslegung nicht durchfuehrbar."""


def swirl_from_extraction(
    extraction: np.ndarray, mhat: np.ndarray, inlet_swirl: np.ndarray | float, axis: int = 0
) -> np.ndarray:
    """Drallfeld r*c_theta aus der Entnahmerate.

    Vorzeichenkonvention, ausdruecklich: ``extraction`` ist die **positive**
    Entnahmerate, also das Negative von lambda = d(r*c_theta)/dmhat nach
    LA20 Gl. (1). Damit ist

        r*c_theta(mhat) = r*c_theta,ein - Integral_0^mhat extraction dmhat'

    im Turbinenfall monoton fallend. Das Integral ueber [0, 1] ist gerade
    Delta(r*c_theta); wurde ``extraction`` mit
    :meth:`SpanwiseLoading.normalized` auf dieses Delta normiert, trifft der
    Austrittsdrall den Sollwert **exakt** -- die Euler-Bilanz ist strukturell
    geschlossen und braucht keine Assertion.
    """
    e = np.asarray(extraction, dtype=float)
    m = np.broadcast_to(np.asarray(mhat, dtype=float), e.shape)

    # Kumulatives Trapez entlang axis
    em = np.moveaxis(e, axis, 0)
    mm = np.moveaxis(m, axis, 0)
    dm = np.diff(mm, axis=0)
    beitrag = 0.5 * (em[1:] + em[:-1]) * dm
    kum = np.concatenate([np.zeros_like(em[:1]), np.cumsum(beitrag, axis=0)], axis=0)
    kum = np.moveaxis(kum, 0, axis)
    return np.asarray(inlet_swirl, dtype=float) - kum


def thickness_profile(
    mhat_nodes: np.ndarray,
    values: np.ndarray,
    mhat: np.ndarray,
    reference_length: float,
) -> np.ndarray:
    """Dickenverteilung aus Stuetzstellen, formerhaltend interpoliert.

    Verwendet wird PCHIP: monoton-erhaltend und **ohne Ueberschwinger**. Das ist
    kein Komfort, sondern das Abnahmekriterium -- ein Spline mit Ueberschwingen
    erzeugt negative Dicken zwischen den Stuetzstellen, und die fallen erst
    beim Vernetzen auf.

    ``values`` sind auf ``reference_length`` bezogen (mittlere
    Meridianprojektion der Schaufelsehne), das Ergebnis ist eine Laenge.
    """
    nodes = np.asarray(mhat_nodes, dtype=float)
    vals = np.asarray(values, dtype=float)
    if nodes.ndim != 1 or vals.shape != nodes.shape:
        raise ValueError("Stuetzstellen und Werte muessen gleiche 1D-Form haben")
    if np.any(np.diff(nodes) <= 0):
        raise ValueError("Stuetzstellen muessen streng monoton steigen")
    if np.any(vals < 0.0):
        raise ValueError("negative Dickenvorgabe")

    interp = PchipInterpolator(nodes, vals, extrapolate=False)
    m = np.clip(np.asarray(mhat, dtype=float), nodes[0], nodes[-1])
    return reference_length * np.maximum(interp(m), 0.0)


def tangential_thickness(
    t_n: np.ndarray, r: np.ndarray, metric: Metric, f_xi: np.ndarray, f_eta: np.ndarray
) -> np.ndarray:
    """Dicke in Umfangsrichtung, LA20 Gl. (25).

        t_theta = t_n * sqrt( 1 + r^2 [ alpha f_xi^2 + 2 beta f_xi f_eta
                                        + gamma f_eta^2 ] )

    Die Metrikgroessen sind die **inversen** nach LA20 Gl. (17)-(19). Mit
    Zangenehs direkter Metrik waere zusaetzlich durch J^2 zu teilen und das
    Vorzeichen von beta umzukehren -- siehe Konventionsregister in
    :mod:`inverse_design.mesh`.

    Anschauung: der Faktor ist die Streckung von der Flaechennormalen in die
    Umfangsrichtung. Bei ungewoelbter Mittelflaeche (f = const) ist er eins.
    """
    quad = (
        metric.alpha * f_xi**2
        + 2.0 * metric.beta * f_xi * f_eta
        + metric.gamma * f_eta**2
    )
    if np.any(quad < -1e-12):
        raise ValueError("Metrik nicht positiv definit -- Gitter pruefen")
    return t_n * np.sqrt(1.0 + r**2 * np.maximum(quad, 0.0))


def blockage_factor(
    t_theta: np.ndarray,
    r: np.ndarray,
    n_blades: int,
    minimum: float = 0.20,
    blade_region: np.ndarray | None = None,
) -> np.ndarray:
    """Blockagefaktor, LA20 Gl. (4).

        Bf = 1 - (t_theta / r) * (B / 2 pi)

    Er beschreibt die Beschleunigung der mittleren Stroemung durch die
    Schaufeldicke. Unterschreitet er im Schaufelbereich die Grenze, ist die
    Auslegung nicht durchfuehrbar -- zu dicke Schaufeln, zu viele davon, oder
    zu starke Schraegung. Die Grenze 0,20 ist aus der Referenzimplementierung
    uebernommen.
    """
    if n_blades < 1:
        raise ValueError("Schaufelzahl muss positiv sein")
    bf = 1.0 - (t_theta / r) * (n_blades / (2.0 * np.pi))
    bereich = bf if blade_region is None else bf[blade_region]
    if bereich.size and float(np.min(bereich)) < minimum:
        raise BlockageError(
            f"Blockage {float(np.min(bereich)):.3f} unter Grenze {minimum:.2f}: "
            "Dicke, Schaufelzahl oder Vorderkantenschraegung verringern"
        )
    return bf
