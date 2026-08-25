"""Schicht 2 -- Belastungsparametrisierung.

Dreisegment-Form nach Zangeneh, Goto und Harada 1999
(`Literatur/72_ZangenehGotoHarada_1999_...pdf`), vier Parameter je Stromlinie:

    N_C    Knickpunkt vorn   (normierte Meridiankoordinate)
    N_D    Knickpunkt hinten
    SLOPE  Steigung des linearen Mittelsegments
    DRVT   Belastung an der Vorderkante

Aufbau: vorderes Segment Parabel, Mittelsegment linear, hinteres Segment
Parabel. Die Uebergaenge sind **C1-stetig** konstruiert; an der Hinterkante geht
die Belastung auf null (Kutta-Bedingung). DRVT = 0 bedeutet zusaetzlich
stossfreie Zustroemung.

Angegebene Wertebereiche -- **ausdruecklich nur fuer Pumpen** belegt, fuer
Turbinen sind keine publiziert: SLOPE = 30 Grad, N_C = 0,2...0,3,
N_D = 0,7...0,8.

Zwei Festlegungen gegenueber der Referenzimplementierung
--------------------------------------------------------
1. **Die Normierung erfolgt je Spannweitenstation auf eine vorgegebene
   Arbeit.** Physikalisch gefordert ist, dass Delta(r*c_theta) an jeder Station
   den dort vorgesehenen Wert trifft. Fuer konstante Arbeit ist das an allen
   Stationen derselbe Wert; die Erweiterung auf spannweitig veraenderliche
   Arbeit ist damit bereits vorgesehen und braucht keinen Umbau.

2. **Die spannweitige Ueberblendung hat an Nabe und Kranz Nullsteigung.**
   Die Referenz interpoliert linear; damit ist d(r*c_theta)/dn an den
   Berandungen ungleich null, sobald sich die Verlaeufe an Nabe und Kranz
   unterscheiden. Genau das erzeugt die Endwand-Singularitaet: die
   wandtangentiale Komponente der gebundenen Wirbelstaerke verschwindet nicht,
   und die induzierte Geschwindigkeit wird unendlich
   (`Referenz/GLEICHUNGSABGLEICH.md`, Ergebnis 8). Voreinstellung ist deshalb
   eine glatte Ueberblendung mit verschwindender Randsteigung; ``"linear"``
   bleibt fuer den Vergleich mit der Referenz waehlbar.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

__all__ = ["LoadingParameters", "SpanwiseLoading", "blend_weight"]

Blend = Literal["smooth", "linear"]


@dataclass(frozen=True)
class LoadingParameters:
    """Vier Parameter der Dreisegment-Belastung einer Stromlinie."""

    n_c: float = 0.25
    n_d: float = 0.75
    slope: float = 0.0
    drvt: float = 0.0

    def __post_init__(self) -> None:
        if not 0.0 < self.n_c < self.n_d < 1.0:
            raise ValueError(
                f"0 < N_C < N_D < 1 verletzt: N_C={self.n_c}, N_D={self.n_d}"
            )

    def shape(self, mhat: np.ndarray) -> np.ndarray:
        """Unnormierte Belastungsform ueber der Meridiankoordinate mhat in [0, 1].

        Der Wert am vorderen Knickpunkt ist auf 1 gesetzt; der Betrag wird erst
        durch die Normierung festgelegt. Die Form ist damit skaleninvariant und
        die Parameter sind reine Formhebel.
        """
        m = np.asarray(mhat, dtype=float)
        if np.any(m < -1e-12) or np.any(m > 1.0 + 1e-12):
            raise ValueError("mhat muss in [0, 1] liegen")
        m = np.clip(m, 0.0, 1.0)

        n_c, n_d, s, drvt = self.n_c, self.n_d, self.slope, self.drvt
        lam_d = 1.0 + s * (n_d - n_c)

        # vordere Parabel: Wert 1 und Steigung s bei N_C, Wert DRVT bei 0
        a_fore = (drvt - 1.0 + s * n_c) / n_c**2
        # hintere Parabel: Wert lam_d und Steigung s bei N_D, Wert 0 bei 1
        a_aft = -(lam_d + s * (1.0 - n_d)) / (1.0 - n_d) ** 2

        out = np.empty_like(m)
        fore = m < n_c
        mid = (m >= n_c) & (m <= n_d)
        aft = m > n_d
        out[fore] = 1.0 + s * (m[fore] - n_c) + a_fore * (m[fore] - n_c) ** 2
        out[mid] = 1.0 + s * (m[mid] - n_c)
        out[aft] = lam_d + s * (m[aft] - n_d) + a_aft * (m[aft] - n_d) ** 2
        return out


def blend_weight(span: np.ndarray, mode: Blend = "smooth") -> np.ndarray:
    """Ueberblendungsgewicht von Nabe (span=0) nach Kranz (span=1).

    ``"smooth"``  glatte Hermite-Stufe 3s^2 - 2s^3: Wert 0 und 1 an den Raendern,
                  **Ableitung dort null**. Erfuellt die Endwandbedingung.
    ``"linear"``  lineare Ueberblendung wie in der Referenzimplementierung;
                  verletzt die Endwandbedingung, nur zum Vergleich.
    """
    s = np.clip(np.asarray(span, dtype=float), 0.0, 1.0)
    if mode == "smooth":
        return s * s * (3.0 - 2.0 * s)
    if mode == "linear":
        return s
    raise ValueError(f"unbekannte Ueberblendung: {mode}")


@dataclass(frozen=True)
class SpanwiseLoading:
    """Belastung ueber Meridian und Spannweite.

    Vorgegeben werden die Parametersaetze an Nabe und Kranz, **wahlweise
    zusaetzlich an einer Mittelstation**; dazwischen wird ueberblendet.

    Warum eine dritte Station
    -------------------------
    Mit nur zwei Stationen ist die Ueberblendung eine Konvexkombination: der
    Mittelschnitt liegt immer *zwischen* den beiden Raendern. Eine
    spannweitige Verteilung mit einem **Hoecker** -- Umschlingung steigt von der
    Nabe an, erreicht ein Maximum bei etwa einem Drittel der Spannweite und
    faellt dann zur Spitze -- ist damit strukturell nicht darstellbar, egal wie
    die Randparameter gewaehlt werden.

    Genau das ist an der bestehenden MHN-Schaufel aufgefallen: Nabe und Spitze
    lassen sich auf gut ein Grad treffen, in der Mitte fehlen 5 bis 7 Grad
    Umschlingung, und die Anpassung laeuft in die Parametergrenzen. Drei
    Stationen sind auch die gaengige Praxis (Yang 2019; Water 2023).
    """

    hub: LoadingParameters
    shroud: LoadingParameters
    blend: Blend = "smooth"
    mid: LoadingParameters | None = None
    mid_span: float = 0.5

    def __post_init__(self) -> None:
        if not 0.0 < self.mid_span < 1.0:
            raise ValueError(f"mid_span muss in (0, 1) liegen: {self.mid_span}")

    def _weights(self, span: np.ndarray):
        """Gewichte der Stationen. Summe eins, Randsteigung null.

        Grundlage ist die glatte Stufe u(s); die Interpolation zwischen den
        Stationen erfolgt **in u**, nicht in s. Da du/ds an beiden Waenden
        verschwindet, verschwindet damit auch die Steigung der gesamten
        Verteilung dort -- die Endwandbedingung bleibt erhalten
        (`Referenz/GLEICHUNGSABGLEICH.md`, Ergebnis 8).
        """
        u = blend_weight(span, self.blend)
        if self.mid is None:
            return 1.0 - u, None, u
        um = float(blend_weight(np.array(self.mid_span), self.blend))
        if not 1e-6 < um < 1 - 1e-6:
            raise ValueError("Mittelstation zu nah am Rand")
        # Lagrange zweiten Grades durch u = 0, um, 1 -- Summe identisch eins
        w_h = (u - um) * (u - 1.0) / (um * 1.0)
        w_m = u * (u - 1.0) / (um * (um - 1.0))
        w_s = u * (u - um) / (1.0 * (1.0 - um))
        return w_h, w_m, w_s

    def shape(self, mhat: np.ndarray, span: np.ndarray) -> np.ndarray:
        """Unnormierte Form auf dem Gitter (mhat, span).

        Beide Argumente muessen broadcast-vertraeglich sein; ueblich ist
        mhat mit Form (nXi, nEta) und span mit Form (nEta,) oder (nXi, nEta).
        """
        w_h, w_m, w_s = self._weights(span)
        out = w_h * self.hub.shape(mhat) + w_s * self.shroud.shape(mhat)
        if self.mid is not None:
            out = out + w_m * self.mid.shape(mhat)
        return out

    def normalized(
        self,
        mhat: np.ndarray,
        span: np.ndarray,
        target: np.ndarray | float,
        axis: int = 0,
    ) -> np.ndarray:
        """Auf die vorgegebene Arbeit je Spannweitenstation skaliert.

        Es wird so skaliert, dass das Integral ueber mhat entlang ``axis`` an
        **jeder** Spannweitenstation gleich ``target`` ist. Fuer konstante Arbeit
        ist ``target`` ein Skalar, bei spannweitig veraenderlicher Arbeit ein
        Feld ueber die Spannweite.

        Damit ist die Euler-Konsistenz **strukturell** erfuellt und keine
        Assertion noetig -- der Nutzer gibt die Form vor, nie den Betrag
        (Fallstrick 4.3 in `Referenz/PHASE0_Referenzimplementierung.md`).
        """
        lam = self.shape(mhat, span)
        m = np.broadcast_to(np.asarray(mhat, dtype=float), lam.shape)
        integral = np.trapezoid(lam, m, axis=axis)
        if np.any(np.abs(integral) < 1e-14):
            raise ValueError("Belastungsintegral verschwindet -- Parameter pruefen")
        scale = np.asarray(target, dtype=float) / integral
        return lam * np.expand_dims(scale, axis=axis)
