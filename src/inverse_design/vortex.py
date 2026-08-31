"""Schicht 4c -- freie Wirbelstaerke, Stufe A: konvektierte Zustroem-Wirbelstaerke.

Modellerweiterung nach `Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`,
Abschnitt 10 (hergeleitet und dreifach konsistenzgeprueft am 29.08.2026).
Spannweitig veraenderliche Arbeit verlangt spannweitig veraenderlichen
Eintrittsdrall s_in = r*c_theta,ein; dessen Gradient ist die verschmierte
freie Wirbelstaerke der Zustroemung. Die mittlere Stroemung traegt dann
ueberall den konvektierten Anteil (Gl. 10.2/10.3):

    im Blatt und stromab:  omega_theta = -r * dI/dpsi = r * omega * s_in'(psi)
    stromauf:              omega_theta = s_in(psi) * s_in'(psi) / r

mit der Rothalpie I(psi) = H_0 - omega*s_in(psi) (H stromauf gleichfoermig,
Leitgitter verlust- und arbeitsfrei; W.grad(I) = 0 traegt I(psi) durch den
Laeufer). Der Schichtterm der gebundenen Wirbelstaerke bleibt unveraendert
und wirkt nur im Blattbereich.

Dieses Modul liefert die drei Bausteine der Verdrahtung:

* :class:`ConvectedSwirl` -- s_in(psi) samt Ableitung aus Stuetzpaaren an
  der Vorderkante (formtreue PCHIP-Interpolation, kein Ueberschwingen);
* :func:`convected_vorticity` -- das omega_theta-Feld fuer
  ``solve_mean_flow(extra_vorticity=...)`` am aktuellen psi-Feld
  (die psi-Abhaengigkeit macht die Gleichung schwach nichtlinear; sie wird
  als Fixpunkt in der ohnehin vorhandenen aeusseren Iteration mitgefuehrt);
* :func:`fully_developed_psi` -- das voll ausgebildete Ein-/Auslaufprofil
  der Gl. (10.3) als 1D-Randwertproblem (Codestelle 4 der Bestandssichtung:
  bei rotationsbehafteter Zustroemung ist das Psi-Randprofil selbst Teil
  des Modells, nicht mehr "gleichfoermige Normalgeschwindigkeit").

Freiwirbel-Grenzfall (Abnahme K1): bei konstantem s_in ist s_in' exakt null,
alle Terme dieses Moduls verschwinden und das Randprofil erfuellt
psi'' - psi'/r = 0, also psi ~ r^2 -- identisch zum bisherigen Profil aus
gleichfoermiger Normalgeschwindigkeit.

Unabhaengig bestaetigt (30.08.2026): der konvektierte Term ist die
Theta-Komponente von (grad I x grad tau) der Secondary-Flow-Approximation
nach Zangeneh 1996 (J. Turbomach. 118(2), 385-393, Gl. 6/A9;
Herleitungsdokument Abschn. 13.2) -- mit W.grad(tau) = 1 und
axialsymmetrischem tau folgt (grad I x grad tau).e_theta = -r*I'(psi).

Unabhaengige Referenzen fuer die Abnahmen: K2
`Referenz/_wirbel/bragg_hawthorne.py`, K3 `Referenz/_wirbel/aktuator_kanal.py`
(jeweils anderes Gitter, anderer Aufbau, geschlossene bzw. halbanalytische
Anker).
"""

from __future__ import annotations

from typing import Callable

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve_banded

__all__ = [
    "ConvectedSwirl",
    "convected_vorticity",
    "fully_developed_psi",
    "quintic_step",
]


def quintic_step(x: np.ndarray) -> np.ndarray:
    """Glatte Stufe 6x^5 - 15x^4 + 10x^3: Werte 0..1, Steigung 0 an beiden Enden.

    Die Nullsteigung an den Raendern ist die **Randabflachung**
    d(r*c_theta)/dn = 0 an Nabe und Kranz, die die Wandanalyse der
    Modellerweiterung verlangt (Y91 Gl. (4.4); Abnahmekriterium K6). Ein
    Drallprofil ohne diese Abflachung legt eine Wirbelschicht in die Wand.
    """
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    return x**3 * (10.0 + x * (-15.0 + 6.0 * x))


class ConvectedSwirl:
    """Eintrittsdrall als Funktion der Stromfunktion, s_in(psi).

    Aufgebaut aus Stuetzpaaren ``(psi, s)`` entlang der Vorderkantenlinie des
    aktuellen Iterationsstands -- dort ist der Drall die Entwurfsvorgabe, und
    stromauf wird er entlang der Stromlinien konvektiert. Interpoliert wird
    formtreu (PCHIP, monoton-erhaltend, kein Ueberschwingen); ausserhalb des
    Stuetzbereichs wird konstant fortgesetzt (Steigung null), damit
    Rundungsauslaeufer des psi-Felds keine erfundene Wirbelstaerke erzeugen.
    """

    def __init__(self, psi_nodes: np.ndarray, s_nodes: np.ndarray):
        psi_nodes = np.asarray(psi_nodes, dtype=float)
        s_nodes = np.asarray(s_nodes, dtype=float)
        if psi_nodes.ndim != 1 or psi_nodes.shape != s_nodes.shape:
            raise ValueError("psi- und s-Stuetzstellen muessen 1D und gleich lang sein")
        d = np.diff(psi_nodes)
        if np.any(d <= 0.0):
            # Kein stiller Begrenzer: ein nicht monotones psi entlang der
            # Vorderkante ist ein Loeserbefund, keine Interpolationsfrage.
            raise ValueError(
                "psi entlang der Vorderkante ist nicht streng monoton -- "
                f"kleinster Zuwachs {float(d.min()):.3e}"
            )
        self._lo = float(psi_nodes[0])
        self._hi = float(psi_nodes[-1])
        self._s = PchipInterpolator(psi_nodes, s_nodes, extrapolate=False)
        self._ds = self._s.derivative()

    def __call__(self, psi: np.ndarray) -> np.ndarray:
        p = np.clip(np.asarray(psi, dtype=float), self._lo, self._hi)
        return self._s(p)

    def d(self, psi: np.ndarray) -> np.ndarray:
        """ds_in/dpsi; ausserhalb des Stuetzbereichs null (konstante Fortsetzung)."""
        p = np.asarray(psi, dtype=float)
        inner = (p >= self._lo) & (p <= self._hi)
        out = np.zeros_like(p, dtype=float)
        out[inner] = self._ds(p[inner])
        return out


def convected_vorticity(
    r: np.ndarray,
    psi: np.ndarray,
    swirl_in: ConvectedSwirl,
    omega: float,
    upstream: np.ndarray,
) -> np.ndarray:
    """omega_theta-Feld des konvektierten Anteils, Gl. (10.2)/(10.3).

    ``upstream`` markiert das Gebiet vor der Vorderkante (dort gilt die
    Bragg-Hawthorne-Form mit H' = 0, also s*s'/r); im Blattbereich und
    stromab gilt einheitlich -r*I'(psi) = r*omega*s_in'(psi) -- im Blatt,
    weil die Rothalpie I(psi) durch den Laeufer konvektiert wird
    (W.grad(I) = 0), stromab, weil dort s = 0 und H'(psi) = I'(psi)
    (Stetigkeit an VK und HK: Abschn. 10.4, ohne Zusatzbedingung).

    Beim Freiwirbel (s_in' = 0) ist das Feld **exakt** null (K1).
    """
    ds = swirl_in.d(psi)
    feld = r * float(omega) * ds
    feld = np.where(upstream, swirl_in(psi) * ds / r, feld)
    return feld


def fully_developed_psi(
    r_line: np.ndarray,
    rhs: Callable[[np.ndarray, np.ndarray], np.ndarray],
    psi_b: float,
    psi_a: float = 0.0,
    n_grid: int = 401,
    max_iter: int = 60,
    tol: float = 1e-12,
) -> np.ndarray:
    """Voll ausgebildetes Psi-Profil: psi'' - psi'/r = rhs(r, psi) (Gl. 10.3).

    Newton-Loesung des 1D-Randwertproblems auf einem inneren gleichfoermigen
    r-Gitter, anschliessend auf die Radien ``r_line`` der Randlinie
    interpoliert. ``rhs`` ist r^2*H'(psi) - s(psi)*s'(psi); die psi-Ableitung
    wird numerisch gebildet (zentraler Differenzenquotient), damit die
    Aufrufer keine zweiten Ableitungen bereitstellen muessen.

    Zustroemung Stufe A:  rhs = -s_in(psi) * s_in'(psi)          (H' = 0)
    Abstroemung Stufe A:  rhs = -r^2 * omega * s_in'(psi)        (s = 0)

    Die 1D-Form gilt auf **radialen** Randlinien (Axialmaschine); bei
    geneigter Randlinie ist sie die Naeherung "voll ausgebildet im lokalen
    Radius". Verlangt wird nur, dass die Radien monoton wachsen.
    """
    r_line = np.asarray(r_line, dtype=float)
    if r_line.ndim != 1 or r_line.size < 3:
        raise ValueError("Randlinie braucht mindestens drei Radien")
    if np.any(np.diff(r_line) <= 0.0):
        raise ValueError("Radien der Randlinie muessen streng monoton wachsen")

    n = max(int(n_grid), 4 * r_line.size + 1)
    r = np.linspace(float(r_line[0]), float(r_line[-1]), n)
    h = float(r[1] - r[0])

    skala = max(abs(psi_a), abs(psi_b), 1e-30)
    d_psi = 1e-6 * skala
    ziel = tol * max(1.0, skala / h**2)

    def newton(psi, lam):
        """Gedaempfter Newton fuer die mit ``lam`` skalierte rechte Seite.

        Die Daempfung (Schritt halbieren, bis das Residuum faellt) ist
        noetig, weil s_in'(psi) ausserhalb des Stuetzbereichs auf null
        geklemmt ist -- an dieser Knickstelle kann der volle Schritt bei
        starker Scherung zyklisch werden.
        """
        def residuum(p):
            d2 = (p[:-2] - 2.0 * p[1:-1] + p[2:]) / h**2
            d1 = (p[2:] - p[:-2]) / (2.0 * h)
            return d2 - d1 / r[1:-1] - lam * rhs(r[1:-1], p[1:-1])

        f = residuum(psi)
        norm = float(np.max(np.abs(f)))
        for _ in range(max_iter):
            if norm < ziel:
                return psi
            drhs = lam * (rhs(r[1:-1], psi[1:-1] + d_psi)
                          - rhs(r[1:-1], psi[1:-1] - d_psi)) / (2.0 * d_psi)
            unter = 1.0 / h**2 + 1.0 / (2.0 * h * r[1:-1])
            haupt = -2.0 / h**2 - drhs
            ober = 1.0 / h**2 - 1.0 / (2.0 * h * r[1:-1])

            baender = np.zeros((3, n - 2))
            baender[0, 1:] = ober[:-1]
            baender[1, :] = haupt
            baender[2, :-1] = unter[1:]
            delta = solve_banded((1, 1), baender, -f)

            schritt = 1.0
            for _ in range(40):
                kandidat = psi.copy()
                kandidat[1:-1] += schritt * delta
                f_neu = residuum(kandidat)
                norm_neu = float(np.max(np.abs(f_neu)))
                if norm_neu < norm:
                    break
                schritt *= 0.5
            else:
                raise RuntimeError(
                    f"Randprofil-Newton: kein fallender Schritt bei "
                    f"lam={lam:.3f}, Residuum {norm:.2e}"
                )
            psi, f, norm = kandidat, f_neu, norm_neu
        raise RuntimeError(
            f"Randprofil-Newton nicht konvergiert bei lam={lam:.3f}, "
            f"Residuum {norm:.2e}"
        )

    psi0 = psi_a + (psi_b - psi_a) * (r - r[0]) / (r[-1] - r[0])
    try:
        psi = newton(psi0, 1.0)
    except RuntimeError:
        # Kontinuation: die Scherstaerke schrittweise hochfahren und jeweils
        # von der letzten konvergierten Loesung starten. Scheitert auch das,
        # ist die Ursache in aller Regel physikalisch: das voll ausgebildete
        # Profil erreicht Rueckstroemung (c_z durch null), die Vorgabe ist
        # fuer Variante (a) zu scharf.
        psi = psi0
        for lam in np.linspace(0.125, 1.0, 8):
            try:
                psi = newton(psi, float(lam))
            except RuntimeError as fehler:
                raise RuntimeError(
                    f"Voll ausgebildetes Randprofil existiert bis "
                    f"lam={lam - 0.125:.3f} der vorgegebenen Scherung, dann "
                    f"nicht mehr ({fehler}). Das deutet auf Rueckstroemung "
                    f"im voll ausgebildeten Profil hin -- die spannweitige "
                    f"Arbeitsvariation ist fuer die Stufe-A-Abstroemung "
                    f"(gleichfoermig drallfreier Austritt) zu stark."
                ) from fehler

    return np.interp(r_line, r, psi)
