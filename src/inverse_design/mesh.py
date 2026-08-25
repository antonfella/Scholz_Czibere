"""Schicht 1 -- Gitter und Metrik.

Struktur nach `Referenz/ARCHITEKTUR.md`. Das Metrik-Objekt ist **unveraenderlich**
und wird von den Operatoren, beiden Loesern und dem Charakteristikenverfahren
gemeinsam genutzt.

Konventionsregister
-------------------
Verbindlich ist die **inverse Metrik** nach Leguizamon & Avellan 2020,
Gl. (16)-(21) -- also Ableitungen der rechnerischen nach den physikalischen
Koordinaten:

    alpha = (dXi/dr)^2 + (dXi/dz)^2                         Gl. (17)
    beta  = (dXi/dr)(dEta/dr) + (dXi/dz)(dEta/dz)           Gl. (18)
    gamma = (dEta/dr)^2 + (dEta/dz)^2                       Gl. (19)
    J     = (dXi/dr)(dEta/dz) - (dXi/dz)(dEta/dr)           Gl. (16)
    tau   = Laplace(Xi)                                     Gl. (20)
    sigma = Laplace(Eta)                                    Gl. (21)

Zangenehs **direkte** Metrik (z_xi, r_eta, ...) wird nirgends verwendet. Sie
unterscheidet sich um den Faktor J^2, beta zusaetzlich im Vorzeichen, und
Zangenehs J ist die negative Jacobi-Determinante. Termweises Mischen der beiden
Quellen erzeugt Vorzeichenfehler in Misch- und Konvektionsterm -- siehe
`Referenz/GLEICHUNGSABGLEICH.md`, Ergebnis 6.1 und 7.1.

Hinweis zu tau und sigma: die Definitionen (20)/(21) sind ueber die Kettenregel
genau der Laplace-Operator, angewandt auf die Koordinaten selbst. Das liefert
den analytischen Test in Schicht 1.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .fd import d1

__all__ = ["Metric", "Mesh", "build_metric"]


@dataclass(frozen=True)
class Metric:
    """Metrikgroessen eines Gitters. Unveraenderlich."""

    dxi_dr: np.ndarray
    dxi_dz: np.ndarray
    deta_dr: np.ndarray
    deta_dz: np.ndarray
    alpha: np.ndarray
    beta: np.ndarray
    gamma: np.ndarray
    jacobian: np.ndarray
    tau: np.ndarray
    sigma: np.ndarray

    def laplacian(self, f: np.ndarray, xi: np.ndarray, eta: np.ndarray) -> np.ndarray:
        """Laplace-Operator in krummlinigen Koordinaten, LA20 Gl. (31).

            Laplace(f) = alpha f_xixi + 2 beta f_xieta + gamma f_etaeta
                         + tau f_xi + sigma f_eta

        Die Konvektionskoeffizienten sind hier tau und sigma, **nicht** die
        Groessen mue_schlange und nue_schlange aus Gl. (32)/(33): letztere
        enthalten zusaetzlich den Term (1/r) dXi/dr, der aus dem
        zylindersymmetrischen Anteil des Laplace-Operators stammt und erst in
        der Feldgleichung fuer Phi auftritt, nicht im reinen Flaechen-Laplace.
        """
        from .fd import d2

        f_xi = d1(f, xi, axis=0)
        f_eta = d1(f, eta, axis=1)
        f_xixi = d2(f, xi, axis=0)
        f_etaeta = d2(f, eta, axis=1)
        f_xieta = d1(f_xi, eta, axis=1)
        return (
            self.alpha * f_xixi
            + 2.0 * self.beta * f_xieta
            + self.gamma * f_etaeta
            + self.tau * f_xi
            + self.sigma * f_eta
        )


@dataclass(frozen=True)
class Mesh:
    """Strukturiertes Meridiangitter mit zugehoeriger Metrik."""

    r: np.ndarray
    z: np.ndarray
    xi: np.ndarray
    eta: np.ndarray
    metric: Metric

    @property
    def shape(self) -> tuple[int, int]:
        return self.r.shape


def build_metric(
    r: np.ndarray, z: np.ndarray, xi: np.ndarray, eta: np.ndarray
) -> Metric:
    """Metrik aus den Knotenkoordinaten.

    Parameter
    ---------
    r, z : (nXi, nEta) Felder der physikalischen Koordinaten
    xi, eta : eindimensionale Koordinatenvektoren, streng monoton

    Der Weg ist bewusst zweistufig: erst die **direkten** Ableitungen
    r_xi, r_eta, z_xi, z_eta durch finite Differenzen, dann analytische
    Inversion der 2x2-Matrix. Direkte Differenzen von Xi nach r waeren auf einem
    krummen Gitter gar nicht bildbar.
    """
    r = np.asarray(r, dtype=float)
    z = np.asarray(z, dtype=float)
    xi = np.asarray(xi, dtype=float)
    eta = np.asarray(eta, dtype=float)

    if r.shape != z.shape:
        raise ValueError("r und z muessen dieselbe Form haben")
    if r.shape != (xi.size, eta.size):
        raise ValueError(
            f"Feldform {r.shape} passt nicht zu (nXi, nEta) = ({xi.size}, {eta.size})"
        )

    r_xi = d1(r, xi, axis=0)
    r_eta = d1(r, eta, axis=1)
    z_xi = d1(z, xi, axis=0)
    z_eta = d1(z, eta, axis=1)

    det = r_xi * z_eta - r_eta * z_xi
    if np.any(np.abs(det) < 1e-14 * (np.abs(r_xi * z_eta) + np.abs(r_eta * z_xi) + 1e-30)):
        raise ValueError("Gitter entartet: Jacobi-Determinante verschwindet")

    dxi_dr = z_eta / det
    dxi_dz = -r_eta / det
    deta_dr = -z_xi / det
    deta_dz = r_xi / det

    alpha = dxi_dr**2 + dxi_dz**2
    beta = dxi_dr * deta_dr + dxi_dz * deta_dz
    gamma = deta_dr**2 + deta_dz**2
    jacobian = dxi_dr * deta_dz - dxi_dz * deta_dr

    # tau = Laplace(Xi), sigma = Laplace(Eta), LA20 Gl. (20)/(21).
    # Kettenregel: d/dr = dXi/dr d/dXi + dEta/dr d/dEta, analog fuer z.
    tau = (
        dxi_dr * d1(dxi_dr, xi, axis=0)
        + deta_dr * d1(dxi_dr, eta, axis=1)
        + dxi_dz * d1(dxi_dz, xi, axis=0)
        + deta_dz * d1(dxi_dz, eta, axis=1)
    )
    sigma = (
        dxi_dr * d1(deta_dr, xi, axis=0)
        + deta_dr * d1(deta_dr, eta, axis=1)
        + dxi_dz * d1(deta_dz, xi, axis=0)
        + deta_dz * d1(deta_dz, eta, axis=1)
    )

    return Metric(
        dxi_dr=dxi_dr,
        dxi_dz=dxi_dz,
        deta_dr=deta_dr,
        deta_dz=deta_dz,
        alpha=alpha,
        beta=beta,
        gamma=gamma,
        jacobian=jacobian,
        tau=tau,
        sigma=sigma,
    )
