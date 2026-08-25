"""Schicht 3 -- Assemblierer fuer den elliptischen Operator.

Zentrale Entwurfsentscheidung aus `Referenz/ARCHITEKTUR.md`: mittlere und
periodische Stroemung haben **dieselbe Operatorstruktur** und unterscheiden sich
nur in drei Dingen -- den Konvektionskoeffizienten, dem Absolutglied und den
Randbedingungen. Deshalb **ein** Assemblierer, zwei Koeffizientensaetze, zwei
Randbedingungssaetze.

Der allgemeine Operator lautet

    L u = alpha u_xixi + 2 beta u_xieta + gamma u_etaeta + P u_xi + Q u_eta + R u

mit ortsabhaengigen Feldern P, Q, R. Die beiden Anwendungsfaelle:

    mittlere Stroemung   P = mue,      Q = nue,      R = 0
                         (LA20 Gl. 22/23/24, Stokes-Operator)
    periodischer Anteil  P = mue_schl, Q = nue_schl, R = -(n B / r)^2
                         (LA20 Gl. 30/32/33, Laplace-Operator)

**Die Koeffizientensaetze werden getrennt hergeleitet und getrennt gespeichert.**
Es gibt bewusst keine Funktion, die das eine aus dem anderen berechnet: der
1/r-Term traegt bei mue ein Minus, bei mue_schlange ein Plus, weil die mittlere
Stroemung dem Stokes'schen Stromfunktionsoperator folgt und der periodische
Anteil dem gewoehnlichen Laplace-Operator (`Referenz/GLEICHUNGSABGLEICH.md`,
Ergebnis 2; Fallstrick 4.1).

Knotenordnung: zeilenweise nach Xi, d. h. Index k = i * nEta + j.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
import scipy.sparse as sp

from .fd import d1_matrix, d2_matrix
from .mesh import Metric

__all__ = [
    "BoundaryCondition",
    "Boundaries",
    "assemble",
    "mean_flow_coefficients",
    "periodic_coefficients",
]

Side = Literal["xi_min", "xi_max", "eta_min", "eta_max"]


@dataclass(frozen=True)
class BoundaryCondition:
    """Randbedingung auf einer Gitterseite.

    kind
        ``"dirichlet"``  -- u = value
        ``"coordinate"`` -- du/dXi bzw. du/dEta = value (Koordinatenrichtung)
        ``"conormal"``   -- konormale Ableitung = value; das ist die
                            **flusslose** Bedingung auf einer Berandung, also
                            die richtige Form fuer dPhi/dn = 0 an Nabe und
                            Kranz. Fuer eine Eta-Seite lautet sie
                            beta u_xi + gamma u_eta = value, fuer eine Xi-Seite
                            alpha u_xi + beta u_eta = value.
    value
        Skalar oder Feld entlang der Seite.
    """

    kind: Literal["dirichlet", "coordinate", "conormal"]
    value: float | np.ndarray = 0.0


@dataclass(frozen=True)
class Boundaries:
    xi_min: BoundaryCondition
    xi_max: BoundaryCondition
    eta_min: BoundaryCondition
    eta_max: BoundaryCondition

    def items(self):
        return (
            ("xi_min", self.xi_min),
            ("xi_max", self.xi_max),
            ("eta_min", self.eta_min),
            ("eta_max", self.eta_max),
        )


def mean_flow_coefficients(
    metric: Metric, r: np.ndarray, ln_inv_bf_xi: np.ndarray, ln_inv_bf_eta: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """mue und nue der mittleren Stroemung, LA20 Gl. (23)/(24).

        mue = alpha d/dXi ln(1/Bf) + beta d/dEta ln(1/Bf) - (1/r) dXi/dr + tau
        nue = gamma d/dEta ln(1/Bf) + beta d/dXi ln(1/Bf) - (1/r) dEta/dr + sigma

    Das **Minus** vor dem 1/r-Term stammt aus dem Stokes'schen
    Stromfunktionsoperator (LA20 Gl. 3: ... - (1/r) dPsi/dr ...).
    """
    mu = (
        metric.alpha * ln_inv_bf_xi
        + metric.beta * ln_inv_bf_eta
        - metric.dxi_dr / r
        + metric.tau
    )
    nu = (
        metric.gamma * ln_inv_bf_eta
        + metric.beta * ln_inv_bf_xi
        - metric.deta_dr / r
        + metric.sigma
    )
    return mu, nu


def periodic_coefficients(
    metric: Metric, r: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """mue_schlange und nue_schlange des periodischen Anteils, LA20 Gl. (32)/(33).

        mue_schlange = (1/r) dXi/dr  + tau
        nue_schlange = (1/r) dEta/dr + sigma

    Das **Plus** vor dem 1/r-Term stammt aus dem gewoehnlichen Laplace-Operator
    in Zylinderkoordinaten (LA20 Gl. 11: ... + (1/r) dPhi/dr ...). Keine
    Blockage-Terme -- der periodische Anteil sieht die Dicke nicht.
    """
    return metric.dxi_dr / r + metric.tau, metric.deta_dr / r + metric.sigma


def assemble(
    metric: Metric,
    xi: np.ndarray,
    eta: np.ndarray,
    p: np.ndarray,
    q: np.ndarray,
    r_coeff: np.ndarray | float,
    boundaries: Boundaries,
    rhs: np.ndarray,
) -> tuple[sp.csr_matrix, np.ndarray]:
    """System aufbauen: A u = b.

    Parameter
    ---------
    p, q : Konvektionskoeffizienten (mue/nue oder mue_schlange/nue_schlange)
    r_coeff : Absolutglied; 0 fuer die mittlere Stroemung,
        -(n B / r)^2 fuer die n-te Harmonische
    rhs : rechte Seite im Inneren, Form (nXi, nEta)

    Rueckgabe
    ---------
    (A, b) mit A in CSR-Form.
    """
    n_xi, n_eta = metric.alpha.shape
    n = n_xi * n_eta

    d1_xi, d2_xi = d1_matrix(xi), d2_matrix(xi)
    d1_eta, d2_eta = d1_matrix(eta), d2_matrix(eta)
    i_xi = sp.identity(n_xi, format="csr")
    i_eta = sp.identity(n_eta, format="csr")

    def diag(field) -> sp.dia_matrix:
        arr = np.broadcast_to(np.asarray(field, dtype=float), (n_xi, n_eta))
        return sp.diags(arr.ravel(order="C"))

    op_xixi = sp.kron(d2_xi, i_eta, format="csr")
    op_etaeta = sp.kron(i_xi, d2_eta, format="csr")
    op_xieta = sp.kron(d1_xi, d1_eta, format="csr")
    op_xi = sp.kron(d1_xi, i_eta, format="csr")
    op_eta = sp.kron(i_xi, d1_eta, format="csr")

    a = (
        diag(metric.alpha) @ op_xixi
        + 2.0 * diag(metric.beta) @ op_xieta
        + diag(metric.gamma) @ op_etaeta
        + diag(p) @ op_xi
        + diag(q) @ op_eta
        + diag(r_coeff)
    ).tolil()

    b = np.broadcast_to(np.asarray(rhs, dtype=float), (n_xi, n_eta)).ravel(order="C").copy()

    idx = np.arange(n).reshape(n_xi, n_eta)
    for side, bc in boundaries.items():
        rows = {
            "xi_min": idx[0, :],
            "xi_max": idx[-1, :],
            "eta_min": idx[:, 0],
            "eta_max": idx[:, -1],
        }[side]
        along_eta = side.startswith("xi")
        vals = np.broadcast_to(np.asarray(bc.value, dtype=float), rows.shape)

        if bc.kind == "dirichlet":
            row_op = sp.csr_matrix(
                (np.ones(rows.size), (np.arange(rows.size), rows)), shape=(rows.size, n)
            )
        elif bc.kind == "coordinate":
            row_op = (op_xi if along_eta else op_eta)[rows, :]
        elif bc.kind == "conormal":
            if along_eta:  # Xi-Seite: alpha u_xi + beta u_eta
                row_op = (
                    diag(metric.alpha) @ op_xi + diag(metric.beta) @ op_eta
                )[rows, :]
            else:  # Eta-Seite: beta u_xi + gamma u_eta
                row_op = (
                    diag(metric.beta) @ op_xi + diag(metric.gamma) @ op_eta
                )[rows, :]
        else:  # pragma: no cover
            raise ValueError(f"unbekannte Randbedingung: {bc.kind}")

        a[rows, :] = row_op
        b[rows] = vals

    return a.tocsr(), b
