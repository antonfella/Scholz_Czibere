"""Schicht 4a -- Loeser fuer die umfangsgemittelte Stroemung.

Geloest wird LA20 Gl. (22) fuer die Stokes'sche Stromfunktion Psi:

    alpha Psi_xixi + 2 beta Psi_xieta + gamma Psi_etaeta + mue Psi_xi + nue Psi_eta
        = - r Bf J [ (rCtheta)_xi f_eta - (rCtheta)_eta f_xi ]

Randbedingungen: Nabe Psi = 0, Kranz Psi = Q / 2 pi; an Ein- und Austritt wird
das Psi-Profil aus der vorgegebenen Normalgeschwindigkeit integriert. Letzteres
ist die maschinenklassenunabhaengige Form -- gefordert ist nur eine vorgegebene
Normalkomponente, bei Francis ueber eine Zylinderflaeche, bei einer
Axialmaschine ueber einen Kreisring.

Offener Pruefpunkt
------------------
Der **Blockagefaktor auf der rechten Seite** ist die einzige verbliebene
Sachdifferenz zwischen Zangeneh 1991 und Leguizamon & Avellan 2020: Z91 Gl. (46)
fuehrt ihn dort nicht, LA20 Gl. (22) schon (`Referenz/GLEICHUNGSABGLEICH.md`,
Ergebnis 6.3). Er ist ueber ``blockage_on_rhs`` umschaltbar, damit die Frage am
Orakel entschieden werden kann statt durch Annahme. Voreinstellung ist LA20.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse.linalg as spla

from .fd import d1
from .mesh import Mesh
from .operators import BoundaryCondition, Boundaries, assemble, mean_flow_coefficients

__all__ = ["MeanFlow", "solve_mean_flow"]


@dataclass(frozen=True)
class MeanFlow:
    """Ergebnis der umfangsgemittelten Rechnung.

    ``c_r`` und ``c_z`` sind **physikalisch** (m/s); ``c_xi`` und ``c_eta`` sind
    **kontravariant**, also auf Xi und Eta bezogen (LA20 Gl. 28/29). Nur die
    kontravarianten gehen in die Mittelflaechengleichung ein -- dort werden sie
    mit den ebenfalls kontravarianten periodischen Anteilen addiert.
    """

    psi: np.ndarray
    c_r: np.ndarray
    c_z: np.ndarray
    c_xi: np.ndarray
    c_eta: np.ndarray

    def meridional_flux(self, mesh: Mesh, blockage: np.ndarray, index: int) -> float:
        """Volumenstrom durch die Iso-Xi-Linie ``index``.

        Integriert wird 2 pi r Bf (C . n) ueber die Bogenlaenge der Linie. Bei
        divergenzfreiem Feld muss das Ergebnis unabhaengig von ``index`` sein --
        das ist der Massenbilanztest.

        Die Einheitsnormale entsteht durch Drehung des Tangentenvektors (dr, dz)
        um +90 Grad zu (-dz, dr); bei von der Nabe zum Kranz laufendem Eta zeigt
        sie damit in Durchstroemrichtung.
        """
        r = mesh.r[index]
        z = mesh.z[index]
        t_r = np.gradient(r)
        t_z = np.gradient(z)
        laenge = np.hypot(t_r, t_z)
        if np.any(laenge <= 0.0):
            raise ValueError("entartete Randlinie")
        n_r, n_z = -t_z / laenge, t_r / laenge
        s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(r), np.diff(z)))])
        integrand = r * blockage[index] * (self.c_r[index] * n_r + self.c_z[index] * n_z)
        return float(2.0 * np.pi * np.trapezoid(integrand, s))


def _velocities(mesh: Mesh, psi: np.ndarray, blockage: np.ndarray):
    """Geschwindigkeiten aus Psi, LA20 Gl. (26)-(29)."""
    m = mesh.metric
    psi_xi = d1(psi, mesh.xi, axis=0)
    psi_eta = d1(psi, mesh.eta, axis=1)
    faktor = 1.0 / (mesh.r * blockage)
    c_r = -faktor * (psi_xi * m.dxi_dz + psi_eta * m.deta_dz)
    c_z = faktor * (psi_xi * m.dxi_dr + psi_eta * m.deta_dr)
    # kontravariant, LA20 Gl. (28)/(29)
    c_xi = -m.jacobian * faktor * psi_eta
    c_eta = m.jacobian * faktor * psi_xi
    return c_r, c_z, c_xi, c_eta


def _boundary_psi(mesh: Mesh, blockage: np.ndarray, discharge: float, index: int) -> np.ndarray:
    """Psi-Profil auf einer Xi-Randlinie aus gleichfoermiger Normalgeschwindigkeit.

    Es gilt dPsi = r Bf C_n ds entlang der Randlinie. Bei gleichfoermigem C_n
    folgt das Profil allein aus der Geometrie, und die Normierung auf
    Q / 2 pi macht den Absolutwert von C_n entbehrlich.
    """
    r = mesh.r[index]
    z = mesh.z[index]
    w = r * blockage[index]
    ds = np.hypot(np.diff(r), np.diff(z))
    # Kumulatives **Trapez**, nicht Riemann-Summe: eine Riemann-Summe ist nur
    # erster Ordnung genau und begrenzt damit die Genauigkeit der gesamten
    # Loesung, weil das Randprofil als Dirichlet-Wert eingeht.
    beitrag = 0.5 * (w[1:] + w[:-1]) * ds
    gewicht = np.concatenate([[0.0], np.cumsum(beitrag)])
    if gewicht[-1] <= 0.0:
        raise ValueError("Randlinie entartet")
    return discharge / (2.0 * np.pi) * gewicht / gewicht[-1]


def solve_mean_flow(
    mesh: Mesh,
    swirl: np.ndarray,
    wrap_angle: np.ndarray,
    blockage: np.ndarray,
    discharge: float,
    *,
    blockage_on_rhs: bool = True,
    extra_vorticity: np.ndarray | None = None,
    sheet_region: np.ndarray | None = None,
    psi_inlet: np.ndarray | None = None,
    psi_outlet: np.ndarray | None = None,
) -> MeanFlow:
    """Umfangsgemittelte Stroemung loesen.

    Parameter
    ---------
    swirl : r*c_theta auf dem Gitter
    wrap_angle : Umschlingungswinkel f auf dem Gitter
    blockage : Blockagefaktor Bf
    discharge : Volumenstrom Q
    blockage_on_rhs : ob Bf in den Quellterm eingeht -- siehe Modulkopf.

    Erweiterung freie Wirbelstaerke (HERLEITUNG_FREIE_WIRBELSTAERKE.md,
    Abschn. 10; alle vier Parameter voreingestellt auf das bisherige
    Verhalten -- der Freiwirbelpfad bleibt bitidentisch):

    extra_vorticity : zusaetzliche axialsymmetrische Umfangswirbelstaerke
        omega_theta (physikalisch, 1/s) -- der konvektierte Anteil
        -r*dI/dpsi im Schaufelbereich bzw. die Bragg-Hawthorne-Form
        s*s'(psi)/r - r*H'(psi) ausserhalb. Geht wie der Schichtterm mit
        -r*Bf in die rechte Seite ein.
    sheet_region : Maske, wo der Schichtterm (gebundene Wirbelstaerke)
        wirkt. ``None`` heisst ueberall -- beim Freiwirbel ist er
        ausserhalb des Blattes ohnehin null. Bei konvektiertem Drall
        s = s(psi) wuerde der Schichtterm ausserhalb mit dem dort nur
        fortgesetzten f Phantomquellen bilden (Codestelle 1) -- die Maske
        schaltet ihn dort ab.
    psi_inlet, psi_outlet : Dirichlet-Profile fuer Ein- und Austritt
        (Laenge n_eta). ``None`` heisst wie bisher gleichfoermige
        Normalgeschwindigkeit -- bei rotationsbehafteter Zustroemung ist
        stattdessen das voll ausgebildete Profil der Referenzgleichung
        vorzugeben (`Referenz/_wirbel/bragg_hawthorne.py`).
    """
    m = mesh.metric
    r = mesh.r

    ln_inv_bf = np.log(1.0 / blockage)
    ln_xi = d1(ln_inv_bf, mesh.xi, axis=0)
    ln_eta = d1(ln_inv_bf, mesh.eta, axis=1)
    mu, nu = mean_flow_coefficients(m, r, ln_xi, ln_eta)

    swirl_xi = d1(swirl, mesh.xi, axis=0)
    swirl_eta = d1(swirl, mesh.eta, axis=1)
    f_xi = d1(wrap_angle, mesh.xi, axis=0)
    f_eta = d1(wrap_angle, mesh.eta, axis=1)

    bf_rhs = blockage if blockage_on_rhs else 1.0
    vorfaktor = -r * m.jacobian * bf_rhs
    rhs = vorfaktor * (swirl_xi * f_eta - swirl_eta * f_xi)
    if sheet_region is not None:
        rhs = np.where(sheet_region, rhs, 0.0)
    if extra_vorticity is not None:
        # physikalische Wirbelstaerke: ohne Jacobi-Faktor, denn der steckt
        # oben nur in der Umrechnung der krummlinigen Klammer auf
        # (s_r f_z - s_z f_r) = omega_theta der Schichten.
        rhs = rhs - r * bf_rhs * extra_vorticity

    bc = Boundaries(
        xi_min=BoundaryCondition(
            "dirichlet",
            _boundary_psi(mesh, blockage, discharge, 0)
            if psi_inlet is None else np.asarray(psi_inlet, dtype=float)),
        xi_max=BoundaryCondition(
            "dirichlet",
            _boundary_psi(mesh, blockage, discharge, -1)
            if psi_outlet is None else np.asarray(psi_outlet, dtype=float)),
        eta_min=BoundaryCondition("dirichlet", 0.0),
        eta_max=BoundaryCondition("dirichlet", discharge / (2.0 * np.pi)),
    )
    a, b = assemble(m, mesh.xi, mesh.eta, mu, nu, 0.0, bc, rhs)
    psi = spla.spsolve(a.tocsc(), b).reshape(r.shape)

    c_r, c_z, c_xi, c_eta = _velocities(mesh, psi, blockage)
    return MeanFlow(psi=psi, c_r=c_r, c_z=c_z, c_xi=c_xi, c_eta=c_eta)
