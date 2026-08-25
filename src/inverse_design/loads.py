"""Schicht 6 -- Schaufelbelastung und Drehmoment.

Die Druckdifferenz ueber die Schaufel folgt LA20 Gl. (13):

    p+ - p-  =  (2 pi / B) rho W_bl . grad(rCtheta)
             =  (2 pi / B) rho [ (Bf C_r + c_r,bl) d(rCtheta)/dr
                               + (Bf C_z + c_z,bl) d(rCtheta)/dz ]

Der Blockagefaktor steht hier **multiplikativ** bei den mittleren
Geschwindigkeiten, nicht dividierend: die Beschleunigung durch die
Schaufeldicke wirkt auf beide Schaufelseiten gleich und darf die Druckdifferenz
nicht beeinflussen. Nur so stimmt das aus der Druckdifferenz integrierte
Drehmoment mit dem aus der Drallbilanz ueberein -- und genau das ist der
schaerfste Selbsttest, den das Verfahren hergibt.

Grenze des Verfahrens, ausdruecklich
------------------------------------
Die Schaufeldruckverteilung ist nur naeherungsweise richtig: rund 12 Prozent
mittlerer Fehler gegen Navier-Stokes, kein Staupunkt wegen unendlich duenner
Schaufeln, und die symmetrische Aufteilung p+- = p_mittel +- dp/2 ist laut
Referenz zu grob. **Sigma wird daraus nicht abgeleitet** (Thema C3 des
Fahrplans). Das Drehmoment ist dagegen belastbar, weil sich die Fehler beim
Integrieren weitgehend aufheben -- die Referenz misst dort 3 Prozent.
"""

from __future__ import annotations

import numpy as np

from .fd import d1
from .mesh import Mesh

__all__ = [
    "physical_periodic_velocity",
    "pressure_difference",
    "torque_from_pressure",
    "torque_from_euler",
]


def physical_periodic_velocity(
    mesh: Mesh, c_xi: np.ndarray, c_eta: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Kontravariante Komponenten in physikalische umrechnen.

        c_r = dr/dXi * c_xi + dr/dEta * c_eta
        c_z = dz/dXi * c_xi + dz/dEta * c_eta

    Die Verwechslung der beiden Sorten ist die haeufigste stille Fehlerquelle
    dieser Verfahrensfamilie; die Umrechnung steht deshalb an genau einer Stelle.
    """
    r_xi = d1(mesh.r, mesh.xi, axis=0)
    r_eta = d1(mesh.r, mesh.eta, axis=1)
    z_xi = d1(mesh.z, mesh.xi, axis=0)
    z_eta = d1(mesh.z, mesh.eta, axis=1)
    return r_xi * c_xi + r_eta * c_eta, z_xi * c_xi + z_eta * c_eta


def _gradient_rz(mesh: Mesh, field: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Physikalischer Gradient aus den krummlinigen Ableitungen."""
    m = mesh.metric
    f_xi = d1(field, mesh.xi, axis=0)
    f_eta = d1(field, mesh.eta, axis=1)
    return (
        m.dxi_dr * f_xi + m.deta_dr * f_eta,
        m.dxi_dz * f_xi + m.deta_dz * f_eta,
    )


def pressure_difference(
    mesh: Mesh,
    swirl: np.ndarray,
    c_r_mean: np.ndarray,
    c_z_mean: np.ndarray,
    c_r_bl: np.ndarray,
    c_z_bl: np.ndarray,
    blockage: np.ndarray,
    n_blades: int,
    density: float,
    blade_region: np.ndarray | None = None,
) -> np.ndarray:
    """Druckdifferenz ueber die Schaufel, LA20 Gl. (13). Einheit Pa."""
    ds_dr, ds_dz = _gradient_rz(mesh, swirl)
    dp = (
        2.0
        * np.pi
        / n_blades
        * density
        * ((blockage * c_r_mean + c_r_bl) * ds_dr + (blockage * c_z_mean + c_z_bl) * ds_dz)
    )
    if blade_region is not None:
        dp = np.where(blade_region, dp, 0.0)
    return dp


def torque_from_pressure(
    mesh: Mesh, dp: np.ndarray, n_blades: int, le_index: int, te_index: int
) -> float:
    """Drehmoment aller Schaufeln durch Integration der Druckdifferenz.

    Ueber jedes Gitterviereck im Schaufelgebiet wird die Meridianprojektion der
    Flaeche gebildet; sie ist zugleich die Projektionsflaeche der Kraft in
    Umfangsrichtung. Multipliziert mit dem Radius und aufsummiert ergibt sich
    das Moment einer Schaufel, mal Schaufelzahl das gesamte.

    Vorzeichen, hergeleitet
    -----------------------
    Auf der Seite +theta drueckt das Fluid mit p+ in Richtung -theta, auf der
    Seite -theta mit p- in Richtung +theta. Die Kraft **auf die Schaufel** in
    +theta ist damit (p- - p+) dA = -dp dA, und das Moment

        T = - Integral dp * r * dA_meridional .

    Bei einer Turbine faellt r*c_theta stromab, also ist dp < 0 und T > 0 -- das
    Laufrad nimmt Moment auf. Ohne das Minuszeichen stimmt der Betrag, aber das
    Vorzeichen widerspricht der Drallbilanz.
    """
    gesamt = 0.0
    for i in range(le_index, te_index):
        for j in range(mesh.shape[1] - 1):
            r_ecken = np.array(
                [mesh.r[i, j], mesh.r[i, j + 1], mesh.r[i + 1, j + 1], mesh.r[i + 1, j]]
            )
            z_ecken = np.array(
                [mesh.z[i, j], mesh.z[i, j + 1], mesh.z[i + 1, j + 1], mesh.z[i + 1, j]]
            )
            flaeche = 0.5 * abs(
                np.dot(r_ecken, np.roll(z_ecken, -1)) - np.dot(z_ecken, np.roll(r_ecken, -1))
            )
            mittel_dp = 0.25 * (
                dp[i, j] + dp[i, j + 1] + dp[i + 1, j + 1] + dp[i + 1, j]
            )
            gesamt += mittel_dp * flaeche * float(np.mean(r_ecken))
    return float(-gesamt * n_blades)


def torque_from_euler(
    density: float, discharge: float, swirl_in: float, swirl_out: float
) -> float:
    """Drehmoment aus der Drallbilanz -- die Eulersche Turbinengleichung.

        T = rho Q [ (r c_theta)_ein - (r c_theta)_aus ]

    Voellig unabhaengig von der Druckverteilung. Die Uebereinstimmung beider
    Wege ist der schaerfste Selbsttest des Verfahrens.
    """
    return float(density * discharge * (swirl_in - swirl_out))
