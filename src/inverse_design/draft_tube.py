"""Axisymmetrischer Nabenkonus und gerades konisches Saugrohr.

Das Inversverfahren endet an der Schaufel. Diese kleine Geometrieklasse
beschreibt den nachgeschalteten, achsensymmetrischen CFD-Kanal, ohne ihn als
Ergebnis des reibungsfreien Entwurfs auszugeben. Sie ist absichtlich rein
geometrisch: keine Verlust- oder Wirkungsgradkorrelation wird versteckt.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = ["ConicalDraftTube"]


@dataclass(frozen=True)
class ConicalDraftTube:
    """Gerader Diffusor mit einem auf die Achse auslaufenden Nabenkonus.

    ``z_start`` liegt stromab der gesamten Schaufelhinterkante. Bis dorthin
    bleiben Naben- und Kranzradius konstant. Danach oeffnet der Kranz linear
    mit ``shroud_half_angle_deg``; die Nabe laeuft linear bis
    ``hub_apex_z`` auf die Achse. Hinter der Spitze ist der Querschnitt ein
    Kreissektor statt eines Ringsektors.
    """

    z_start: float
    z_outlet: float
    hub_radius: float
    shroud_radius: float
    shroud_half_angle_deg: float = 4.0
    hub_apex_z: float = 4.65

    @classmethod
    def from_outlet_velocity(
        cls,
        *,
        z_start: float,
        hub_radius: float,
        shroud_radius: float,
        discharge: float,
        outlet_velocity: float,
        shroud_half_angle_deg: float,
        hub_apex_z: float = 4.65,
    ) -> "ConicalDraftTube":
        """Saugrohrlaenge aus Halbwinkel und Austrittsgeschwindigkeit.

        Der Volumenstrom und die vorgegebene mittlere Geschwindigkeit liefern
        die volle Austrittsflaeche ``A = Q/c``. Gesucht wird die axiale Laenge,
        bei der Aussenkonus und linearer Nabenkonus diese Flaeche bilden.
        Hinter ``hub_apex_z`` wird der Innenradius zu null gesetzt.
        """
        if discharge <= 0.0 or outlet_velocity <= 0.0:
            raise ValueError("Volumenstrom und Austrittsgeschwindigkeit muessen positiv sein")
        if not 0.0 < shroud_half_angle_deg < 12.0:
            raise ValueError("Saugrohr-Halbwinkel muss zwischen 0 und 12 Grad liegen")
        if not hub_apex_z > z_start:
            raise ValueError("Nabenkonusspitze muss stromab des Starts liegen")
        if not 0.0 < hub_radius < shroud_radius:
            raise ValueError("Radien muessen 0 < R_Nabe < R_Kranz erfuellen")

        start_area = np.pi * (shroud_radius**2 - hub_radius**2)
        target_area = discharge / outlet_velocity
        if target_area <= start_area:
            c_start = discharge / start_area
            raise ValueError(
                "Austrittsgeschwindigkeit muss fuer einen Diffusor kleiner als "
                f"die Eintrittsgeschwindigkeit {c_start:.6g} m/s sein"
            )

        tangent = np.tan(np.radians(shroud_half_angle_deg))
        apex_length = hub_apex_z - z_start

        def area_at(length: float) -> float:
            r_outer = shroud_radius + tangent * length
            r_inner = hub_radius * max(1.0 - length / apex_length, 0.0)
            return float(np.pi * (r_outer**2 - r_inner**2))

        lo = 0.0
        hi = max(apex_length, (np.sqrt(target_area / np.pi) - shroud_radius) / tangent)
        hi = max(hi, 1e-6)
        while area_at(hi) < target_area:
            hi *= 2.0
        for _ in range(80):
            mitte = 0.5 * (lo + hi)
            if area_at(mitte) < target_area:
                lo = mitte
            else:
                hi = mitte

        return cls(
            z_start=z_start,
            z_outlet=z_start + 0.5 * (lo + hi),
            hub_radius=hub_radius,
            shroud_radius=shroud_radius,
            shroud_half_angle_deg=shroud_half_angle_deg,
            hub_apex_z=hub_apex_z,
        )

    def __post_init__(self) -> None:
        if not self.z_outlet > self.z_start:
            raise ValueError("Saugrohraustritt muss stromab des Starts liegen")
        if not self.hub_apex_z > self.z_start:
            raise ValueError("Nabenkonusspitze muss stromab des Starts liegen")
        if not 0.0 < self.hub_radius < self.shroud_radius:
            raise ValueError("Radien muessen 0 < R_Nabe < R_Kranz erfuellen")
        if not 0.0 < self.shroud_half_angle_deg < 12.0:
            raise ValueError("Saugrohr-Halbwinkel muss zwischen 0 und 12 Grad liegen")

    @staticmethod
    def _result(value: np.ndarray, scalar: bool):
        return float(value) if scalar else value

    def hub_radius_at(self, z):
        """Innenradius; hinter der Konusspitze gleich null."""
        a = np.asarray(z, dtype=float)
        scalar = a.ndim == 0
        u = np.clip((a - self.z_start) / (self.hub_apex_z - self.z_start), 0.0, 1.0)
        r = self.hub_radius * (1.0 - u)
        return self._result(r, scalar)

    def shroud_radius_at(self, z):
        """Aussenradius des geraden konischen Diffusors."""
        a = np.asarray(z, dtype=float)
        scalar = a.ndim == 0
        dz = np.clip(a - self.z_start, 0.0, self.z_outlet - self.z_start)
        r = self.shroud_radius + np.tan(np.radians(self.shroud_half_angle_deg)) * dz
        return self._result(r, scalar)

    def flow_area(self, z):
        """Voller Ring-/Kreisquerschnitt, nicht nur ein Periodensektor."""
        ri = np.asarray(self.hub_radius_at(z))
        ra = np.asarray(self.shroud_radius_at(z))
        area = np.pi * (ra * ra - ri * ri)
        return self._result(area, np.asarray(z).ndim == 0)

    @property
    def outlet_radius(self) -> float:
        return float(self.shroud_radius_at(self.z_outlet))

    @property
    def area_ratio(self) -> float:
        return float(self.flow_area(self.z_outlet) / self.flow_area(self.z_start))

    @property
    def hub_cone_half_angle_deg(self) -> float:
        return float(np.degrees(np.arctan(
            self.hub_radius / (self.hub_apex_z - self.z_start)
        )))

    def ideal_recovery_head(self, discharge: float, gravity: float = 9.81) -> float:
        """Ideale Abnahme der mittleren Geschwindigkeitshoehe in Metern."""
        if discharge <= 0.0 or gravity <= 0.0:
            raise ValueError("Volumenstrom und Erdbeschleunigung muessen positiv sein")
        c_in = discharge / self.flow_area(self.z_start)
        c_out = discharge / self.flow_area(self.z_outlet)
        return float((c_in * c_in - c_out * c_out) / (2.0 * gravity))

    def mean_velocity(self, z, discharge: float):
        """Querschnittsgemittelte axiale Geschwindigkeit ``Q/A(z)``."""
        if discharge <= 0.0:
            raise ValueError("Volumenstrom muss positiv sein")
        return discharge / self.flow_area(z)
