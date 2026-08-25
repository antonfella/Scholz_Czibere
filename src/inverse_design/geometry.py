"""Schicht 7 -- Schaufelgeometrie und Ausgabe.

Aus der Mittelflaeche entsteht die Schaufel durch tangentiale Verschiebung um
die halbe Tangentialdicke:

    theta_Druckseite = f - (t_theta / r) / 2
    theta_Saugseite  = f + (t_theta / r) / 2

Beide Seiten liegen damit auf **demselben** (r, z)-Gitter und unterscheiden sich
nur in theta. Das ist bereits die Struktur, die die bestehende `.rtzt`-Kette
erwartet.

Warum nicht ueber das Punktnetz der Referenzimplementierung
------------------------------------------------------------
Deren Ausgabe spiegelt z, ohne theta gegenzuspiegeln -- die Determinante der
Abbildung wird negativ, die exportierte Schaufel wechselt also die
Haendigkeit. Dazu kommen Ausduennung auf jeden zweiten Knoten, 25 Prozent
Ueberstand ueber Nabe und Kranz und eine Grenze von 2000 Zeilen je Datei. Die
Autoren nennen den Ausgabeteil selbst ``unnecessarily cumbersome``. Uebernommen
werden deshalb nur (r, z), f, t_theta und die Schaufelgrenzen; alle vier
Probleme entfallen damit auf einen Schlag.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .fd import d1
from .mesh import Mesh

__all__ = ["BladeSurfaces", "blade_angle", "build_blade", "write_surface_points"]


@dataclass(frozen=True)
class BladeSurfaces:
    """Druck- und Saugflaeche in Zylinderkoordinaten.

    ``r`` und ``z`` gelten fuer **beide** Seiten; nur theta unterscheidet sich.
    """

    r: np.ndarray
    z: np.ndarray
    theta_pressure: np.ndarray
    theta_suction: np.ndarray
    theta_camber: np.ndarray

    @property
    def tangential_thickness(self) -> np.ndarray:
        """Zurueckgerechnete Dicke -- Gegenprobe zur Konstruktion."""
        return self.r * (self.theta_suction - self.theta_pressure)

    def cartesian(self, side: str = "pressure") -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Kartesische Koordinaten einer Seite.

        Es wird **nicht** gespiegelt: x = r cos(theta), y = r sin(theta), z = z.
        Die Haendigkeit des Rechtssystems bleibt damit erhalten.
        """
        theta = {
            "pressure": self.theta_pressure,
            "suction": self.theta_suction,
            "camber": self.theta_camber,
        }[side]
        return self.r * np.cos(theta), self.r * np.sin(theta), self.z


def blade_angle(mesh: Mesh, f: np.ndarray) -> np.ndarray:
    """Schaufelwinkel beta = arctan(r df/dm) in Grad.

    m ist die Bogenlaenge in der Meridianebene. beta ist der Winkel zwischen der
    Tangente an die Mittelflaeche und der Meridianprojektion der
    Durchstroemrichtung -- die Groesse, die ein direktes Entwurfsverfahren
    vorgeben wuerde und die dieses Verfahren als Ergebnis liefert.
    """
    dr = d1(mesh.r, mesh.xi, axis=0)
    dz = d1(mesh.z, mesh.xi, axis=0)
    dm = np.hypot(dr, dz)
    df = d1(f, mesh.xi, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        steigung = np.where(dm > 0, mesh.r * df / np.where(dm > 0, dm, 1.0), 0.0)
    return np.degrees(np.arctan(steigung))


def build_blade(
    mesh: Mesh,
    f: np.ndarray,
    tangential_thickness_field: np.ndarray,
    le_index: int,
    te_index: int,
    n_blades: int | None = None,
) -> BladeSurfaces:
    """Schaufelflaechen aus Mittelflaeche und Tangentialdicke.

    ``n_blades`` ist optional; wird es angegeben, wird geprueft, dass sich
    benachbarte Schaufeln nicht durchdringen -- die Dicke in Umfangsrichtung
    muss kleiner bleiben als die Teilung 2 pi r / B. Das ist dieselbe Aussage
    wie ``Bf > 0``, hier aber geometrisch formuliert.
    """
    blatt = slice(le_index, te_index + 1)
    r = mesh.r[blatt]
    z = mesh.z[blatt]
    fc = f[blatt]
    t_theta = tangential_thickness_field[blatt]

    if np.any(t_theta < 0.0):
        raise ValueError("negative Tangentialdicke")
    if n_blades is not None:
        teilung = 2.0 * np.pi * r / n_blades
        if np.any(t_theta >= teilung):
            ort = int(np.argmax(t_theta / teilung))
            raise ValueError(
                f"Schaufeln durchdringen sich: Dicke erreicht "
                f"{float(np.max(t_theta / teilung)):.2f} der Teilung (Knoten {ort})"
            )

    halb = 0.5 * t_theta / r
    return BladeSurfaces(
        r=r,
        z=z,
        theta_pressure=fc - halb,
        theta_suction=fc + halb,
        theta_camber=fc,
    )


def write_surface_points(
    blade: BladeSurfaces, path: str | Path, *, side: str = "both"
) -> Path:
    """Punktwolke der Schaufelflaechen schreiben.

    Format, bewusst neutral und selbsterklaerend: eine Kopfzeile mit den
    Feldnamen, danach je Punkt ``flaeche i j r theta z x y``. Damit lassen sich
    sowohl die `.rtzt`-Kette bedienen als auch CAD- und CFD-Werkzeuge, ohne dass
    eine Zeilenzahlgrenze oder eine Ausduennung noetig waere.

    **Hinweis:** Der eigentliche `.rtzt`-Schreiber ist hier bewusst nicht
    enthalten -- die Formatbeschreibung liegt nicht in diesem Repositorium
    (sie steckt in `blade2rtzt` bzw. `SchaufelMacher`). Diese Datei ist die
    vollstaendige Datenquelle dafuer; der Adapter ist ein Zehnzeiler, sobald das
    Format vorliegt.
    """
    ziel = Path(path)
    seiten = ("pressure", "suction") if side == "both" else (side,)
    n_xi, n_eta = blade.r.shape
    with ziel.open("w", encoding="utf-8") as fh:
        fh.write("# flaeche i j r theta z x y\n")
        for name in seiten:
            x, y, z = blade.cartesian(name)
            theta = {
                "pressure": blade.theta_pressure,
                "suction": blade.theta_suction,
                "camber": blade.theta_camber,
            }[name]
            for i in range(n_xi):
                for j in range(n_eta):
                    fh.write(
                        f"{name} {i} {j} {blade.r[i, j]:.9e} {theta[i, j]:.9e} "
                        f"{z[i, j]:.9e} {x[i, j]:.9e} {y[i, j]:.9e}\n"
                    )
    return ziel
