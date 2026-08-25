"""Ergebnisbilder eines Laufs (pyvista, offscreen).

    python CFD/zeige_ergebnis.py CFD/lauf

r*c_theta = x*U_y - y*U_x  ist die Pruefgroesse; Sollwert hinter der
Hinterkante ist 0, am Eintritt +2,2399 m2/s.
"""

import os
import sys

import numpy as np
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foam_hilfen import u_absolut  # noqa: E402

pv.OFF_SCREEN = True
GROESSE = (1700, 1150)
Z_VK, Z_HK = 2.707, 3.306
Z_MESS = 3.336
RCU = 2.2399


def swirl(m):
    p = m.points
    U, _ = u_absolut(m.point_data, p)
    m.point_data["U_abs"] = U
    m.point_data["rCtheta"] = p[:, 0] * U[:, 1] - p[:, 1] * U[:, 0]
    r = np.hypot(p[:, 0], p[:, 1])
    m.point_data["c_theta"] = m.point_data["rCtheta"] / np.maximum(r, 1e-9)
    m.point_data["H_tot"] = (m.point_data["p"] + 0.5 * np.einsum("ij,ij->i", U, U)) / 9.81
    return m


def bild(netz, feld, grenzen, ziel, titel, karte="coolwarm", kamera="achse"):
    pl = pv.Plotter(off_screen=True, window_size=GROESSE)
    pl.set_background("white")
    pl.add_mesh(netz, scalars=feld, clim=grenzen, cmap=karte,
                scalar_bar_args=dict(title=feld, color="black", n_labels=5))
    pl.add_text(titel, font_size=12, color="black")
    if kamera == "achse":
        pl.view_xy()
    elif kamera == "iso":
        pl.camera_position = "iso"
        pl.camera.azimuth = 30
        pl.camera.elevation = 20
    pl.add_axes()
    pl.screenshot(str(ziel))
    pl.close()
    print(f"  {os.path.basename(ziel)}")


def main():
    fall = sys.argv[1] if len(sys.argv) > 1 else "CFD/lauf"
    marke = os.path.join(fall, "fall.foam")
    open(marke, "w").close()
    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[-1])
    leser.enable_all_patch_arrays()
    d = leser.read()
    intern = d["internalMesh"].cell_data_to_point_data()
    ordner = os.path.join(fall, "bilder")
    os.makedirs(ordner, exist_ok=True)
    print(f"{fall}, Zeit {leser.time_values[-1]:.0f}, {intern.n_cells:,} Zellen")

    for z0, name in ((2.30, "vor_vk"), (Z_MESS, "hinter_hk")):
        s = swirl(intern.slice(normal=(0, 0, 1), origin=(0, 0, z0)))
        bild(s, "rCtheta", (-RCU, RCU), os.path.join(ordner, f"drall_{name}.png"),
             f"r*c_theta bei z = {z0:.3f} m   (Soll: {'+2,2399' if z0 < Z_VK else '0'})")

    # Meridianschnitt: Totaldruckhoehe
    mer = swirl(intern.slice(normal=(0, 1, 0), origin=(0, 0, 0)))
    bild(mer, "H_tot", (0.0, 14.0), os.path.join(ordner, "totalhoehe_meridian.png"),
         "Totaldruckhoehe H = (p + c^2/2)/g  [m], Schnitt y = 0", "viridis", "seite"
         if False else "iso")

    # Schaufeldruck
    if "boundary" in d.keys() and "blade" in d["boundary"].keys():
        b = d["boundary"]["blade"].cell_data_to_point_data()
        b.point_data["p_Pa"] = 1000.0 * b.point_data["p"]
        bild(b, "p_Pa", (-60000, 20000), os.path.join(ordner, "schaufeldruck.png"),
             "statischer Druck auf der Schaufel [Pa]", "coolwarm", "iso")

    print(f"Bilder in {os.path.abspath(ordner)}")


if __name__ == "__main__":
    main()
