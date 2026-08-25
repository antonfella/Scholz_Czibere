"""Screenshots eines OpenFOAM-Netzes (pyvista, offscreen).

    python CFD/zeige_netz.py CFD/cfmesh
    python CFD/zeige_netz.py CFD/snappy

Legt die Bilder in <fall>/bilder ab. Das Netz liegt in Metern.
"""

import os
import sys

import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True

GROESSE = (1800, 1200)
Z_VK, Z_HK = 2.707, 3.306          # Schaufel, Solverkonvention
Z_MITTE = 0.5 * (Z_VK + Z_HK)


def lade(fall):
    marke = os.path.join(fall, "fall.foam")
    open(marke, "w").close()
    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[0])
    leser.enable_all_patch_arrays()
    return leser.read()


def bild(akteure, ziel, kamera, titel, zoom=None):
    pl = pv.Plotter(off_screen=True, window_size=GROESSE)
    pl.set_background("white")
    for netz, farbe, kanten in akteure:
        if netz is None or netz.n_cells == 0:
            continue
        pl.add_mesh(netz, color=farbe, show_edges=kanten,
                    edge_color="#2c3e50", line_width=1, smooth_shading=False)
    pl.add_text(titel, font_size=13, color="black")
    if kamera == "iso":
        pl.camera_position = "iso"
        pl.camera.azimuth = 30
        pl.camera.elevation = 20
    elif kamera == "achse":
        pl.view_xy()
    elif kamera == "seite":
        pl.view_xz()
    if zoom is not None:
        pl.camera.parallel_projection = True
        pl.camera.focal_point = (zoom[0], zoom[1], zoom[2])
        pl.camera.parallel_scale = zoom[3]
    pl.add_axes()
    pl.screenshot(str(ziel))
    pl.close()
    print(f"  {os.path.basename(ziel)}")


def main():
    fall = sys.argv[1] if len(sys.argv) > 1 else "CFD/cfmesh"
    daten = lade(fall)
    intern = daten["internalMesh"]
    raender = daten["boundary"] if "boundary" in daten.keys() else None
    ordner = os.path.join(fall, "bilder")
    os.makedirs(ordner, exist_ok=True)

    print(f"{fall}: {intern.n_cells:,} Zellen")

    def patch(n):
        return raender[n] if raender is not None and n in raender.keys() else None

    bild([(patch("blade"), "#c0392b", True), (patch("hub"), "#95a5a6", True)],
         os.path.join(ordner, "netz_waende.png"), "iso",
         "Oberflaechennetz Schaufel und Nabe")

    scheibe = intern.slice(normal=(0, 0, 1), origin=(0, 0, Z_MITTE))
    bild([(scheibe, "#ecf0f1", True)],
         os.path.join(ordner, "netz_schnitt_z.png"), "achse",
         f"Schnitt z = {Z_MITTE:.3f} m (Schaufelmitte)")

    # Ausschnitt an der Hinterkante: dort sitzen die 90-Grad-Ecken und die Lagen
    sch = intern.slice(normal=(0, 0, 1), origin=(0, 0, Z_HK - 0.03))
    m = np.array(sch.center)
    bild([(sch, "#ecf0f1", True)],
         os.path.join(ordner, "netz_hk_zoom.png"), "achse",
         f"Hinterkantennaehe, z = {Z_HK - 0.03:.3f} m, Ausschnitt",
         zoom=(m[0], m[1], Z_HK - 0.03, 0.12))

    mer = intern.slice(normal=(0, 1, 0), origin=(0, 0, 0))
    bild([(mer, "#ecf0f1", True)],
         os.path.join(ordner, "netz_meridian.png"), "seite",
         "Schnitt y = 0: Lagen an Nabe und Kranz")

    bild([(patch("per1"), "#28b463", True), (patch("per2"), "#f39c12", True),
          (patch("blade"), "#c0392b", False)],
         os.path.join(ordner, "netz_periodisch.png"), "iso",
         "periodische Raender (cyclicAMI) und Schaufel")

    print(f"Bilder in {os.path.abspath(ordner)}")


if __name__ == "__main__":
    main()
