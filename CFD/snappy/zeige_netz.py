"""Screenshots des OpenFOAM-Netzes (pyvista, offscreen).

    python CFD/snappy/zeige_netz.py

Liest constant/polyMesh ueber den VTK-OpenFOAM-Leser und legt PNGs in `bilder/`
ab. Das Netz liegt nach `transformPoints` in **Metern**.
"""

import os
import sys

import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True

HIER = os.path.dirname(os.path.abspath(__file__))
BILDER = os.path.join(HIER, "bilder")
GROESSE = (1800, 1200)

# Schaufel: z von 2,702 bis 3,310 m; Nabe r = 0,378, Kranz r = 0,840 m
Z_VK, Z_HK = 2.702, 3.310
Z_MITTE = 0.5 * (Z_VK + Z_HK)


def lade():
    marke = os.path.join(HIER, "fall.foam")
    open(marke, "w").close()
    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[0])
    leser.enable_all_patch_arrays()
    return leser.read()


def bild(akteure, ziel, kamera, titel, parallel=None, fokus=None):
    pl = pv.Plotter(off_screen=True, window_size=GROESSE)
    pl.set_background("white")
    for netz, farbe, kanten, breite in akteure:
        if netz is None or netz.n_cells == 0:
            continue
        pl.add_mesh(netz, color=farbe, show_edges=kanten,
                    edge_color="#2c3e50", line_width=breite,
                    smooth_shading=False)
    pl.add_text(titel, font_size=13, color="black")
    if kamera == "iso":
        pl.camera_position = "iso"
        pl.camera.azimuth = 30
        pl.camera.elevation = 20
    elif kamera == "achse":
        pl.view_xy()
    elif kamera == "seite":
        pl.view_xz()
    if fokus is not None:
        pl.camera.parallel_projection = True
        pl.camera.focal_point = fokus
        pos = list(fokus)
        pos[2] = fokus[2] + 1.0 if kamera == "achse" else fokus[2]
        pl.camera.parallel_scale = parallel
    pl.add_axes()
    pl.screenshot(str(ziel))
    pl.close()
    print(f"  {os.path.basename(ziel)}")


def main():
    os.makedirs(BILDER, exist_ok=True)
    print("lese Netz ...")
    daten = lade()
    intern = daten["internalMesh"]
    print(f"  {intern.n_cells:,} Zellen, {intern.n_points:,} Knoten")
    print(f"  Huellquader {np.round(intern.bounds, 4)}")

    raender = daten["boundary"] if "boundary" in daten.keys() else None
    def patch(name):
        if raender is None:
            return None
        return raender[name] if name in raender.keys() else None

    for n in (raender.keys() if raender is not None else []):
        print(f"  Patch {n:10s} {raender[n].n_cells:8d} Flaechen")

    print("rendere ...")
    # 1. Waende raeumlich
    bild([(patch("blade"), "#c0392b", True, 1),
          (patch("hub"), "#95a5a6", True, 1)],
         os.path.join(BILDER, "netz_waende.png"), "iso",
         "MHN-1680: Oberflaechennetz Schaufel und Nabe")

    # 2. Blatt-zu-Blatt-Schnitt quer zur Achse, mitten in der Schaufel
    scheibe = intern.slice(normal=(0, 0, 1), origin=(0, 0, Z_MITTE))
    bild([(scheibe, "#ecf0f1", True, 1)],
         os.path.join(BILDER, "netz_schnitt_z.png"), "achse",
         f"Schnitt z = {Z_MITTE:.3f} m (Schaufelmitte)")

    # 3. Vorderkante und Hinterkante vergroessert
    for z0, name, titel in ((Z_VK + 0.02, "vk", "Vorderkante"),
                            (Z_HK - 0.02, "hk", "Hinterkante")):
        sch = intern.slice(normal=(0, 0, 1), origin=(0, 0, z0))
        mitte = np.array(sch.center)
        bild([(sch, "#ecf0f1", True, 1)],
             os.path.join(BILDER, f"netz_{name}.png"), "achse",
             f"{titel}, z = {z0:.3f} m", parallel=0.25,
             fokus=(mitte[0], mitte[1], z0))

    # 4. Meridianschnitt: Ebene durch die Achse -> Grenzschichtlagen an
    #    Nabe und Kranz
    mer = intern.slice(normal=(0, 1, 0), origin=(0, 0, 0))
    bild([(mer, "#ecf0f1", True, 1)],
         os.path.join(BILDER, "netz_meridian.png"), "seite",
         "Meridianschnitt (Ebene y = 0): Lagen an Nabe und Kranz")

    # 5. periodische Flaechen
    bild([(patch("per1"), "#28b463", True, 1),
          (patch("per2"), "#f39c12", True, 1),
          (patch("blade"), "#c0392b", False, 1)],
         os.path.join(BILDER, "netz_periodisch.png"), "iso",
         "periodische Raender (cyclicAMI) und Schaufel")

    print(f"Bilder in {BILDER}")


if __name__ == "__main__":
    main()
