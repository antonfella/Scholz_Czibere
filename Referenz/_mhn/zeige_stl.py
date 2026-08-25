"""Screenshots des STL-Flaechensatzes (pyvista, offscreen).

    python Referenz\\_mhn\\zeige_stl.py

Erzeugt in `_stl/`:
    ansicht_iso.png       Gesamtgebiet raeumlich
    ansicht_blatt.png     nur die Schaufel
    ansicht_periodisch.png  Schaufel zwischen den beiden periodischen Flaechen
    ansicht_meridian.png  Blick entlang der Achse (zeigt den 60-Grad-Sektor)
"""

import os
import sys

import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True

HIER = os.path.dirname(os.path.abspath(__file__))
STL = os.path.join(HIER, "_stl", "MHN1680.stl")
GROESSE = (1800, 1200)

FARBE = {
    "blade": "#c0392b",
    "hub": "#7f8c8d",
    "shroud": "#bdc3c7",
    "inlet": "#2e86c1",
    "outlet": "#8e44ad",
    "per1": "#28b463",
    "per2": "#f39c12",
}


def lade_solids(pfad):
    """ASCII-STL mit mehreren Solids -> {name: PolyData}."""
    solids, name, tris, tri = {}, None, [], []
    with open(pfad, "r", encoding="ascii") as fh:
        for zeile in fh:
            s = zeile.strip()
            if s.startswith("solid "):
                name, tris = s[6:].strip(), []
            elif s.startswith("vertex "):
                tri.append([float(v) for v in s.split()[1:4]])
                if len(tri) == 3:
                    tris.append(tri)
                    tri = []
            elif s.startswith("endsolid"):
                a = np.asarray(tris, dtype=float)
                pts = a.reshape(-1, 3)
                faces = np.hstack([np.full((a.shape[0], 1), 3),
                                   np.arange(pts.shape[0]).reshape(-1, 3)])
                solids[name] = pv.PolyData(pts, faces).clean(tolerance=1e-9)
    return solids


def bild(solids, namen, ziel, kamera, titel, kanten=False, undurchsichtig=None):
    pl = pv.Plotter(off_screen=True, window_size=GROESSE)
    pl.set_background("white")
    for n in namen:
        if n not in solids:
            continue
        op = 1.0 if (undurchsichtig is None or n in undurchsichtig) else 0.25
        pl.add_mesh(solids[n], color=FARBE.get(n, "#555555"), opacity=op,
                    show_edges=kanten, edge_color="#333333", line_width=1,
                    smooth_shading=True, label=n)
    pl.add_legend(bcolor="white", size=(0.14, 0.22))
    pl.add_text(titel, font_size=13, color="black")
    if kamera == "iso":
        pl.camera_position = "iso"
        pl.camera.azimuth = 30
        pl.camera.elevation = 20
    elif kamera == "achse":
        pl.view_xy()
    elif kamera == "seite":
        pl.view_xz()
    pl.add_axes()
    pl.screenshot(str(ziel))
    pl.close()
    print(f"  {os.path.basename(ziel)}")


def main():
    if not os.path.exists(STL):
        raise SystemExit(f"{STL} fehlt -- erst als_stl.py laufen lassen")
    print("lese STL ...")
    solids = lade_solids(STL)
    for n, p in solids.items():
        print(f"  {n:8s} {p.n_cells:7d} Dreiecke")

    ordner = os.path.dirname(STL)
    print("rendere ...")
    bild(solids, ["blade", "hub", "shroud", "inlet", "outlet", "per1", "per2"],
         os.path.join(ordner, "ansicht_iso.png"), "iso",
         "MHN-1680 Rechengebiet, 60-Grad-Sektor", undurchsichtig={"blade"})
    bild(solids, ["blade"], os.path.join(ordner, "ansicht_blatt.png"), "iso",
         "MHN-1680 Schaufel (Huellkurvenkonstruktion, runde VK, stumpfe HK)")
    bild(solids, ["blade", "per1", "per2"],
         os.path.join(ordner, "ansicht_periodisch.png"), "iso",
         "Schaufel zwischen den periodischen Flaechen (Umschlingung 65,4 > Teilung 60 Grad)",
         undurchsichtig={"blade"})
    bild(solids, ["blade", "hub", "shroud", "per1", "per2"],
         os.path.join(ordner, "ansicht_achse.png"), "achse",
         "Blick entlang der Maschinenachse", undurchsichtig={"blade"})
    print(f"Bilder in {ordner}")


if __name__ == "__main__":
    main()
