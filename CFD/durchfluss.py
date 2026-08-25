"""Volumenstrom durch die Patches, direkt aus U und den Flaechennormalen.

    python CFD/durchfluss.py [FALL]

Unabhaengig von phi und von OpenFOAMs Auswerteobjekten: Q = Summe (U . n) A
ueber die Patchflaechen. Sollwert je 60-Grad-Sektor: 12,0/6 = 2,000 m3/s.
"""

import os
import sys

import numpy as np
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foam_hilfen import u_absolut  # noqa: E402

SOLL = 12.0 / 6.0


def main():
    fall = sys.argv[1] if len(sys.argv) > 1 else "CFD/lauf"
    marke = os.path.join(fall, "fall.foam")
    open(marke, "w").close()
    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[-1])
    leser.enable_all_patch_arrays()
    daten = leser.read()
    print(f"{fall}, Zeit {leser.time_values[-1]:.0f}\n")

    raender = daten["boundary"]
    print(f"{'Patch':8s} {'Flaeche [m2]':>13s} {'Q [m3/s]':>11s} "
          f"{'c_m [m/s]':>10s}   Anteil vom Soll")
    gesamt = 0.0
    for name in raender.keys():
        p = raender[name].compute_normals(cell_normals=True, point_normals=False,
                                          consistent_normals=False)
        p = p.compute_cell_sizes(length=False, area=True, volume=False)
        a = p.cell_data["Area"]
        n = p.cell_data["Normals"]
        if "U" in p.cell_data or "Urel" in p.cell_data:
            U, _ = u_absolut(p.cell_data, p.cell_centers().points)
        else:
            pc = p.point_data_to_cell_data()
            U, _ = u_absolut(pc.cell_data, pc.cell_centers().points)
        q = float(np.sum(np.einsum("ij,ij->i", U, n) * a))
        flaeche = float(np.sum(a))
        print(f"{name:8s} {flaeche:13.6f} {q:11.4f} {q / flaeche:10.4f}"
              f"   {q / SOLL * 100:+8.2f} %" if name in ("inlet", "outlet")
              else f"{name:8s} {flaeche:13.6f} {q:11.4f} {q / flaeche:10.4f}")
        if name in ("inlet", "outlet"):
            gesamt += abs(q)

    print(f"\nSoll je Sektor: {SOLL:.4f} m3/s   (Maschine 12,0 m3/s bei 6 Schaufeln)")
    print("Vorzeichen: Normalen zeigen aus dem Gebiet heraus, der Eintritt")
    print("hat deshalb negatives Q.")


if __name__ == "__main__":
    main()
