"""Wandzellhoehe und y+ eines OpenFOAM-Netzes abschaetzen.

    python CFD/wandaufloesung.py CFD/cfmesh
    python CFD/wandaufloesung.py CFD/snappy

Misst je Wandpatch den Abstand Flaechenmitte -> Mittelpunkt der angrenzenden
Zelle; die erste Zellhoehe ist rund das Doppelte. Daraus y+ mit der
Wandschubspannung aus der Plattenkorrelation des Entwurfspunkts.

Das ist die Groesse, die zaehlt und die in `checkMesh` NICHT auftaucht: ein
Netz ohne Grenzschichtlagen sieht dort voellig unauffaellig aus.
"""

import os
import sys

import numpy as np
import pyvista as pv

# Betriebspunkt MHN-1680: Relativgeschwindigkeit und Reibbeiwert je Radius
NU = 1.31e-6
STELLEN = {           # r [m] -> (W [m/s], Sehne [m])
    "hub": (10.43, 0.764),
    "hub_cone": (10.43, 0.764),
    "shroud": (18.86, 0.921),
    "draft_tube": (20.0, 1.058),
    "blade": (14.22, 0.816),   # Mittelschnitt als Vertreter
}


def u_tau(w, c):
    re = w * c / NU
    cf = 0.026 / re ** (1.0 / 7.0)
    return w * np.sqrt(cf / 2.0)


def main():
    fall = sys.argv[1] if len(sys.argv) > 1 else "CFD/cfmesh"
    marke = os.path.join(fall, "fall.foam")
    open(marke, "w").close()

    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[0])
    leser.disable_all_cell_arrays()
    leser.enable_all_patch_arrays()
    daten = leser.read()

    intern = daten["internalMesh"]
    zentren = intern.cell_centers().points
    from scipy.spatial import cKDTree
    baum = cKDTree(zentren)

    raender = daten["boundary"]
    print(f"{fall}:  {intern.n_cells:,} Zellen\n")
    print(f"{'Patch':12s} {'Flaechen':>9s} {'1. Zelle [mm]':>15s} "
          f"{'Median':>9s} {'y+ Median':>10s} {'y+ p95':>8s}")
    for name in raender.keys():
        p = raender[name]
        if p.n_cells == 0 or name not in STELLEN:
            continue
        mitten = p.cell_centers().points
        d, _ = baum.query(mitten)
        hoehe = 2.0 * d * 1000.0          # mm
        w, c = STELLEN[name]
        ut = u_tau(w, c)
        yp = 0.5 * hoehe * 1e-3 * ut / NU
        print(f"{name:12s} {p.n_cells:9d} {hoehe.min():7.3f}...{hoehe.max():6.2f} "
              f"{np.median(hoehe):9.3f} {np.median(yp):10.1f} "
              f"{np.percentile(yp, 95):8.1f}")

    print("\nZielbereich fuer Wandfunktionen: y+ 30...300.")
    print("Bestellt war eine erste Zellhoehe von 0,25 mm -> y+ 37...63.")


if __name__ == "__main__":
    main()
