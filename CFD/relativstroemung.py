"""Relativstroemung an der Hinterkante gegen den Schaufelwinkel des Entwurfs.

    python CFD/relativstroemung.py [FALL]

Die Minderumlenkung ist die Differenz zwischen dem Winkel der RELATIVEN
Stroemung und dem Schaufelwinkel. Beide werden gegen die Meridianrichtung
gemessen, wie in `entwurf_final.py`.

    w_theta = (x*Urel_y - y*Urel_x)/r          (Umfangskomponente, relativ)
    w_m     = Urel_z                            (Zylinderstromflaechen)
    beta    = arctan(|w_theta| / w_m)

Bei SRF ist Urel die Loesungsvariable. Bei einem absoluten Feld (MRF) wird
Urel = U - omega x r gebildet.
"""

import os
import sys

import numpy as np
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foam_hilfen import OMEGA  # noqa: E402

Z_MESS = 3.336
N_BAND = 24

# Entwurf, aus entwurf_final.py: Betraege gegen die Meridianrichtung
ENTWURF = {          # r [m]: (Schaufelwinkel HK, Stroemungswinkel beta_2)
    0.378: (49.8, 49.4),
    0.493: (56.6, 56.7),
    0.609: (61.4, 62.0),
    0.724: (64.8, 65.9),
    0.840: (67.5, 68.9),
}


def relativ(daten, punkte):
    """Relativgeschwindigkeit, egal ob Urel oder U gespeichert ist."""
    if "Urel" in daten:
        return np.asarray(daten["Urel"]), "Urel (SRF)"
    U = np.asarray(daten["U"])
    fuehr = np.column_stack([-OMEGA * punkte[:, 1], OMEGA * punkte[:, 0],
                             np.zeros(punkte.shape[0])])
    return U - fuehr, "U - omega x r (MRF)"


def main():
    fall = sys.argv[1] if len(sys.argv) > 1 else "CFD/lauf_srf"
    marke = os.path.join(fall, "fall.foam")
    open(marke, "w").close()
    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[-1])
    daten = leser.read()
    intern = daten["internalMesh"]

    s = intern.slice(normal=(0, 0, 1), origin=(0, 0, Z_MESS)).cell_data_to_point_data()
    p = s.points
    W, quelle = relativ(s.point_data, p)
    r = np.hypot(p[:, 0], p[:, 1])
    w_th = (p[:, 0] * W[:, 1] - p[:, 1] * W[:, 0]) / np.maximum(r, 1e-9)
    w_m = W[:, 2]

    print(f"{fall}, Zeit {leser.time_values[-1]:.0f}, Relativfeld aus {quelle}")
    print(f"Ebene z = {Z_MESS:.3f} m (rund 30 mm hinter der Hinterkante)\n")

    kanten = np.linspace(r.min(), r.max(), N_BAND + 1)
    idx = np.clip(np.digitize(r, kanten) - 1, 0, N_BAND - 1)
    rm, beta, wm, wt = [], [], [], []
    for k in range(N_BAND):
        m = idx == k
        if m.sum() < 3:
            continue
        g = np.maximum(w_m[m], 0.0)
        if g.sum() <= 0:
            continue
        rm.append(np.average(r[m], weights=g))
        a = np.average(w_th[m], weights=g)
        b = np.average(w_m[m], weights=g)
        wt.append(a)
        wm.append(b)
        beta.append(np.degrees(np.arctan(abs(a) / max(b, 1e-9))))
    rm, beta, wm, wt = map(np.array, (rm, beta, wm, wt))

    print(f"{'r [m]':>7s} {'w_theta':>9s} {'w_m':>7s} {'beta CFD':>9s} "
          f"{'Schaufel':>9s} {'Stroem.':>8s} {'CFD-Schaufel':>13s}")
    for rs, (bs, bf) in sorted(ENTWURF.items()):
        i = int(np.argmin(np.abs(rm - rs)))
        d = beta[i] - bs
        print(f"{rm[i]:7.3f} {wt[i]:9.3f} {wm[i]:7.3f} {beta[i]:9.2f} "
              f"{bs:9.1f} {bf:8.1f} {d:+13.2f}")

    print("\nbeta CFD - Schaufelwinkel ist die Minderumlenkung.")
    print("Positiv = die Stroemung wird STAERKER umgelenkt als die Schaufel")
    print("vorgibt (im Relativsystem), negativ = Minderumlenkung im ueblichen")
    print("Sinn. Der Entwurf rechnet die Wirkung der endlichen Schaufelzahl")
    print("ueber den periodischen Anteil aus und laesst deshalb keine")
    print("empirische Zugabe zu -- die Spalte prueft genau das.")


if __name__ == "__main__":
    main()
