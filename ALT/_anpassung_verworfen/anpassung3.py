"""Anpassung mit drei Spannweitenstationen.

Der Lauf mit zwei Stationen kam nur auf 5,05 Grad und lief in die
Parametergrenzen: die bestehende Schaufel hat einen **Hoecker** in der
Umschlingung bei etwa einem Drittel der Spannweite, und eine Konvexkombination
zweier Randkurven kann den nicht abbilden.

Neun freie Groessen: N_C, N_D, SLOPE an Nabe, Mitte und Kranz. Die Grenzen fuer
N_D sind gegenueber dem ersten Lauf nach unten erweitert -- die publizierten
Bereiche gelten ausdruecklich nur fuer Pumpen, und die bestehende Turbine
verlangt eine weiter vorn liegende Belastung.
"""

import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from anpassung import F_ZIEL, LE, MESH, MHAT, SPAN, SPAN_ALT, T_N, TE, ALT  # noqa: E402
from auslegung import B, OMEGA, Q, RCU_EIN  # noqa: E402

UNTEN = np.array([0.05, 0.45, -1.5] * 3)
OBEN = np.array([0.45, 0.95, 2.5] * 3)


def entwerfen(p):
    q = np.clip(p, UNTEN, OBEN)
    load = idx.SpanwiseLoading(
        hub=idx.LoadingParameters(q[0], q[1], q[2]),
        mid=idx.LoadingParameters(q[3], q[4], q[5]),
        shroud=idx.LoadingParameters(q[6], q[7], q[8]),
    )
    ext = load.normalized(MHAT, SPAN, RCU_EIN, axis=0)
    ext[:LE] = 0.0
    ext[TE + 1:] = 0.0
    swirl = idx.swirl_from_extraction(ext, MHAT, RCU_EIN, axis=0)
    return idx.run_design(MESH, swirl, T_N, np.zeros(MESH.shape[1]), B, OMEGA, Q,
                          le_index=LE, te_index=TE, n_harmonics=2,
                          max_iterations=40, tol_f_deg=0.05)


def kosten(p):
    p = np.asarray(p, float)
    strafe = float(np.sum(100 * np.maximum(0, UNTEN - p) ** 2
                          + 100 * np.maximum(0, p - OBEN) ** 2))
    try:
        erg = entwerfen(p)
    except Exception:
        return 1e3 + strafe
    d = np.degrees(erg.f[LE:TE + 1] - F_ZIEL[LE:TE + 1])
    return float(np.sqrt(np.mean(d**2))) + strafe


if __name__ == "__main__":
    start = np.array([0.15, 0.55, 0.18,
                      0.20, 0.55, 0.35,
                      0.35, 0.60, 0.50])
    print("Anpassung mit DREI Spannweitenstationen, neun Parameter")
    print("  Startwert -> Abweichung %.3f deg\n" % kosten(start))
    t0 = time.perf_counter()
    n = {"i": 0}

    def rueck(xk):
        n["i"] += 1
        if n["i"] % 10 == 0:
            print("   Schritt %3d   Abweichung %.3f deg" % (n["i"], kosten(xk)), flush=True)

    res = minimize(kosten, start, method="Nelder-Mead", callback=rueck,
                   options=dict(maxiter=400, xatol=2e-3, fatol=2e-3, adaptive=True))
    print("\n  Ergebnis nach %.0f s, %d Auswertungen: Abweichung %.3f deg"
          % (time.perf_counter() - t0, res.nfev, res.fun))

    p = np.clip(res.x, UNTEN, OBEN)
    print("\n  BELASTUNGSVERTEILUNG DER BESTEHENDEN MASCHINE")
    print("             N_C     N_D    SLOPE")
    for k, lbl in ((0, "Nabe "), (3, "Mitte"), (6, "Kranz")):
        print("    %s   %.3f  %.3f  %+.3f" % (lbl, p[k], p[k + 1], p[k + 2]))
    an_grenze = [i for i in range(9) if abs(p[i] - UNTEN[i]) < 1e-3 or abs(p[i] - OBEN[i]) < 1e-3]
    print("    an der Grenze: %s" % (an_grenze if an_grenze else "keine"))

    erg = entwerfen(p)
    print("\n  Umschlingungswinkel an der Hinterkante:")
    print("    Spann   Entwurf   bestehend   Abweichung")
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        j = int(round(e * (MESH.shape[1] - 1)))
        fe = np.degrees(erg.f[TE, j])
        fz = np.degrees(F_ZIEL[TE, j])
        print("    %.2f   %+7.2f   %+7.2f     %+6.2f deg" % (e, fe, fz, fe - fz))
    np.save(os.path.join(os.path.dirname(__file__), "parameter_mhn.npy"), p)
