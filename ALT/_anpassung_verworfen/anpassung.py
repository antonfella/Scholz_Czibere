"""Welche Belastungsverteilung realisiert die bestehende MHN-Schaufel?

Statt r*c_theta punktweise aus der Tangentialitaetsbedingung zu invertieren --
das ist schlecht gestellt und divergiert -- werden die **Belastungsparameter**
angepasst, bis die entworfene Mittelflaeche die bestehende trifft.

Freie Groessen: N_C, N_D, SLOPE an Nabe und Kranz, also sechs Zahlen. DRVT
bleibt null (stossfreie Zustroemung). Zielfunktion ist der Effektivwert der
Abweichung im Umschlingungswinkel f ueber das ganze Schaufelgebiet.

Das Ergebnis sagt in genau den Groessen, mit denen wir kuenftig entwerfen,
welche Belastungsform die bestehende Maschine verwirklicht.
"""

import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from auslegung import B, OMEGA, Q, RCU_EIN, gitter_und_vorgaben  # noqa: E402

# Gitter und Vorgaben einmal aufbauen -- sie aendern sich waehrend der Anpassung nicht
MESH, LE, TE, MHAT, T_N, ALT, SPAN_ALT = gitter_und_vorgaben(n_blade=61, n_eta=21)
SPAN = np.broadcast_to(MESH.eta[None, :], MESH.shape)


def ziel_mittelflaeche():
    """Mittelflaeche der bestehenden Schaufel auf unserem Gitter, f = 0 an der VK.

    Vorzeichenkonvention -- wichtig
    ------------------------------
    Die `.rtzt`-Datei haelt weder die Drehrichtung noch die Zaehlrichtung von
    theta fest. Beim Drehen in unsere Achsenrichtung (Stroemung nach +z) wird
    ueber `flipped_axis` sowohl z als auch theta gespiegelt -- das ist eine
    eigentliche Drehung und erhaelt die Haendigkeit. Danach zeigt die
    Drehachse der Maschine aber nach -z, waehrend unser Loeser omega > 0 um +z
    annimmt.

    Der Umschlingungssinn muss deshalb **ein weiteres Mal** umgekehrt werden,
    damit beide Schaufeln denselben Drehsinn beschreiben. Empirisch bestaetigt:
    ohne die Umkehr betraegt die Abweichung 68,8 Grad bei uebereinstimmenden
    Betraegen, mit der Umkehr 6,1 Grad.
    """
    f = np.zeros(MESH.shape)
    for j, e in enumerate(MESH.eta):
        k = np.interp(e, SPAN_ALT, np.arange(ALT.n_sections))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), ALT.n_sections - 1)
        w = k - k0
        th = (1 - w) * ALT.theta[k0] + w * ALT.theta[k1]
        th = th - th[0]
        f[:, j] = np.interp(MHAT[:, j], np.linspace(0.0, 1.0, th.size), th)
    return -f


F_ZIEL = ziel_mittelflaeche()


def entwerfen(p):
    """p = [nc_h, nd_h, slope_h, nc_s, nd_s, slope_s]."""
    load = idx.SpanwiseLoading(
        hub=idx.LoadingParameters(n_c=p[0], n_d=p[1], slope=p[2]),
        shroud=idx.LoadingParameters(n_c=p[3], n_d=p[4], slope=p[5]),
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
    # Gueltigkeitsbereich absichern; ausserhalb eine glatte Strafe
    strafe = 0.0
    for lo, hi, x in ((0.05, 0.45, p[0]), (0.55, 0.95, p[1]), (-1.5, 2.5, p[2]),
                      (0.05, 0.45, p[3]), (0.55, 0.95, p[4]), (-1.5, 2.5, p[5])):
        if x < lo:
            strafe += 100 * (lo - x) ** 2
        if x > hi:
            strafe += 100 * (x - hi) ** 2
    q = np.clip(p, [0.05, 0.55, -1.5, 0.05, 0.55, -1.5], [0.45, 0.95, 2.5, 0.45, 0.95, 2.5])
    try:
        erg = entwerfen(q)
    except Exception:
        return 1e3 + strafe
    d = np.degrees(erg.f[LE:TE + 1] - F_ZIEL[LE:TE + 1])
    return float(np.sqrt(np.mean(d**2))) + strafe


if __name__ == "__main__":
    start = np.array([0.30, 0.72, 0.15, 0.25, 0.75, 0.45])
    print("Anpassung der Belastungsparameter an die bestehende MHN-Schaufel")
    print("  Gitter %dx%d, Schaufel %d..%d\n" % (*MESH.shape, LE, TE))
    k0 = kosten(start)
    print("  Startwert:  %s   -> Abweichung %.3f deg" %
          (" ".join("%.3f" % x for x in start), k0))

    t0 = time.perf_counter()
    schritte = {"n": 0, "best": k0}

    def rueckmeldung(xk):
        schritte["n"] += 1
        k = kosten(xk)
        if k < schritte["best"]:
            schritte["best"] = k
        print("   Schritt %2d   Abweichung %.3f deg   [%s]" %
              (schritte["n"], k, " ".join("%.3f" % x for x in xk)))

    res = minimize(kosten, start, method="Nelder-Mead", callback=rueckmeldung,
                   options=dict(maxiter=120, xatol=2e-3, fatol=2e-3, adaptive=True))
    dt = time.perf_counter() - t0

    print("\n  Ergebnis nach %.0f s und %d Auswertungen: Abweichung %.3f deg"
          % (dt, res.nfev, res.fun))
    p = res.x
    print("\n  BELASTUNGSVERTEILUNG DER BESTEHENDEN MASCHINE")
    print("            N_C     N_D    SLOPE")
    print("    Nabe   %.3f  %.3f  %+.3f" % (p[0], p[1], p[2]))
    print("    Kranz  %.3f  %.3f  %+.3f" % (p[3], p[4], p[5]))

    erg = entwerfen(np.clip(p, [0.05, 0.55, -1.5, 0.05, 0.55, -1.5],
                            [0.45, 0.95, 2.5, 0.45, 0.95, 2.5]))
    b_neu = idx.blade_angle(MESH, erg.f)
    b_alt = ALT.blade_angle()
    print("\n  Umschlingungswinkel an der Hinterkante:")
    print("    Spann   Entwurf   bestehend   Abweichung")
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        j = int(round(e * (MESH.shape[1] - 1)))
        k = int(np.argmin(np.abs(SPAN_ALT - e)))
        fz = np.degrees(F_ZIEL[TE, j])
        fe = np.degrees(erg.f[TE, j])
        print("    %.2f   %+7.2f   %+7.2f     %+6.2f deg" % (e, fe, fz, fe - fz))
