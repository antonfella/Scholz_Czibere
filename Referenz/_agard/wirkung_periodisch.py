"""Wie stark wirkt der periodische Anteil -- und wie stark seine Skalierung?

Der erste Anlauf (`grenzfall_2d.py`) war blind fuer die Frage: bei symmetrischer
Belastung und f = 0 ist die periodische Tangentialgeschwindigkeit punktsymmetrisch
zur Sehnenmitte, ihr Integral entlang der Charakteristik verschwindet, und der
Umschlingungswinkel aendert sich ueberhaupt nicht.

Hier wird deshalb **asymmetrisch** belastet und die **volle Iteration** gefahren,
in der f zurueckwirkt und damit zeta aktiviert. Nur so traegt der periodische
Anteil ueberhaupt zum Ergebnis bei.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402


def fall(t_l: float, n_xi: int = 101, n_eta: int = 21, drall: float = 2.0):
    r_m, spann, laenge = 5.0, 0.20, 1.00
    mesh = idx.build_channel_mesh(
        idx.annular_duct(r_m - spann / 2, r_m + spann / 2, laenge, n=601), n_xi, n_eta)
    le, te = int(0.20 * n_xi), int(0.80 * n_xi)
    sehne = float(mesh.z[te, 0] - mesh.z[le, 0])
    n_blades = max(3, int(round(2.0 * np.pi * r_m / (t_l * sehne))))

    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(frac[:, None], mesh.shape)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    # ausgepraegt vorderlastig und mit Steigung -- bewusst unsymmetrisch
    load = idx.SpanwiseLoading(idx.LoadingParameters(0.18, 0.62, 0.9),
                               idx.LoadingParameters(0.22, 0.70, 0.5))
    extraction = load.normalized(M, S, drall, axis=0)
    extraction[:le] = 0.0
    extraction[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(extraction, M, drall, axis=0)
    q = 2.0 * np.pi * r_m * spann * 1.0
    return dict(mesh=mesh, swirl=swirl, t_n=np.zeros(mesh.shape), le=le, te=te,
                Q=q, B=n_blades, sehne=sehne, t_l=2.0 * np.pi * r_m / n_blades / sehne)


def lauf(f_, modus):
    gem = dict(le_index=f_["le"], te_index=f_["te"], max_iterations=60,
               tol_f_deg=1e-3, tol_c_rel=1e-6)
    mesh = f_["mesh"]
    if modus == "ohne":
        # periodischen Anteil abschalten: Schaufelzahl sehr gross -> Aktuatorkanal
        return idx.run_design(mesh, f_["swirl"], f_["t_n"], np.zeros(mesh.shape[1]),
                              f_["B"], 0.0, f_["Q"], periodic_ramp=1,
                              n_harmonics=1, **gem), None
    erg = idx.run_design(mesh, f_["swirl"], f_["t_n"], np.zeros(mesh.shape[1]),
                         f_["B"], 0.0, f_["Q"], periodic_ramp=1, n_harmonics=1,
                         reference_normalisation=(modus == "referenz"), **gem)
    return erg, np.max(np.abs(erg.periodic.c_theta_bl))


if __name__ == "__main__":
    print("Ebenes Gitter, ruhend, unendlich duenn, ASYMMETRISCHE Belastung, volle Iteration\n")
    print("  t/l     B   |  f(HK) Aktuator   mit 1/B      ohne 1/B  |  Zuwachs 1/B  Zuwachs ohne 1/B")
    for ziel in (0.50, 0.75, 1.00, 1.50, 2.00):
        f_ = fall(ziel)
        # Aktuatorkanal: sehr viele Schaufeln, damit der periodische Anteil verschwindet
        f_gross = dict(f_, B=20 * f_["B"])
        try:
            akt, _ = lauf(f_gross, "referenz")
            ref, a_ref = lauf(f_, "referenz")
            ver, a_ver = lauf(f_, "veroeffentlicht")
        except Exception as e:
            print("  %.2f  %4d   | %s: %s" % (f_["t_l"], f_["B"], type(e).__name__, str(e)[:70]))
            continue
        g = lambda e: np.degrees(np.mean(e.f[f_["te"]]))
        a, b, c = g(akt), g(ref), g(ver)
        print("  %.2f  %4d   |  %+9.4f deg  %+9.4f  %+9.4f  |  %+8.2f %%    %+8.2f %%"
              % (f_["t_l"], f_["B"], a, b, c, 100 * (b - a) / abs(a), 100 * (c - a) / abs(a)))
