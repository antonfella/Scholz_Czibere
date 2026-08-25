"""Zwei Auswertungen an der MHN-Maschine.

A) Beide Skalierungen des periodischen Anteils gegen die bestehende Schaufel --
   drittes, praxisnahes Indiz in der offenen Faktor-B-Frage
   (`Referenz/ORAKELABGLEICH.md`, Ergebnis 6).

B) Rueckrechnung der Belastungsverteilung aus der bestehenden Schaufel. Aus der
   Tangentialitaetsbedingung folgt bei vorgegebener Mittelflaeche

       r*c_theta  =  r^2 * [ (C_xi + c_xi,bl) f_xi + (C_eta + c_eta,bl) f_eta
                             - c_theta,bl / r + omega ]

   Da die Stroemung ihrerseits vom Drall abhaengt, ist das eine Fixpunkt-
   iteration -- die Analyserichtung des Verfahrens.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from auslegung import (  # noqa: E402
    B, OMEGA, Q, RCU_EIN, gitter_und_vorgaben, stroemungswinkel,
)
from inverse_design.fd import d1  # noqa: E402


def entwurf(load, referenz: bool):
    mesh, le, te, M, t_n, alt, span_alt = gitter_und_vorgaben()
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    ext = load.normalized(M, S, RCU_EIN, axis=0)
    ext[:le] = 0.0
    ext[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(ext, M, RCU_EIN, axis=0)
    erg = idx.run_design(mesh, swirl, t_n, np.zeros(mesh.shape[1]), B, OMEGA, Q,
                         le_index=le, te_index=te, n_harmonics=2, max_iterations=60,
                         reference_normalisation=referenz)
    return erg, mesh, le, te, alt, span_alt


def rueckrechnung(n_iter=25):
    """Belastungsverteilung aus der bestehenden Schaufel."""
    mesh, le, te, M, t_n, alt, span_alt = gitter_und_vorgaben()
    # Mittelflaeche der bestehenden Schaufel auf unser Gitter bringen
    f = np.zeros(mesh.shape)
    for j, e in enumerate(mesh.eta):
        k = np.interp(e, span_alt, np.arange(alt.n_sections))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), alt.n_sections - 1)
        w = k - k0
        th = (1 - w) * alt.theta[k0] + w * alt.theta[k1]
        th = th - th[0]                       # Stapelbedingung: f = 0 an der VK
        m_alt = np.linspace(0.0, 1.0, th.size)
        f[:, j] = np.interp(M[:, j], m_alt, th)
    f[:le] = f[le]
    f[te + 1:] = f[te]

    swirl = RCU_EIN * np.clip(1.0 - M, 0.0, 1.0)   # Startwert: linear
    swirl[:le] = RCU_EIN
    swirl[te + 1:] = 0.0
    eins = np.ones(mesh.shape)
    for _ in range(n_iter):
        mean = idx.solve_mean_flow(mesh, swirl, f, eins, Q)
        per = idx.solve_periodic(mesh, swirl, f, B, 2)
        c_xi = mean.c_xi + per.c_xi_bl
        c_eta = mean.c_eta + per.c_eta_bl
        f_xi = d1(f, mesh.xi, axis=0)
        f_eta = d1(f, mesh.eta, axis=1)
        neu = mesh.r**2 * (c_xi * f_xi + c_eta * f_eta - per.c_theta_bl / mesh.r + OMEGA)
        neu[:le] = RCU_EIN
        neu[te + 1:] = neu[te]
        swirl = 0.5 * swirl + 0.5 * neu        # unterrelaxiert
    return mesh, le, te, f, swirl


if __name__ == "__main__":
    load = idx.SpanwiseLoading(idx.LoadingParameters(0.30, 0.72, 0.15),
                               idx.LoadingParameters(0.25, 0.75, 0.45))

    print("A) BEIDE SKALIERUNGEN gegen die bestehende Schaufel\n")
    erg_v, mesh, le, te, alt, span_alt = entwurf(load, referenz=False)
    erg_r, *_ = entwurf(load, referenz=True)
    bv = idx.blade_angle(mesh, erg_v.f)
    br = idx.blade_angle(mesh, erg_r.f)
    ba = alt.blade_angle()
    print("   Spann  | HK veroeffentl.  HK Referenz  | bestehend HK  Stroemung beta_2")
    fehler_v = fehler_r = 0.0
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        j = int(round(e * (mesh.shape[1] - 1)))
        k = int(np.argmin(np.abs(span_alt - e)))
        _, b2 = stroemungswinkel(mesh.r[0, j])
        soll = 90 - b2
        v, r_, a = abs(bv[te - 2, j]), abs(br[te - 2, j]), abs(ba[k, -3])
        fehler_v += (v - soll) ** 2
        fehler_r += (r_ - soll) ** 2
        print("   %.2f   |   %6.1f          %6.1f     |   %6.1f       %6.1f"
              % (e, v, r_, a, soll))
    print("\n   Abweichung von der Kutta-Bedingung (HK = Stroemungswinkel), Effektivwert:")
    print("     veroeffentlichte Skalierung  %.3f deg" % np.sqrt(fehler_v / 5))
    print("     Skalierung der Referenz      %.3f deg" % np.sqrt(fehler_r / 5))

    print("\n\nB) BELASTUNG AUS DER BESTEHENDEN SCHAUFEL ZURUECKGERECHNET\n")
    mesh, le, te, f, swirl = rueckrechnung()
    print("   Eintrittsdrall vorgegeben: %.4f m2/s" % RCU_EIN)
    print("   Spann | r*c_th an der HK   Restdrall in %% des Eintritts")
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        j = int(round(e * (mesh.shape[1] - 1)))
        print("   %.2f  |    %+8.4f m2/s        %+6.1f %%"
              % (e, swirl[te, j], 100 * swirl[te, j] / RCU_EIN))
    m = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0, 1)
    print("\n   Belastungsverlauf d(r*c_th)/dmhat, auf den Mittelwert bezogen:")
    print("   mhat  ", "  ".join("%5.2f" % x for x in (0.1, 0.3, 0.5, 0.7, 0.9)))
    for e, lbl in ((0.0, "Nabe "), (0.5, "Mitte"), (1.0, "Spitze")):
        j = int(round(e * (mesh.shape[1] - 1)))
        lam = -d1(swirl, mesh.xi, axis=0)[:, j] * (mesh.xi[te] - mesh.xi[le])
        mit = np.mean(lam[le:te + 1])
        werte = [np.interp(x, m[le:te + 1], lam[le:te + 1]) / mit for x in (0.1, 0.3, 0.5, 0.7, 0.9)]
        print("   %s  " % lbl, "  ".join("%5.2f" % v for v in werte))
