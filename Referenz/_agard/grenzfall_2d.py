"""2D-Gittergrenzfall: wie gross ist die Wirkung des periodischen Anteils?

Der Ringkanal wird so gewaehlt, dass er in den ebenen Grenzfall uebergeht:
grosser Nabenradius, kleine Spannweite, keine Meridiankruemmung, ruhendes
Gitter (omega = 0). Dann ist r praktisch konstant, die Teilung ist
t = 2 pi r / B, und die Aufgabe entspricht einem geraden Schaufelgitter.

Gemessen wird, wie stark sich der Umschlingungswinkel f -- und damit die
Woelbung der Schaufel -- zwischen drei Faellen unterscheidet:

  * ohne periodischen Anteil  (Grenzfall unendlich vieler Schaufeln)
  * mit Skalierung der Referenzimplementierung (Faktor 1/B)
  * mit Skalierung der veroeffentlichten Gleichungen (ohne Faktor)

Das quantifiziert, was in der offenen Frage aus `ORAKELABGLEICH.md` Ergebnis 6
auf dem Spiel steht, und liefert die Groesse, die spaeter gegen die
Gittertheorie (AGARD-AG-220, Abschnitt 4.1.6) zu stellen ist.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402


def gitterfall(t_l: float, n_xi: int = 121, n_eta: int = 21):
    """Ebenes Gitter mit vorgegebenem Teilungsverhaeltnis t/l."""
    r_m, spann, laenge = 5.0, 0.20, 1.00
    kanal = idx.annular_duct(r_m - spann / 2, r_m + spann / 2, laenge, n=601)
    mesh = idx.build_channel_mesh(kanal, n_xi, n_eta)
    le, te = int(0.20 * n_xi), int(0.80 * n_xi)

    sehne = float(mesh.z[te, 0] - mesh.z[le, 0])
    teilung = t_l * sehne
    n_blades = max(3, int(round(2.0 * np.pi * r_m / teilung)))
    teilung_ist = 2.0 * np.pi * r_m / n_blades

    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(frac[:, None], mesh.shape)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)

    # massvolle, symmetrische Belastung; beide Kanten stossfrei bzw. Kutta
    load = idx.SpanwiseLoading(idx.LoadingParameters(0.30, 0.70, 0.0),
                               idx.LoadingParameters(0.30, 0.70, 0.0))
    q = 2.0 * np.pi * r_m * spann * 1.0        # C_m = 1 m/s
    drall_ein = 0.40 * r_m                     # c_theta,ein = 0,40 m/s
    extraction = load.normalized(M, S, drall_ein, axis=0)
    extraction[:le] = 0.0
    extraction[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(extraction, M, drall_ein, axis=0)

    t_n = np.zeros(mesh.shape)                 # unendlich duenn: keine Blockage
    return dict(mesh=mesh, swirl=swirl, t_n=t_n, le=le, te=te, Q=q,
                B=n_blades, sehne=sehne, teilung=teilung_ist,
                t_l=teilung_ist / sehne, r_m=r_m)


def loese(fall, modus: str):
    """modus: 'ohne' | 'referenz' | 'veroeffentlicht'."""
    mesh, le, te = fall["mesh"], fall["le"], fall["te"]
    eins = np.ones(mesh.shape)
    f_le = np.zeros(mesh.shape[1])
    mean = idx.solve_mean_flow(mesh, fall["swirl"], np.zeros(mesh.shape), eins, fall["Q"])
    if modus == "ohne":
        c_xi, c_eta, c_th = mean.c_xi, mean.c_eta, np.zeros(mesh.shape)
    else:
        per = idx.solve_periodic(
            mesh, fall["swirl"], np.zeros(mesh.shape), fall["B"], 1,
            reference_normalisation=(modus == "referenz"),
        )
        c_xi = mean.c_xi + per.c_xi_bl
        c_eta = mean.c_eta + per.c_eta_bl
        c_th = per.c_theta_bl
    f = idx.solve_camber(mesh, fall["swirl"], c_xi, c_eta, c_th, 0.0, f_le,
                         le_index=le, te_index=te)
    return f


if __name__ == "__main__":
    print("Ebener Gittergrenzfall, ruhendes Gitter, unendlich duenne Schaufeln")
    print("Bezugsradius 5,0 m, Spannweite 0,20 m -> r praktisch konstant\n")
    print("  t/l     B    Sehne    f(HK) ohne    mit 1/B      ohne 1/B   "
          "|  Zuwachs 1/B   Zuwachs ohne")
    for ziel in (0.50, 0.75, 1.00, 1.50):
        fall = gitterfall(ziel)
        f0 = loese(fall, "ohne")
        f1 = loese(fall, "referenz")
        f2 = loese(fall, "veroeffentlicht")
        te = fall["te"]
        g = lambda f: np.degrees(np.mean(f[te]))
        a, b, c = g(f0), g(f1), g(f2)
        print("  %.2f  %4d  %.4f m  %+9.3f deg  %+9.3f  %+9.3f   |  %+8.2f %%   %+8.2f %%"
              % (fall["t_l"], fall["B"], fall["sehne"], a, b, c,
                 100 * (b - a) / abs(a), 100 * (c - a) / abs(a)))
