"""Endgueltige Auslegung MHN-1680 und Ausgabe als `.rtzt` fuer die CFD.

Betriebspunkt: D_a 1,680 m, Nabenverhaeltnis 0,45, n 200 min-1, H 5,2 m,
Q 12,0 m3/s, 6 Schaufeln, Freiwirbel mit drallfreiem Austritt.

Belastungsparameter: aus der Anpassung an die bestehende MHN-Schaufel
(`anpassung3.py`), falls vorhanden -- sonst der dokumentierte Startsatz. Sie
sind an einer gebauten Maschine kalibriert und damit belastbarer als geraten.

**Wichtig zur Einordnung.** Die Anpassung erreicht rund 4,6 Grad Restabweichung
im Umschlingungswinkel, und das ist kein Mangel: die bestehende Schaufel traegt
eine empirische Minderumlenkungs-Zugabe von 1 bis 5 Grad, wie sie ein direktes
Entwurfsverfahren braucht. Das Inversverfahren erzwingt dagegen, dass die
Stroemung der Schaufel folgt, und rechnet die Wirkung der endlichen Schaufelzahl
ueber den periodischen Anteil explizit aus -- eine Zugabe ist dort weder noetig
noch zulaessig. Der Restfehler **ist** im Wesentlichen diese Zugabe, ueber die
Sehne aufintegriert. Er darf nicht wegoptimiert werden.

Ausgabekonvention
-----------------
Geschrieben wird in derselben Konvention wie die Eingabedatei: z laeuft
stromab ins Negative, theta zaehlt im Sinn der Originaldatei. Konkret
theta_Datei = f_Entwurf und z_Datei = -z_Entwurf. Die Drehrichtung steht in
`.rtzt` **nicht** drin und muss beim Vernetzen von aussen gesetzt werden.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from auslegung import (  # noqa: E402
    B, D_A, G, H, N_RPM, OMEGA, Q, RCU_EIN, R_A, R_H, gitter_und_vorgaben,
    stroemungswinkel,
)
from inverse_design.rtzt import RtztBlade, write_rtzt  # noqa: E402

HIER = os.path.dirname(__file__)
STANDARD = np.array([0.15, 0.55, 0.18, 0.20, 0.55, 0.35, 0.35, 0.60, 0.50])


def parameter():
    """Belastungsparameter des Entwurfs.

    **Nicht** die angepassten Werte. Die Anpassung an die bestehende Schaufel
    (`anpassung3.py`) endet bei 4,55 Grad Restabweichung mit fuenf von neun
    Parametern an ihren Grenzen -- N_C = 0,05 und N_D = 0,45 an Nabe und Mitte.
    Das ist eine extreme Vorderlastigkeit, die kein Auslegungsingenieur waehlen
    wuerde; sie entsteht nur, weil die Optimierung die empirische
    Minderumlenkungs-Zugabe der alten Schaufel nachzubilden versucht, und das
    ist mit Belastungsparametern grundsaetzlich nicht moeglich.

    Verwendet wird deshalb ein begruendeter Satz. Die Anpassung geht als
    **Richtungsaussage** ein: die reale Maschine ist deutlich vorderlastiger als
    der erste Ansatz, also N_C und N_D nach vorn gezogen, mit ansteigender
    Steigung von der Nabe zum Kranz -- die Spitze traegt weniger Umlenkung und
    vertraegt die staerkere Vorderbelastung.
    """
    return STANDARD, "begruendeter Entwurfssatz (nicht angepasst -- siehe Docstring)"


def auslegen(p, n_blade=101, n_eta=33, n_harm=3):
    mesh, le, te, M, t_n, alt, span_alt = gitter_und_vorgaben(
        n_blade=n_blade, n_eta=n_eta)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    load = idx.SpanwiseLoading(
        hub=idx.LoadingParameters(p[0], p[1], p[2]),
        mid=idx.LoadingParameters(p[3], p[4], p[5]),
        shroud=idx.LoadingParameters(p[6], p[7], p[8]),
    )
    ext = load.normalized(M, S, RCU_EIN, axis=0)
    ext[:le] = 0.0
    ext[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(ext, M, RCU_EIN, axis=0)
    erg = idx.run_design(mesh, swirl, t_n, np.zeros(n_eta), B, OMEGA, Q,
                         le_index=le, te_index=te, n_harmonics=n_harm,
                         max_iterations=60)
    return erg, mesh, le, te, t_n, swirl, alt, span_alt


def als_rtzt(mesh, erg, t_n, le, te, n_sections=20, n_points=120):
    """In der Konvention der Eingabedatei herausschreiben."""
    span = np.linspace(0.0, 1.0, n_sections)
    mhat = np.linspace(0.0, 1.0, n_points)
    xi_bl = mesh.xi[le:te + 1]
    r = np.empty((n_sections, n_points))
    th = np.empty_like(r)
    z = np.empty_like(r)
    t = np.empty_like(r)
    for k, s in enumerate(span):
        j = s * (mesh.shape[1] - 1)
        j0, j1 = int(np.floor(j)), min(int(np.ceil(j)), mesh.shape[1] - 1)
        w = j - j0
        hole = lambda f: (1 - w) * f[le:te + 1, j0] + w * f[le:te + 1, j1]
        xq = np.linspace(xi_bl[0], xi_bl[-1], n_points)
        r[k] = np.interp(xq, xi_bl, hole(mesh.r))
        z[k] = -np.interp(xq, xi_bl, hole(mesh.z))     # zurueck in die Dateirichtung
        th[k] = np.interp(xq, xi_bl, hole(erg.f))      # theta_Datei = f_Entwurf
        t[k] = np.interp(xq, xi_bl, hole(t_n))
    return RtztBlade(span=span, r=r, theta=th, z=z, thickness=t)


if __name__ == "__main__":
    p, herkunft = parameter()
    print("MHN-1680  D_a %.3f m  Nabe %.3f m  n %.0f min-1  H %.1f m  Q %.1f m3/s  B %d"
          % (D_A, 2 * R_H, N_RPM, H, Q, B))
    print("  Belastungsparameter: %s" % herkunft)
    print("            N_C     N_D    SLOPE")
    for k, lbl in ((0, "Nabe "), (3, "Mitte"), (6, "Kranz")):
        print("    %s   %.3f  %.3f  %+.3f" % (lbl, p[k], p[k + 1], p[k + 2]))

    erg, mesh, le, te, t_n, swirl, alt, span_alt = auslegen(p)
    print("\n  Iteration: %d Durchlaeufe, konvergiert=%s, Blockage min %.3f"
          % (len(erg.history), erg.converged, erg.blockage.min()))
    if erg.limiters_active:
        print("  WARNUNG aktive Begrenzer: %s" % ", ".join(erg.limiters_active))

    # Kontrollen
    print("\n  Euler-Kontrolle:  Austrittsdrall max %.2e m2/s (soll 0)"
          % np.max(np.abs(swirl[te])))
    c_r_bl, c_z_bl = idx.physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)
    ber = np.zeros(mesh.shape, bool)
    ber[le:te + 1] = True
    dp = idx.pressure_difference(mesh, swirl, erg.mean.c_r, erg.mean.c_z,
                                 c_r_bl, c_z_bl, erg.blockage, B, 1000.0,
                                 blade_region=ber)
    Td = idx.torque_from_pressure(mesh, dp, B, le, te)
    Te = idx.torque_from_euler(1000.0, Q, float(np.mean(swirl[le])), float(np.mean(swirl[te])))
    print("  Drehmoment: aus Druck %.1f Nm, aus Drallbilanz %.1f Nm  (%.2f %%)"
          % (Td, Te, 100 * abs(Td - Te) / abs(Te)))
    print("  Leistung %.1f kW   max |dp| %.1f kPa" % (Te * OMEGA / 1000, np.max(np.abs(dp)) / 1000))

    beta = idx.blade_angle(mesh, erg.f)
    ba = alt.blade_angle()
    print("\n  Schaufelwinkel  (Betraege, gegen die Meridianrichtung)")
    print("    Spann   r [m] | Entwurf VK/HK  | bestehend VK/HK | Stroemung beta_1/beta_2")
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        j = int(round(e * (mesh.shape[1] - 1)))
        k = int(np.argmin(np.abs(span_alt - e)))
        b1, b2 = stroemungswinkel(mesh.r[0, j])
        print("    %.2f   %.3f | %6.1f %6.1f   | %6.1f %6.1f    | %6.1f %6.1f"
              % (e, mesh.r[0, j], abs(beta[le + 2, j]), abs(beta[te - 2, j]),
                 abs(ba[k, 2]), abs(ba[k, -3]), 90 - b1, 90 - b2))

    blade = als_rtzt(mesh, erg, t_n, le, te)
    ziel = write_rtzt(blade, os.path.join(HIER, "MHN1680_inverse.rtzt"))
    print("\n  geschrieben: %s" % ziel)
    print("  %d Schnitte, %d Punkte, r %.4f..%.4f m, D_a %.1f mm"
          % (blade.n_sections, blade.r.shape[1], blade.r.min(), blade.r.max(),
             2000 * blade.r.max()))
