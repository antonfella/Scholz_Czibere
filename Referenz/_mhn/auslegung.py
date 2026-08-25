"""Auslegung des axialen Laufrads MHN-1680 und Vergleich mit der bestehenden Schaufel.

Betriebspunkt (Vorgabe):  D_a = 1,680 m, D_Nabe = 0,45 D_a, n = 200 min-1,
H = 5,2 m, Q = 12,0 m3/s, 6 Schaufeln.

Die bestehende Schaufel (D_a = 1,550 m, n = 250, H = 7,0 m, Q = 11,25 m3/s)
liefert Kantenlage, Sehnenlaengen und Dickenverteilung; ihre Winkel dienen als
Vergleichsmassstab. Beide Maschinen sind nahezu aehnlich (psi 0,333 gegen 0,329,
n_q 195 gegen 201), die Stroemungswinkel weichen um 0,4 bis 1,4 Grad ab.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from inverse_design.channel import axial_bladed_mesh  # noqa: E402
from inverse_design.rtzt import read_rtzt  # noqa: E402

G = 9.806
ALT = r"C:\Users\Mr.X\.claude\uploads\003b2307-a817-45f5-bfa9-7735c2acddba\4619fd19-MHN_blade.rtzt"

# --- Auslegungsdaten ------------------------------------------------------
D_A, NU = 1.680, 0.45
R_A, R_H = D_A / 2, NU * D_A / 2
N_RPM, H, Q, B = 200.0, 5.2, 12.0, 6
OMEGA = 2 * np.pi * N_RPM / 60

# Hydraulischer Wirkungsgrad.
#
# H ist die **Nettofallhoehe**. Aus ihr kann das Laufrad nur den Anteil eta_h als
# Euler-Arbeit entnehmen; der Rest geht in Spirale, Leitapparat, Laufrad und
# Saugrohr verloren. Bei drallfreiem Austritt gilt also
#
#     omega * r*c_theta,ein = eta_h * g * H
#
# Mit eta_h = 1 waere die Maschine auf 5,2 m **Euler**-Fallhoehe ausgelegt und
# braeuchte netto 5,65 m -- sie wuerde bei tatsaechlich 5,2 m netto zu wenig
# schlucken. 0,92 ist ein ueblicher Wert fuer eine Axialmaschine dieser
# spezifischen Drehzahl (n_q rund 200).
ETA_H = 0.92
RCU_EIN = ETA_H * G * H / OMEGA          # Freiwirbel, drallfreier Austritt


def bestehende_schaufel():
    """Alte Schaufel, auf D_a = 1,680 m skaliert und in unsere Achsenrichtung gedreht.

    Die Datei laeuft in -z; gedreht werden z und theta gemeinsam, damit die
    Haendigkeit erhalten bleibt.
    """
    b = read_rtzt(ALT).flipped_axis()
    return b.scaled(D_A / (2 * b.radii.max()))


def gitter_und_vorgaben(n_blade=81, n_eta=25, n_in=21, n_out=31):
    alt = bestehende_schaufel()
    span_alt = (alt.radii - alt.radii.min()) / (alt.radii.max() - alt.radii.min())
    z_le, z_te = alt.z[:, 0], alt.z[:, -1]

    sehne = alt.z[:, -1] - alt.z[:, 0]
    mesh, le, te = axial_bladed_mesh(
        R_H, R_A, z_le, z_te, n_blade, n_eta,
        inlet_length=1.5 * float(sehne.mean()),
        outlet_length=2.5 * float(sehne.mean()),
        n_xi_inlet=n_in, n_xi_outlet=n_out,
    )

    # Dickenverteilung der bestehenden Schaufel uebernehmen, auf mhat abgebildet
    eta = mesh.eta
    mhat_line = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(mhat_line[:, None], mesh.shape)
    t_n = np.zeros(mesh.shape)
    for j, e in enumerate(eta):
        k = np.interp(e, span_alt, np.arange(alt.n_sections))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), alt.n_sections - 1)
        w = k - k0
        dick = (1 - w) * alt.thickness[k0] + w * alt.thickness[k1]
        m_alt = np.linspace(0.0, 1.0, dick.size)
        t_n[:, j] = np.interp(M[:, j], m_alt, dick)
    t_n[:le] = 0.0
    t_n[te + 1:] = 0.0
    return mesh, le, te, M, t_n, alt, span_alt


def auslegen(load, n_harmonics=2, smoothing=0.0):
    mesh, le, te, M, t_n, alt, span_alt = gitter_und_vorgaben()
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    extraction = load.normalized(M, S, RCU_EIN, axis=0)
    extraction[:le] = 0.0
    extraction[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(extraction, M, RCU_EIN, axis=0)
    erg = idx.run_design(
        mesh, swirl, t_n, np.zeros(mesh.shape[1]), B, OMEGA, Q,
        le_index=le, te_index=te, n_harmonics=n_harmonics,
        max_iterations=60, smoothing=smoothing,
    )
    return erg, mesh, le, te, alt, span_alt, swirl


def stroemungswinkel(r):
    """beta_1, beta_2 aus dem Geschwindigkeitsdreieck, gegen die Umfangsrichtung."""
    A = np.pi * (R_A**2 - R_H**2)
    cm = Q / A
    u = OMEGA * r
    cth = RCU_EIN / r
    return (np.degrees(np.arctan2(cm, u - cth)), np.degrees(np.arctan2(cm, u)))


if __name__ == "__main__":
    print("MHN-1680:  D_a %.3f m  Nabe %.3f m  n %.0f  H %.1f m  Q %.1f m3/s  B %d"
          % (D_A, 2 * R_H, N_RPM, H, Q, B))
    print("  omega %.3f s-1   r*c_theta,ein %.4f m2/s (Freiwirbel)\n" % (OMEGA, RCU_EIN))

    load = idx.SpanwiseLoading(
        hub=idx.LoadingParameters(n_c=0.30, n_d=0.72, slope=0.15),
        shroud=idx.LoadingParameters(n_c=0.25, n_d=0.75, slope=0.45),
    )
    try:
        erg, mesh, le, te, alt, span_alt, swirl = auslegen(load)
    except Exception as e:
        print("ABBRUCH: %s: %s" % (type(e).__name__, e))
        raise SystemExit(1)

    print("Iteration: %d Durchlaeufe, konvergiert=%s, Blockage min %.3f"
          % (len(erg.history), erg.converged, erg.blockage.min()))
    beta_neu = idx.blade_angle(mesh, erg.f)
    beta_alt = alt.blade_angle()
    span_neu = mesh.eta

    print("\nSCHAUFELWINKEL gegen die Meridianrichtung  (negativ = in Drehrichtung)")
    print("   Spann   r [m]  | Entwurf VK/HK      bestehend VK/HK   | Stroemung beta_1/beta_2")
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        j = int(round(e * (len(span_neu) - 1)))
        k = int(np.argmin(np.abs(span_alt - e)))
        r = mesh.r[0, j]
        b1, b2 = stroemungswinkel(r)
        print("   %.2f   %.3f  | %+7.1f %+7.1f     %+7.1f %+7.1f    | %6.1f  %6.1f"
              % (e, r, beta_neu[le + 2, j], beta_neu[te - 2, j],
                 beta_alt[k, 2], beta_alt[k, -3], 90 - b1, 90 - b2))
