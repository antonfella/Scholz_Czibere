"""Diagnose zu BEFUNDE.md, Befund 2: gitterabhaengiger BackflowError.

Repliziert den Aufbau aus `kern.entwerfen` (Gitter, Dicke, Drall) fuer den
Reproduzierfall und faehrt die aeussere Iteration von Hand, mit Protokoll:
je Durchlauf das Minimum von C_xi = c_xi_mittel + relax_c * c_xi_periodisch
im Schaufelgebiet, zerlegt nach Anteilen und mit Ort (xi-Linie, eta-Knoten).
"""

from __future__ import annotations

import os
import sys

import numpy as np

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HIER, "..", "..", "app"))
sys.path.insert(0, os.path.join(_HIER, "..", "..", "src"))

import inverse_design as idx
from inverse_design.channel import MeridionalContour, bladed_mesh
from inverse_design.fd import d1
from inverse_design.fields import blockage_factor, tangential_thickness
from inverse_design.meanflow import solve_mean_flow
from inverse_design.periodic import solve_periodic
from kern import (
    VORLAGE_STANDARD, Belastung, Betriebspunkt, Kanten,
    kanten_aus_spannwinkel, vorlage_laden,
)


def aufbau(bp, kanten, n_blade, n_eta):
    """Gitter, Dicke und Drall wie in `kern.entwerfen` (spannwinkel-Pfad)."""
    vorl, span_v = vorlage_laden(VORLAGE_STANDARD, bp.r_a)
    sehne = float(np.mean(vorl.z[:, -1] - vorl.z[:, 0]))
    z_le, z_te = vorl.z[:, 0], vorl.z[:, -1]
    z0 = float(z_le.min()) - 1.5 * sehne
    z1 = float(z_te.max()) + 2.5 * sehne
    kontur = MeridionalContour.cylindrical(bp.r_h, bp.r_a, z0, z1)
    lef, tef = kanten_aus_spannwinkel(bp, kontur, kanten, n_eta)
    mesh, le, te = bladed_mesh(kontur, lef, tef, n_blade, n_eta,
                               n_xi_inlet=21, n_xi_outlet=31)

    mhat_line = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(mhat_line[:, None], mesh.shape)
    t_n = np.zeros(mesh.shape)
    for j, e in enumerate(mesh.eta):
        k = np.interp(e, span_v, np.arange(vorl.n_sections))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), vorl.n_sections - 1)
        w = k - k0
        dick = (1 - w) * vorl.thickness[k0] + w * vorl.thickness[k1]
        z_v = (1 - w) * vorl.z[k0] + w * vorl.z[k1]
        m_v = (z_v - z_v[0]) / (z_v[-1] - z_v[0])
        t_n[:, j] = np.interp(M[:, j], m_v, dick)
    t_n[:le] = 0.0
    t_n[te + 1:] = 0.0

    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    rcu = np.full(n_eta, bp.rcu_ein)
    ext = Belastung().als_spanwise().normalized(M, S, rcu, axis=0)
    ext[:le] = 0.0
    ext[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(ext, M, rcu, axis=0)
    return mesh, le, te, t_n, swirl


def iteriere(bp, kanten, n_blade, n_eta, n_harm, max_it=25):
    mesh, le, te, t_n, swirl = aufbau(bp, kanten, n_blade, n_eta)
    blatt = slice(le, te + 1)
    f_le = np.zeros(n_eta)
    f = np.repeat(f_le[None, :], mesh.shape[0], axis=0)
    print(f"--- Gitter {n_blade}x{n_eta}, {n_harm} Harm.: le={le}, te={te}, "
          f"n_xi={mesh.shape[0]}")

    for it in range(1, max_it + 1):
        f_xi = d1(f, mesh.xi, axis=0)
        f_eta = d1(f, mesh.eta, axis=1)
        t_th = tangential_thickness(t_n, mesh.r, mesh.metric, f_xi, f_eta)
        region = np.zeros(mesh.shape, bool)
        region[blatt] = True
        blk = blockage_factor(t_th, mesh.r, bp.b, blade_region=region)
        mean = solve_mean_flow(mesh, swirl, f, blk, bp.q)
        relax_c = min(1.0, 0.5 + 0.5 * (it - 1) / 9)
        per = solve_periodic(mesh, swirl, f, bp.b, n_harm)

        cxi = mean.c_xi + relax_c * per.c_xi_bl
        m = cxi[blatt]
        i_rel, j = np.unravel_index(np.argmin(m), m.shape)
        i = le + i_rel
        print(f"  it {it:2d} relax_c={relax_c:.2f}  min C_xi={m.min():+9.4f} "
              f"an (xi={i}, eta={j}/{n_eta-1})  "
              f"[mittel {mean.c_xi[i, j]:+8.4f}, period {relax_c * per.c_xi_bl[i, j]:+8.4f}]  "
              f"blk={blk[i, j]:.3f}")
        if m.min() <= 1e-9:
            print("  -> Abbruchzustand erreicht. Eta-Schnitt an der Linie:")
            zeilen = [(jj, mean.c_xi[i, jj], relax_c * per.c_xi_bl[i, jj],
                       blk[i, jj], t_th[i, jj]) for jj in range(n_eta)]
            for jj, cm, cp, b_, tt in zeilen:
                mark = " <---" if cm + cp <= 0 else ""
                print(f"     eta {jj:2d}: mittel {cm:+8.4f}  period {cp:+8.4f}  "
                      f"blk {b_:.3f}  t_theta {tt * 1000:6.1f} mm{mark}")
            return
        # Kammerintegration wie im Original, um die Rueckkopplung zu behalten
        from inverse_design.camber import solve_camber
        f_neu = solve_camber(mesh, swirl, cxi, mean.c_eta + relax_c * per.c_eta_bl,
                             relax_c * per.c_theta_bl, bp.omega, f_le,
                             le_index=le, te_index=te)
        df = f_neu[blatt] - f[blatt]
        df_l2 = float(np.degrees(np.sqrt(np.mean(df**2))))
        df_max = float(np.degrees(np.max(np.abs(df))))
        a = max(0.60 - df_l2**0.6 / 25.0, 0.05)
        b_ = max(0.60 - df_max**0.4 / 10.0, 0.10)
        f = min(a, b_) * f_neu + (1.0 - min(a, b_)) * f
    print("  (kein Abbruch innerhalb der Iterationsgrenze)")


if __name__ == "__main__":
    bp = Betriebspunkt(d_a=2.393, nu=0.569, n_rpm=180.0, h=15.0, q=21.0,
                       b=5, eta_h=0.92)
    kant = Kanten(quelle="spannwinkel", phi_r_grad=(91.3, 70.7, 60.4),
                  hk_anteil=0.42)
    for nb, ne, nh in ((61, 21, 2), (81, 27, 2), (101, 33, 2)):
        iteriere(bp, kant, nb, ne, nh)
        print()
