"""Konstruierte Kontur gegen inverse_design.geometry.build_blade halten."""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HIER = r"C:\Users\Mr.X\Documents\GitHub\Scholz_Czibere\Referenz\_mhn"
sys.path.insert(0, HIER)
sys.path.insert(0, os.path.join(HIER, "..", "..", "src"))
ZIEL = r"C:\Users\Mr.X\AppData\Local\Temp\claude\C--Users-Mr-X-Documents-GitHub-Scholz-Czibere\56b7fd14-99af-421c-bf77-5823fee0a7c7\scratchpad"

import inverse_design as idx  # noqa: E402
from als_curve import auslegung_felder  # noqa: E402

d = auslegung_felder(501, 33)
mesh, erg, le, te = d["mesh"], d["erg"], d["le"], d["te"]

f_xi = idx.d1(erg.f, mesh.xi, axis=0)
f_eta = idx.d1(erg.f, mesh.eta, axis=1)
t_n_voll = np.zeros(mesh.shape)
t_n_voll[le:te + 1] = d["t_n"]
t_th = idx.tangential_thickness(t_n_voll, mesh.r, mesh.metric, f_xi, f_eta)
blade = idx.build_blade(mesh, erg.f, t_th, le, te, n_blades=6)

# eigene Kontur aus der geschriebenen Datei
pfad = os.path.join(HIER, "_curve", "MHN1680_profile.curve")
schnitte, akt, span = [], [], []
for zeile in open(pfad):
    s = zeile.strip()
    if s.startswith("#"):
        if akt:
            schnitte.append(np.asarray(akt))
            akt = []
        span.append(float(s.split("t=")[1]))
    elif s:
        akt.append([float(v) for v in s.split()[:3]])
schnitte.append(np.asarray(akt))

eta = mesh.eta
fig, axes = plt.subplots(2, 3, figsize=(17, 9))
for spalte, ziel_span in enumerate((0.0, 0.5, 1.0)):
    # build_blade: Spalte j des Auslegungsgitters
    j = int(np.argmin(np.abs(eta - ziel_span)))
    rj = blade.r[0, j]
    zb = blade.z[:, j] * 1000.0
    yp = rj * blade.theta_pressure[:, j] * 1000.0
    ys = rj * blade.theta_suction[:, j] * 1000.0

    # eigene Kontur: Schnitt mit passendem span
    k = int(np.argmin(np.abs(np.asarray(span) - ziel_span)))
    xyz = schnitte[k]
    r_e = np.hypot(xyz[:, 0], xyz[:, 1])
    th_e = np.unwrap(np.arctan2(xyz[:, 1], xyz[:, 0]))
    ze, ye = xyz[:, 2], np.mean(r_e) * th_e

    for reihe, (titel, zoom) in enumerate((("gesamt", None), ("Vorderkante", "vk"))):
        ax = axes[reihe, spalte]
        ax.plot(zb, yp, "-", color="#2e86c1", lw=1.2, label="build_blade Druckseite")
        ax.plot(zb, ys, "-", color="#28b463", lw=1.2, label="build_blade Saugseite")
        ax.plot(ze, ye, "-", color="#c0392b", lw=0.8, label="als_curve Kontur")
        ax.set_aspect("equal")
        ax.grid(alpha=0.3, lw=0.4)
        ax.set_title(f"span {ziel_span:.1f}, r = {rj * 1000:.0f} mm, {titel}", fontsize=9)
        if zoom == "vk":
            ax.set_xlim(zb[0] - 12, zb[0] + 45)
            ax.set_ylim(0.5 * (yp[0] + ys[0]) - 28, 0.5 * (yp[0] + ys[0]) + 28)
        if reihe == 0 and spalte == 0:
            ax.legend(fontsize=7)

    # Zahlenabgleich: Umfangsdicke bei festem z
    print(f"\nspan {ziel_span:.1f}, r = {rj * 1000:.1f} mm")
    print(f"  build_blade: z {zb.min():.1f}..{zb.max():.1f} mm, "
          f"Dicke max {np.max(ys - yp):.2f} mm, HK-Dicke {abs(ys[-1] - yp[-1]):.2f} mm")
    print(f"  als_curve  : z {ze.min():.1f}..{ze.max():.1f} mm, "
          f"y {ye.min():.1f}..{ye.max():.1f} mm")

fig.suptitle("als_curve-Kontur gegen build_blade (abgewickelt, mm)")
fig.tight_layout()
fig.savefig(os.path.join(ZIEL, "abgleich.png"), dpi=110)
print(f"\ngeschrieben: {os.path.join(ZIEL, 'abgleich.png')}")
