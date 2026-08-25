"""Profilkontur wirklich ansehen: Selbstdurchdringung, Nase, Hinterkante."""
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


def lade_sektionen():
    """Konturen direkt aus der geschriebenen profile.curve lesen."""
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
    if akt:
        schnitte.append(np.asarray(akt))
    return span, schnitte


def abgewickelt(xyz):
    r = np.hypot(xyz[:, 0], xyz[:, 1])
    th = np.unwrap(np.arctan2(xyz[:, 1], xyz[:, 0]))
    return xyz[:, 2], np.mean(r) * th, np.mean(r)


def schneidet_sich(z, y, schritt=1):
    """Grobe Selbstdurchdringungspruefung ueber Segmentpaare."""
    p = np.column_stack([z, y])
    n = p.shape[0]
    treffer = []
    for i in range(0, n, schritt):
        a, b = p[i], p[(i + 1) % n]
        for j in range(i + 2, n, schritt):
            if (j + 1) % n == i:
                continue
            c, d = p[j], p[(j + 1) % n]
            r1, r2 = b - a, d - c
            nen = r1[0] * r2[1] - r1[1] * r2[0]
            if abs(nen) < 1e-14:
                continue
            t = ((c[0] - a[0]) * r2[1] - (c[1] - a[1]) * r2[0]) / nen
            u = ((c[0] - a[0]) * r1[1] - (c[1] - a[1]) * r1[0]) / nen
            if 0 < t < 1 and 0 < u < 1:
                treffer.append((i, j))
    return treffer


span, schnitte = lade_sektionen()
print(f"{len(schnitte)} Schnitte gelesen")

fig, axes = plt.subplots(3, 3, figsize=(17, 13))
for reihe, k in enumerate((0, len(schnitte) // 2, len(schnitte) - 1)):
    z, y, r = abgewickelt(schnitte[k])
    tr = schneidet_sich(z, y, schritt=2)
    print(f"\nSchnitt {k} (span {span[k]:.3f}, r {r:.1f} mm), {z.size} Punkte")
    print(f"  z {z.min():.1f}..{z.max():.1f}   y {y.min():.1f}..{y.max():.1f}")
    print(f"  Selbstdurchdringungen (grob): {len(tr)}")
    if tr:
        print(f"    z. B. Segment {tr[0][0]} mit {tr[0][1]}")
    # Bogenlaenge und kleinste Abstaende
    d = np.hypot(np.diff(z, append=z[0]), np.diff(y, append=y[0]))
    print(f"  Punktabstand min {d.min():.4f} mm  max {d.max():.3f} mm")
    ent = np.where(d < 1e-6)[0]
    if ent.size:
        print(f"  {ent.size} entartete Segmente (Abstand < 1e-6)")

    for spalte, (titel, grenzen) in enumerate((
            ("gesamt", None),
            ("Vorderkante", "vk"),
            ("Hinterkante", "hk"))):
        ax = axes[reihe, spalte]
        ax.plot(z, y, "-", lw=0.7, color="#c0392b")
        ax.plot(z, y, ".", ms=1.5, color="#2c3e50")
        ax.set_aspect("equal")
        ax.set_title(f"r = {r:.0f} mm, {titel}", fontsize=9)
        if grenzen == "vk":
            i0 = int(np.argmin(z))
            ax.set_xlim(z[i0] - 6, z[i0] + 25)
            ax.set_ylim(y[i0] - 16, y[i0] + 16)
        elif grenzen == "hk":
            i0 = int(np.argmax(z))
            ax.set_xlim(z[i0] - 25, z[i0] + 6)
            ax.set_ylim(y[i0] - 16, y[i0] + 16)
        ax.grid(alpha=0.3, lw=0.4)

fig.suptitle("MHN-1680 Profilkonturen aus MHN1680_profile.curve (abgewickelt, mm)")
fig.tight_layout()
fig.savefig(os.path.join(ZIEL, "profile.png"), dpi=110)
print(f"\ngeschrieben: {os.path.join(ZIEL, 'profile.png')}")
