"""Eine Schaufel in drei Ansichten."""

import os
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from plot_entwurf import C, GRID, INK, INK2, MUTED, SURFACE, entwurf, tidy  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402


def dreiansicht(d):
    mesh, erg, le, te, B = d["mesh"], d["erg"], d["le"], d["te"], d["B"]
    blade = idx.build_blade(mesh, erg.f, d["t_th"], le, te, n_blades=B)
    n_eta = blade.r.shape[1]
    stationen = [(0, "Nabe", C[0]), (n_eta // 2, "Mitte", C[1]), (n_eta - 1, "Kranz", C[2])]

    fig = plt.figure(figsize=(13.4, 5.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.0, 1.30], wspace=0.30)
    fig.suptitle("Eine Schaufel in drei Ansichten", x=0.008, y=0.985,
                 ha="left", fontsize=13, fontweight="bold", color=INK)
    fig.text(0.008, 0.928, "Axiallaufrad, 13 Schaufeln, H = 4,6 m, Q = 4,0 m³/s — "
             "aus der Belastungsvorgabe erzeugte Geometrie",
             ha="left", fontsize=9, color=INK2)

    # ---------------------------------------------------------- Meridianschnitt
    ax = fig.add_subplot(gs[0, 0])
    ax.plot(mesh.z[:, 0], mesh.r[:, 0], color=MUTED, lw=1.2)
    ax.plot(mesh.z[:, -1], mesh.r[:, -1], color=MUTED, lw=1.2)
    ax.fill(
        np.concatenate([blade.z[0], blade.z[:, -1], blade.z[-1][::-1], blade.z[:, 0][::-1]]),
        np.concatenate([blade.r[0], blade.r[:, -1], blade.r[-1][::-1], blade.r[:, 0][::-1]]),
        color=C[0], alpha=0.13, lw=0,
    )
    ax.plot(blade.z[0], blade.r[0], color=C[1], lw=2.2)
    ax.plot(blade.z[-1], blade.r[-1], color=C[1], lw=2.2)
    for j, name, col in stationen:
        ax.plot(blade.z[:, j], blade.r[:, j], color=col, lw=1.6)
        ax.annotate(name, xy=(blade.z[-1, j], blade.r[-1, j]), xytext=(6, 0),
                    textcoords="offset points", color=col, fontsize=8.5,
                    fontweight="bold", va="center")
    ax.annotate("Eintrittskante", xy=(blade.z[0, n_eta // 2], blade.r[0, n_eta // 2]),
                xytext=(-6, 0), textcoords="offset points", color=C[1],
                fontsize=8.5, fontweight="bold", ha="right", va="center")
    ax.set_title("① Meridianschnitt", pad=8)
    ax.set_xlabel("z   [m]"), ax.set_ylabel("r   [m]")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(mesh.z.min() - 0.01, mesh.z.max() + 0.10)
    ax.set_ylim(mesh.r.min() - 0.02, mesh.r.max() + 0.02)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.annotate("Schaufel", xy=(0.5, 0.55), xycoords="axes fraction", color=INK2,
                fontsize=9, ha="center", style="italic")

    # ---------------------------------------------------------- Axialprojektion
    ax = fig.add_subplot(gs[0, 1])
    th = np.linspace(0, 2 * np.pi, 200)
    for rad in (mesh.r[0, 0], mesh.r[0, -1]):
        ax.plot(rad * np.cos(th), rad * np.sin(th), color=GRID, lw=1.2)
    # Vorder- und Hinterkante verbinden die Schnitte
    for kante, stil in ((0, "-"), (-1, "-")):
        ax.plot(blade.r[kante] * np.cos(blade.theta_camber[kante]),
                blade.r[kante] * np.sin(blade.theta_camber[kante]),
                color=MUTED, lw=1.4, ls=stil)
    # Die drei Zylinderschnitte als geschlossene Profile -- in der Projektion
    # liegen Druck- und Saugseite dicht beieinander, die Flaeche dazwischen ist
    # der Schaufelquerschnitt.
    for j, name, col in stationen:
        r_j = blade.r[:, j]
        xp, yp = r_j * np.cos(blade.theta_pressure[:, j]), r_j * np.sin(blade.theta_pressure[:, j])
        xs, ys = r_j * np.cos(blade.theta_suction[:, j]), r_j * np.sin(blade.theta_suction[:, j])
        ax.fill(np.concatenate([xp, xs[::-1]]), np.concatenate([yp, ys[::-1]]),
                color=col, alpha=0.45, lw=0)
        ax.plot(np.concatenate([xp, xs[::-1], xp[:1]]),
                np.concatenate([yp, ys[::-1], yp[:1]]), color=col, lw=2.0)
        # Beschriftung radial nach aussen versetzt, damit sie die Kurven nicht trifft
        richtung = np.array([xs[-1], ys[-1]])
        richtung = richtung / np.hypot(*richtung)
        ax.annotate(name, xy=(xs[-1], ys[-1]),
                    xytext=(14 * richtung[0], 14 * richtung[1]),
                    textcoords="offset points", color=col, fontsize=8.5,
                    fontweight="bold", ha="center", va="center")
    ax.set_title("② Axialprojektion — Blick längs der Achse", pad=8)
    ax.set_xlabel("x   [m]"), ax.set_ylabel("y   [m]")
    ax.set_aspect("equal", adjustable="box"), tidy(ax, grid_axis="both")
    ax.annotate("an der Hinterkante eilt die Nabe\ndem Kranz um 29,6° voraus",
                xy=(0.03, 0.14), xycoords="axes fraction", color=INK2, fontsize=8.2,
                va="top")

    # ------------------------------------------------- abgewickelte Schnitte
    ax = fig.add_subplot(gs[0, 2])
    for j, name, col in stationen:
        dr = np.diff(blade.r[:, j])
        dz = np.diff(blade.z[:, j])
        m = np.concatenate([[0.0], np.cumsum(np.hypot(dr, dz))])
        r_j = blade.r[:, j]
        u_p = r_j * (blade.theta_pressure[:, j] - blade.theta_camber[0, j])
        u_s = r_j * (blade.theta_suction[:, j] - blade.theta_camber[0, j])
        u_c = r_j * (blade.theta_camber[:, j] - blade.theta_camber[0, j])
        ax.fill(np.concatenate([m, m[::-1]]), np.concatenate([u_p, u_s[::-1]]),
                color=col, alpha=0.18, lw=0)
        ax.plot(m, u_p, color=col, lw=1.8)
        ax.plot(m, u_s, color=col, lw=1.8)
        ax.plot(m, u_c, color=col, lw=0.9, ls=(0, (5, 3)))
        ax.annotate(name, xy=(m[-1], u_c[-1]), xytext=(7, 0), textcoords="offset points",
                    color=col, fontsize=8.5, fontweight="bold", va="center")
    ax.set_title("③ Abgewickelte Zylinderschnitte — die Profile", pad=8)
    ax.set_xlabel("Meridianbogenlänge  m   [m]")
    ax.set_ylabel("Umfangsrichtung  r·(θ − θ$_{VK}$)   [m]")
    ax.set_aspect("equal"), tidy(ax, grid_axis="both")
    ax.set_xlim(-0.01, None)
    ax.annotate("wahre Profilform: Wölbung und Dicke\nmaßstäblich, Sehnen an der "
                "Vorderkante ausgerichtet",
                xy=(0.02, 0.05), xycoords="axes fraction", color=INK2, fontsize=8.2)

    fig.savefig(os.path.join(os.path.dirname(__file__), "4_dreiansicht.png"),
                dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    dreiansicht(entwurf())
    print("fertig")
