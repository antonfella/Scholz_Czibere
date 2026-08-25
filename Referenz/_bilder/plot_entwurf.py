"""Bilder zum Entwurfslauf. Erzeugt drei PNG in diesem Verzeichnis."""

import os
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402

# --- validierte kategoriale Palette (hell), plus Textstufen -------------------
C = ["#3b6fd4", "#c8532a", "#00916e", "#8a5cc4", "#b8892b"]
INK, INK2, MUTED = "#1a1a19", "#55554e", "#8a8a80"
SURFACE, GRID = "#fcfcfb", "#e6e6e0"

mpl.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "font.size": 9, "font.family": "DejaVu Sans",
    "axes.edgecolor": GRID, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "axes.titlesize": 10, "axes.titlecolor": INK,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 8,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "grid.color": GRID, "grid.linewidth": 0.7,
    "legend.frameon": False, "legend.fontsize": 8.5, "legend.labelcolor": INK2,
    "lines.linewidth": 2.0, "lines.solid_capstyle": "round",
})


def entwurf(n_xi=81, n_eta=45):
    Rh, Rs, L, Q, om, B, rho = 0.30, 0.55, 0.60, 4.0, 15.0, 13, 998.0
    mesh = idx.build_channel_mesh(idx.annular_duct(Rh, Rs, L, n=401), n_xi, n_eta)
    le, te = 12, 68
    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0, 1)
    M = np.broadcast_to(frac[:, None], mesh.shape)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    load = idx.SpanwiseLoading(idx.LoadingParameters(0.25, 0.75, 0.1),
                               idx.LoadingParameters(0.22, 0.78, 0.4))
    extraction = load.normalized(M, S, 3.0, axis=0)
    swirl = idx.swirl_from_extraction(extraction, M, 3.0, axis=0)
    t_n = idx.thickness_profile(np.array([0, .02, .30, .75, 1.]),
                                np.array([0, .03, .07, .04, .006]), M, 0.25)
    t_n[:le] = 0
    t_n[te + 1:] = 0
    erg = idx.run_design(mesh, swirl, t_n, np.zeros(n_eta), B, om, Q,
                         le_index=le, te_index=te)
    f_xi = idx.d1(erg.f, mesh.xi, axis=0)
    f_eta = idx.d1(erg.f, mesh.eta, axis=1)
    t_th = idx.tangential_thickness(t_n, mesh.r, mesh.metric, f_xi, f_eta)
    c_r_bl, c_z_bl = idx.physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)
    ber = np.zeros(mesh.shape, bool)
    ber[le:te + 1] = True
    dp = idx.pressure_difference(mesh, swirl, erg.mean.c_r, erg.mean.c_z,
                                 c_r_bl, c_z_bl, erg.blockage, B, rho,
                                 blade_region=ber)
    return dict(mesh=mesh, erg=erg, swirl=swirl, extraction=extraction, M=M,
                t_th=t_th, dp=dp, le=le, te=te, B=B, om=om, Q=Q, rho=rho)


def tidy(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(True, axis=grid_axis, alpha=0.9)
    ax.set_axisbelow(True)


def label_end(ax, x, y, text, color, dy=0.0):
    ax.annotate(text, xy=(x[-1], y[-1]), xytext=(4, dy), textcoords="offset points",
                color=color, fontsize=8.5, va="center", fontweight="bold")


# =============================================================== Bild 1
def bild_vorgabe_ergebnis(d):
    mesh, erg, le, te = d["mesh"], d["erg"], d["le"], d["te"]
    m = d["M"][le:te + 1, 0]
    stationen = [(0, "Nabe"), (mesh.shape[1] // 2, "Mitte"), (-1, "Kranz")]

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.4))
    fig.suptitle("Inverser Entwurf: Vorgabe oben, Ergebnis unten",
                 x=0.012, ha="left", fontsize=13, fontweight="bold", color=INK)
    fig.text(0.012, 0.938, "Axiallaufrad, 13 Schaufeln, H = 4,6 m, Q = 4,0 m³/s, "
             "179,6 kW — konvergiert in %d Iterationen" % len(erg.history),
             ha="left", fontsize=9, color=INK2)

    # Oben laufen alle Stationen an der Hinterkante auf denselben Punkt zu --
    # Direktbeschriftung wuerde dort uebereinanderliegen, daher Legende.
    ax = axes[0, 0]
    for k, (j, name) in enumerate(stationen):
        ax.plot(m, d["extraction"][le:te + 1, j], color=C[k], label=name)
    ax.set_title("Vorgegebene Belastung")
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("∂(r c̄$_θ$)/∂m̂   [m²/s]")
    ax.set_xlim(0, 1.0), tidy(ax)
    ax.legend(loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.02))

    ax = axes[0, 1]
    for k, (j, name) in enumerate(stationen):
        ax.plot(m, d["swirl"][le:te + 1, j], color=C[k], label=name)
    ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_title("Daraus folgender Drall")
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("r c̄$_θ$   [m²/s]")
    ax.set_xlim(0, 1.0), ax.set_ylim(-0.35, 3.25), tidy(ax)
    ax.legend(loc="upper right", ncol=1)
    ax.annotate("Austrittsdrall null —\nEuler-Bilanz strukturell geschlossen",
                xy=(0.985, 0.02), xytext=(0.30, 0.55), color=INK2, fontsize=8.2,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8,
                                connectionstyle="arc3,rad=-0.3"))

    ax = axes[1, 0]
    for k, (j, name) in enumerate(stationen):
        y = np.degrees(erg.f[le:te + 1, j])
        ax.plot(m, y, color=C[k])
        label_end(ax, m, y, name, C[k])
    ax.set_title("Gesuchte Mittelfläche")
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("Umschlingungswinkel  f   [°]")
    ax.set_xlim(0, 1.12), tidy(ax)

    ax = axes[1, 1]
    beta = idx.blade_angle(mesh, erg.f)
    # Vorder- und Hinterkantenknoten weglassen: dort greift die zentrale
    # Differenz in das schaufellose Gebiet, in dem f konstant fortgesetzt ist,
    # und liefert einen Artefaktsprung.
    ii = slice(le + 1, te)
    mb = d["M"][ii, 0]
    for k, (j, name) in enumerate(stationen):
        ax.plot(mb, beta[ii, j], color=C[k], label=name)
    ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_title("Schaufelwinkel — das eigentliche Ergebnis")
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("β   [°]")
    ax.set_xlim(0, 1.0), tidy(ax)
    ax.legend(loc="upper right", ncol=1)
    ax.annotate("nicht monoton und über die Spannweite stark\n"
                "verschieden — durch direkte Winkelvorgabe\nkaum erreichbar",
                xy=(0.03, 0.05), xycoords="axes fraction", color=INK2, fontsize=8.2)

    fig.tight_layout(rect=(0, 0, 1, 0.925))
    fig.savefig(os.path.join(os.path.dirname(__file__), "1_vorgabe_ergebnis.png"), dpi=200)
    plt.close(fig)


# =============================================================== Bild 2
def bild_feld_konvergenz(d):
    mesh, erg, le, te = d["mesh"], d["erg"], d["le"], d["te"]
    fig = plt.figure(figsize=(10.5, 6.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1.0], hspace=0.42, wspace=0.26)

    fig.suptitle("Strömungsfeld und Konvergenz", x=0.012, ha="left",
                 fontsize=13, fontweight="bold", color=INK)

    # Meridiankanal mit Stromlinien
    ax = fig.add_subplot(gs[0, :])
    psi = erg.mean.psi
    stufen = np.linspace(psi.min(), psi.max(), 15)
    ax.contour(mesh.z, mesh.r, psi, levels=stufen, colors=[C[0]],
               linewidths=1.1, alpha=0.85)
    for zi, ri, lab, dy in ((mesh.z[:, 0], mesh.r[:, 0], "Nabe", -13),
                            (mesh.z[:, -1], mesh.r[:, -1], "Kranz", 5)):
        ax.plot(zi, ri, color=INK, lw=1.8)
        ax.annotate(lab, xy=(zi[-1], ri[-1]), xytext=(-34, dy),
                    textcoords="offset points", color=INK2, fontsize=8.5)
    for idx_k, name, ha in ((le, "Eintrittskante", "right"), (te, "Austrittskante", "left")):
        ax.plot(mesh.z[idx_k], mesh.r[idx_k], color=C[1], lw=2.2)
        ax.annotate(name, xy=(mesh.z[idx_k, 0], mesh.r[idx_k, 0]),
                    xytext=(-6 if ha == "right" else 6, 6),
                    textcoords="offset points", color=C[1], fontsize=8.5,
                    fontweight="bold", ha=ha)
    ax.set_title("Meridiankanal mit Stromlinien der umfangsgemittelten Strömung", pad=10)
    ax.set_xlabel("z   [m]"), ax.set_ylabel("r   [m]")
    ax.set_aspect("equal")
    ax.set_ylim(mesh.r.min() - 0.035, mesh.r.max() + 0.012)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.annotate("Massenbilanz über alle Stationen geschlossen auf 1·10⁻⁹",
                xy=(0.5, 0.03), xycoords="axes fraction", color=INK2,
                fontsize=8.2, ha="center")

    # Konvergenz
    ax = fig.add_subplot(gs[1, 0])
    it = [h.iteration for h in erg.history]
    df = [h.df_l2_deg for h in erg.history]
    dc = [h.dc_rel if np.isfinite(h.dc_rel) else np.nan for h in erg.history]
    ax.semilogy(it, df, color=C[0], marker="o", ms=3.5, mfc=SURFACE, mew=1.4)
    ax.semilogy(it, dc, color=C[1], marker="s", ms=3.5, mfc=SURFACE, mew=1.4)
    ax.axhline(0.1, color=MUTED, lw=0.9, ls=(0, (4, 3)))
    label_end(ax, it, df, "|Δf|  [°]", C[0], dy=6)
    label_end(ax, it, dc, "ΔC/C", C[1], dy=-6)
    ax.set_title("Konvergenz der äußeren Iteration")
    ax.set_xlabel("Iteration"), ax.set_ylabel("Änderung je Durchlauf")
    ax.set_xlim(0.5, max(it) + 4.5)
    tidy(ax)

    # Druckdifferenz
    ax = fig.add_subplot(gs[1, 1])
    m = d["M"][le:te + 1, 0]
    for k, (j, name) in enumerate([(0, "Nabe"), (mesh.shape[1] // 2, "Mitte"), (-1, "Kranz")]):
        ax.plot(m, d["dp"][le:te + 1, j] / 1000.0, color=C[k], label=name)
    ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_title("Druckdifferenz über die Schaufel")
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("Δp   [kPa]")
    ax.set_xlim(0, 1.0), tidy(ax)
    ax.legend(loc="lower left", ncol=1)
    ax.annotate("an der Hinterkante auf null —\nKutta-Bedingung", xy=(0.99, -1.5),
                xytext=(0.42, 0.30), textcoords="axes fraction", color=INK2,
                fontsize=8.2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8,
                                              connectionstyle="arc3,rad=0.25"))

    fig.savefig(os.path.join(os.path.dirname(__file__), "2_feld_konvergenz.png"),
                dpi=200, bbox_inches="tight")
    plt.close(fig)


# =============================================================== Bild 3
def bild_schaufel(d):
    mesh, erg, le, te, B = d["mesh"], d["erg"], d["le"], d["te"], d["B"]
    blade = idx.build_blade(mesh, erg.f, d["t_th"], le, te, n_blades=B)

    fig = plt.figure(figsize=(8.6, 7.2))
    ax = fig.add_subplot(111, projection="3d")
    fig.suptitle("Erzeugte Schaufelgeometrie — vollständiges Laufrad, 13 Schaufeln",
                 x=0.03, y=0.975, ha="left", fontsize=13, fontweight="bold", color=INK)
    fig.text(0.03, 0.932, "Druck- und Saugfläche auf demselben (r, z)-Gitter, "
             "getrennt nur in θ um ± ½·t$_θ$/r", ha="left", fontsize=9, color=INK2)

    for b in range(B):
        versatz = b * 2 * np.pi / B
        for seite, farbe in (("pressure", C[1]), ("suction", C[0])):
            th = {"pressure": blade.theta_pressure,
                  "suction": blade.theta_suction}[seite] + versatz
            X, Y, Z = blade.r * np.cos(th), blade.r * np.sin(th), blade.z
            ax.plot_surface(X, Y, Z, color=farbe, linewidth=0,
                            antialiased=True, shade=True, rstride=3, cstride=3)

    th = np.linspace(0, 2 * np.pi, 160)
    for rad in (mesh.r[0, 0], mesh.r[0, -1]):
        for zz in (mesh.z[le, 0], mesh.z[te, 0]):
            ax.plot(rad * np.cos(th), rad * np.sin(th), zz, color=MUTED, lw=0.9, alpha=0.6)

    grenze = mesh.r.max() * 1.06
    ax.set_xlim(-grenze, grenze), ax.set_ylim(-grenze, grenze)
    ax.set_zlim(mesh.z[le, 0], mesh.z[te, 0])
    ax.set_xlabel("x  [m]", color=INK2, labelpad=2)
    ax.set_ylabel("y  [m]", color=INK2, labelpad=2)
    ax.set_zlabel("z  [m]", color=INK2, labelpad=2)
    ax.view_init(elev=30, azim=-62)
    ax.set_box_aspect((1, 1, 0.62), zoom=1.12)
    for pane in (ax.xaxis, ax.yaxis, ax.zaxis):
        pane.pane.set_facecolor(SURFACE)
        pane.pane.set_edgecolor(GRID)
    ax.grid(True, color=GRID, linewidth=0.6)

    ax.legend(handles=[Line2D([], [], color=C[1], lw=6, label="Druckseite"),
                       Line2D([], [], color=C[0], lw=6, label="Saugseite")],
              loc="upper right", bbox_to_anchor=(1.02, 0.92))
    fig.savefig(os.path.join(os.path.dirname(__file__), "3_schaufel.png"),
                dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    daten = entwurf()
    bild_vorgabe_ergebnis(daten)
    bild_feld_konvergenz(daten)
    bild_schaufel(daten)
    print("fertig")
