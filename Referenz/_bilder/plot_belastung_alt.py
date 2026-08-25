"""Belastungsverteilung der bestehenden MHN-Schaufel, aus der Geometrie.

Grundlage: nimmt man an, die Relativstroemung folge der Schaufel (Grenzfall
unendlich vieler Schaufeln), so folgt aus dem Geschwindigkeitsdreieck

    w_theta = C_m * tan(beta)          beta = arctan(r dtheta/dm)
    r*C_theta = r * (omega*r - w_theta)

und daraus die Belastung lambda = -d(r*C_theta)/dmhat.

**Was daraus ablesbar ist und was nicht.** Der Absolutwert ist unzuverlaessig:
die wirkliche Stroemung folgt der Schaufel nicht exakt, und bei 67 Grad
Schaufelwinkel schlaegt eine Minderumlenkung von 5 Grad mit 26 Prozent auf die
Umfangskomponente durch. Der **Verlauf ueber der Sehne** ist dagegen belastbar,
denn eine ueber die Sehne annaehernd gleichmaessige Minderumlenkung verschiebt
das Niveau von beta, nicht seinen Gradienten -- und die Belastung ist gerade
die Ableitung.

Gezeigt wird deshalb beides: der Rohverlauf mit dem Euler-Sollwert als Massstab,
und die auf das Euler-Integral normierte Form, die den Vergleich mit unserer
Parametrisierung erlaubt.
"""

import os
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.signal import savgol_filter  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from plot_entwurf import C, GRID, INK, INK2, MUTED, SURFACE, tidy  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from inverse_design.rtzt import read_rtzt  # noqa: E402

ALT = r"C:\Users\Mr.X\.claude\uploads\003b2307-a817-45f5-bfa9-7735c2acddba\4619fd19-MHN_blade.rtzt"
G = 9.806
# Auslegungspunkt der bestehenden Maschine
N_ALT, H_ALT, Q_ALT = 250.0, 7.0, 11.25


def belastung_alt():
    b = read_rtzt(ALT)
    om = 2 * np.pi * N_ALT / 60
    R = b.radii
    A = np.pi * (R.max() ** 2 - R.min() ** 2)
    cm = Q_ALT / A
    rcu_ein = G * H_ALT / om

    m = b.meridional_arclength()
    out = []
    for k in range(b.n_sections):
        mm = m[k]
        mhat = mm / mm[-1]
        # Umschlingung glaetten, bevor differenziert wird -- beta lebt von der
        # ersten, die Belastung von der zweiten Ableitung
        th = savgol_filter(b.theta[k], 31, 3)
        dth = np.gradient(th, mm)
        beta = np.arctan(R[k] * dth)
        rcu = R[k] * (om * R[k] - cm * np.tan(np.abs(beta)))
        lam = -np.gradient(savgol_filter(rcu, 51, 3), mhat)
        # Die ersten Prozent der Sehne sind nicht auswertbar: dort rundet die
        # Vorderkante ab, dtheta/dm ist eine Kantengroesse und die Annahme
        # schaufelkongruenter Stroemung gilt vor dem Staupunkt ohnehin nicht.
        gut = mhat >= 0.04
        out.append((mhat[gut], rcu[gut], lam[gut]))
    return b, R, rcu_ein, out


def unsere_belastung(n=400):
    """Der im Entwurf verwendete Parametersatz, zum Vergleich."""
    p = [0.150, 0.550, 0.180, 0.200, 0.550, 0.350, 0.350, 0.600, 0.500]
    load = idx.SpanwiseLoading(
        hub=idx.LoadingParameters(p[0], p[1], p[2]),
        mid=idx.LoadingParameters(p[3], p[4], p[5]),
        shroud=idx.LoadingParameters(p[6], p[7], p[8]),
    )
    m = np.linspace(0, 1, n)
    s = np.array([0.0, 0.5, 1.0])
    M, S = np.meshgrid(m, s, indexing="ij")
    return m, load.normalized(M, S, 1.0, axis=0)


def bild():
    b, R, rcu_ein, daten = belastung_alt()
    stationen = [(0, "Nabe", C[0]), (b.n_sections // 2, "Mitte", C[1]),
                 (b.n_sections - 1, "Kranz", C[2])]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 5.4))
    fig.suptitle("Belastungsverteilung der bestehenden MHN-Schaufel",
                 x=0.008, y=0.975, ha="left", fontsize=13.5, fontweight="bold", color=INK)
    fig.text(0.008, 0.925, "aus der Geometrie zurückgerechnet unter der Annahme "
             "schaufelkongruenter Strömung  —  D = 1550 mm, H = 7,0 m, "
             "Q = 11,25 m³/s, n = 250 min⁻¹",
             ha="left", fontsize=9.2, color=INK2)

    ax = axes[0]
    for k, name, col in stationen:
        mhat, rcu, _ = daten[k]
        ax.plot(mhat, rcu, color=col, lw=2.0, label="%s   r = %.3f m" % (name, R[k]))
        ax.annotate(name, xy=(mhat[-1], rcu[-1]), xytext=(4, 0),
                    textcoords="offset points", color=col, fontsize=8.6,
                    va="center", fontweight="bold")
    ax.axhline(rcu_ein, color=MUTED, lw=1.0, ls=(0, (4, 3)))
    ax.axhline(0.0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.text(0.99, rcu_ein + 0.12, "Euler-Soll am Eintritt  %.2f m²/s" % rcu_ein,
            ha="right", color=INK2, fontsize=8.2)
    ax.text(0.02, 0.16, "Euler-Soll am Austritt  0", ha="left",
            color=INK2, fontsize=8.2)
    ax.set_title("① Drall über der Sehne", loc="left", fontsize=10.5,
                 fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("r·c̄$_θ$   [m²/s]")
    ax.set_xlim(0, 1.12), ax.set_ylim(-2.2, 5.2), tidy(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=8.4)

    ax = axes[1]
    for k, name, col in stationen:
        mhat, _, lam = daten[k]
        ax.plot(mhat, lam / np.trapezoid(lam, mhat), color=col, lw=2.0, label=name)
    ax.axhline(0.0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_title("② Belastung, auf Integral 1 normiert", loc="left", fontsize=10.5,
                 fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Meridiankoordinate  m̂")
    ax.set_ylabel("∂(r·c̄$_θ$)/∂m̂   normiert")
    ax.set_xlim(0, 1), ax.set_ylim(-0.5, 2.6), tidy(ax)
    ax.legend(loc="upper left", frameon=False, fontsize=8.6, ncol=3,
              columnspacing=1.4, handlelength=1.6)
    ax.annotate("Nabe vorderlastig,  Kranz hinterlastig", xy=(0.30, 0.055),
                xycoords="axes fraction", color=INK2, fontsize=8.6)

    ax = axes[2]
    m, unser = unsere_belastung()
    for j, (k, name, col) in enumerate(stationen):
        mhat, _, lam = daten[k]
        ax.plot(mhat, lam / np.trapezoid(lam, mhat), color=col, lw=2.0)
        ax.plot(m, unser[:, j], color=col, lw=1.6, ls=(0, (5, 2.5)))
    ax.axhline(0.0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_title("③ Vergleich mit unserer Vorgabe", loc="left", fontsize=10.5,
                 fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("normierte Belastung")
    ax.set_xlim(0, 1), ax.set_ylim(-0.5, 2.6), tidy(ax)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=INK2, lw=2.0, label="bestehende Schaufel"),
                       Line2D([], [], color=INK2, lw=1.6, ls=(0, (5, 2.5)),
                              label="unser Entwurf")],
              loc="upper left", frameon=False, fontsize=8.6)
    ax.annotate("Farben wie ②", xy=(0.72, 0.93), xycoords="axes fraction",
                color=MUTED, fontsize=8.2)

    fig.text(0.008, 0.045,
             "Der **Absolutwert** in ① ist unzuverlässig: die reale Strömung folgt der Schaufel nicht exakt, und bei 67° Schaufelwinkel schlägt eine Minderumlenkung von 5° mit 26 % auf die Umfangs-\n"
             "komponente durch — daher der Austrittsdrall −1,6 m²/s im Mittelschnitt. Der **Verlauf** in ②/③ ist dagegen belastbar: eine über die Sehne gleichmäßige Minderumlenkung verschiebt das\n"
             "Niveau von β, nicht seinen Gradienten — und die Belastung ist gerade die Ableitung. Die ersten 4 % der Sehne sind ausgespart (Vorderkantenrundung).".replace("**", ""),
             ha="left", fontsize=8.3, color=INK2, linespacing=1.7)

    fig.tight_layout(rect=(0, 0.115, 1, 0.885))
    ziel = os.path.join(os.path.dirname(__file__), "5_belastung_bestehend.png")
    fig.savefig(ziel, dpi=200)
    plt.close(fig)
    return ziel, daten, R, rcu_ein


if __name__ == "__main__":
    ziel, daten, R, rcu_ein = bild()
    print("geschrieben:", ziel)
    print("\nDrall am Austritt (schaufelkongruent gerechnet), Euler-Soll = 0:")
    for k, name in ((0, "Nabe"), (len(R) // 2, "Mitte"), (len(R) - 1, "Kranz")):
        print("   %-6s r=%.3f   r*c_theta(HK) = %+.3f m2/s   (%.0f %% von %.3f)"
              % (name, R[k], daten[k][1][-1], 100 * daten[k][1][-1] / rcu_ein, rcu_ein))
