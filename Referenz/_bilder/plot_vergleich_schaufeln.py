"""Entworfene Schaufel MHN-1680 gegen die bestehende MHN-Schaufel.

Beide Geometrien liegen als `.rtzt` in derselben Konvention vor -- die
Ausgabedatei des Entwurfs wurde bewusst so geschrieben. Verglichen wird deshalb
unmittelbar, ohne Umrechnung; die bestehende Schaufel wird lediglich von
D_a = 1550 mm auf 1680 mm hochskaliert.

**Was gleich ist und was nicht.** Kantenlage, Sehnenlaengen und
Dickenverteilung des Entwurfs sind von der bestehenden Schaufel uebernommen
(`auslegung.gitter_und_vorgaben`). Der Unterschied liegt damit ausschliesslich
in der **Woelbung** -- genau der Groesse, die das Inversverfahren erzeugt. Der
Vergleich ist dadurch sauber: was man sieht, ist der Beitrag des Verfahrens,
nicht ein Nebeneffekt geaenderter Dicke oder Sehne.
"""

import os
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from plot_entwurf import C, GRID, INK, INK2, MUTED, tidy  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
from inverse_design.rtzt import read_rtzt  # noqa: E402

ALT = r"C:\Users\Mr.X\.claude\uploads\003b2307-a817-45f5-bfa9-7735c2acddba\4619fd19-MHN_blade.rtzt"
NEU = os.path.join(os.path.dirname(__file__), "..", "_mhn", "MHN1680_inverse.rtzt")

# Farbe = Schaufel (die verglichene Groesse), nicht Station
C_NEU, C_ALT = C[0], C[1]
STIL_NEU, STIL_ALT = dict(lw=2.0, ls="-"), dict(lw=1.7, ls=(0, (5, 2.5)))


def laden():
    alt = read_rtzt(ALT)
    alt = alt.scaled(0.840 / alt.radii.max())     # auf D_a = 1680 mm
    neu = read_rtzt(NEU)
    return neu, alt


def profil(b, k):
    """Abgewickelter Zylinderschnitt: Skelett und Kontur in (m, r*dtheta)."""
    r = b.radii[k]
    m = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(b.r[k]), np.diff(b.z[k])))])
    u = r * (b.theta[k] - b.theta[k, 0])
    # Normale auf das Skelett; die Dicke steht senkrecht darauf
    dm, du = np.gradient(m), np.gradient(u)
    L = np.hypot(dm, du)
    nx, ny = -du / L, dm / L
    t = 0.5 * b.thickness[k]
    return m, u, (m + t * nx, u + t * ny), (m - t * nx, u - t * ny)


def winkel(b, k):
    """Schaufelwinkel gegen die Meridianrichtung, Betrag in Grad."""
    r = b.radii[k]
    m = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(b.r[k]), np.diff(b.z[k])))])
    return m / m[-1], np.degrees(np.abs(np.arctan(r * np.gradient(b.theta[k], m))))


def bild():
    neu, alt = laden()
    st = [("Nabe", 0.0), ("Mitte", 0.5), ("Kranz", 1.0)]

    def index(b, s):
        sp = (b.radii - b.radii.min()) / (b.radii.max() - b.radii.min())
        return int(np.argmin(np.abs(sp - s)))

    fig = plt.figure(figsize=(14.0, 9.4))
    gs = fig.add_gridspec(2, 3, hspace=0.34, wspace=0.28, height_ratios=[1.0, 0.95],
                          left=0.055, right=0.985, top=0.885, bottom=0.145)
    fig.suptitle("Entworfene Schaufel MHN-1680 gegen die bestehende Schaufel",
                 x=0.007, y=0.982, ha="left", fontsize=14, fontweight="bold", color=INK)
    fig.text(0.007, 0.947, "beide auf D$_a$ = 1680 mm — Kantenlage, Sehnenlängen und "
             "Dickenverteilung sind übernommen, verglichen wird also allein die Wölbung",
             ha="left", fontsize=9.4, color=INK2)

    legende = [Line2D([], [], color=C_NEU, **STIL_NEU, label="Entwurf MHN-1680 (invers)"),
               Line2D([], [], color=C_ALT, **STIL_ALT, label="bestehende Schaufel (skaliert)")]
    fig.legend(handles=legende, loc="upper right", bbox_to_anchor=(0.995, 0.995),
               frameon=False, fontsize=9.6, ncol=1)

    # ------------------------------------------------------- ① Meridianschnitt
    ax = fig.add_subplot(gs[0, 0])
    for b, col, stil in ((neu, C_NEU, STIL_NEU), (alt, C_ALT, STIL_ALT)):
        ax.plot(b.z[:, 0], b.radii, color=col, **stil)
        ax.plot(b.z[:, -1], b.radii, color=col, **stil)
    for rad, lbl in ((neu.radii.min(), "Nabe"), (neu.radii.max(), "Kranz")):
        ax.axhline(rad, color=GRID, lw=1.2)
        ax.annotate(lbl, xy=(0.01, rad), xycoords=("axes fraction", "data"),
                    xytext=(0, 4), textcoords="offset points", color=MUTED, fontsize=8.2)
    ax.annotate("Vorderkante", xy=(neu.z[13, 0], neu.radii[13]), xytext=(9, 0),
                textcoords="offset points", color=INK2, fontsize=8.4, va="center")
    ax.annotate("Hinterkante", xy=(neu.z[13, -1], neu.radii[13]), xytext=(9, 0),
                textcoords="offset points", color=INK2, fontsize=8.4, va="center")
    # Die Datei laeuft in -z; die Stroemung geht also nach links
    r_pf = 0.5 * (neu.radii.min() + neu.radii.max())
    ax.annotate("", xy=(neu.z.min() - 0.02, r_pf), xytext=(neu.z.max() + 0.02, r_pf),
                arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.3, shrinkA=0, shrinkB=0))
    ax.annotate("Strömung", xy=(neu.z.mean(), r_pf), xytext=(0, 6),
                textcoords="offset points", color=MUTED, fontsize=8.2, ha="center")
    ax.set_title("① Meridianschnitt — die Kanten decken sich", loc="left",
                 fontsize=10.5, fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("z   [m]"), ax.set_ylabel("r   [m]")
    ax.set_aspect("equal", adjustable="datalim"), tidy(ax)

    # ----------------------------------------------------- ② Axialprojektion
    ax = fig.add_subplot(gs[0, 1])
    ph = np.linspace(np.radians(-85), np.radians(10), 200)
    for rad in (neu.radii.min(), neu.radii.max()):
        ax.plot(rad * np.cos(ph), rad * np.sin(ph), color=GRID, lw=1.2)
    for b, col, stil in ((neu, C_NEU, STIL_NEU), (alt, C_ALT, STIL_ALT)):
        th0 = b.theta[:, 0]
        for kante in (0, -1):
            ax.plot(b.radii * np.cos(b.theta[:, kante] - th0),
                    b.radii * np.sin(b.theta[:, kante] - th0), color=col, lw=1.1, alpha=0.6)
        for k in (0, b.n_sections // 2, b.n_sections - 1):
            t = b.theta[k] - b.theta[k, 0]
            ax.plot(b.radii[k] * np.cos(t), b.radii[k] * np.sin(t), color=col, **stil)
    for name, s in st:
        j = index(neu, s)
        t = neu.theta[j, -1] - neu.theta[j, 0]
        e = np.array([np.cos(t), np.sin(t)])
        ax.annotate(name, xy=tuple(neu.radii[j] * e), xytext=tuple(15 * e),
                    textcoords="offset points", color=INK2, fontsize=8.5,
                    ha="center", va="center")
    ax.set_title("② Axialprojektion — Umschlingung", loc="left",
                 fontsize=10.5, fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("x   [m]"), ax.set_ylabel("y   [m]")
    ax.set_aspect("equal"), tidy(ax, grid_axis="both")
    ax.set_xlim(-0.12, 0.95), ax.set_ylim(-0.95, 0.16)
    ax.annotate("Vorderkanten aufeinander gelegt,\ndaher fächert nur die Hinterkante auf",
                xy=(0.03, 0.06), xycoords="axes fraction", color=INK2, fontsize=8.3)

    # ------------------------------------------------------- ③ Schaufelwinkel
    ax = fig.add_subplot(gs[0, 2])
    # Kantenrundung ausblenden: dort ist dtheta/dm eine Kanten-, keine Profilgroesse
    for b, col, stil in ((neu, C_NEU, STIL_NEU), (alt, C_ALT, STIL_ALT)):
        for name, s in st:
            mh, be = winkel(b, index(b, s))
            g = (mh >= 0.04) & (mh <= 0.96)
            ax.plot(mh[g], be[g], color=col, **stil)
    for name, s in st:
        mh, be = winkel(neu, index(neu, s))
        ax.annotate(name, xy=(0.42, np.interp(0.42, mh, be)), xytext=(0, 8),
                    textcoords="offset points", color=INK2, fontsize=8.5, ha="center")
    ax.set_title("③ Schaufelwinkel gegen die Meridianrichtung", loc="left",
                 fontsize=10.5, fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Meridiankoordinate  m̂"), ax.set_ylabel("|β|   [°]")
    ax.set_xlim(0, 1), tidy(ax)
    ax.annotate("an der Hinterkante bleibt der Entwurf\nim Mittelschnitt 5,3°, am Kranz 2,3°\n"
                "unter der bestehenden Schaufel",
                xy=(0.38, 0.045), xycoords="axes fraction", color=INK2, fontsize=8.3)

    # ------------------------------------------- ④⑤⑥ abgewickelte Schnitte
    for i, (name, s) in enumerate(st):
        ax = fig.add_subplot(gs[1, i])
        for b, col, stil, fa in ((neu, C_NEU, STIL_NEU, 0.16), (alt, C_ALT, STIL_ALT, 0.10)):
            k = index(b, s)
            m, u, (mp, up), (ms, us) = profil(b, k)
            ax.fill(np.concatenate([mp, ms[::-1]]), np.concatenate([up, us[::-1]]),
                    color=col, alpha=fa, lw=0)
            ax.plot(np.concatenate([mp, ms[::-1], mp[:1]]),
                    np.concatenate([up, us[::-1], up[:1]]), color=col, **stil)
        ax.set_title("%s %s — r = %.3f m" % ("④⑤⑥"[i], name, neu.radii[index(neu, s)]),
                     loc="left", fontsize=10.5, fontweight="bold", color=INK, pad=9)
        ax.set_xlabel("Meridianbogenlänge  m   [m]")
        if i == 0:
            ax.set_ylabel("Umfangsrichtung  r·(θ − θ$_{VK}$)   [m]")
        ax.set_aspect("equal"), tidy(ax, grid_axis="both")

    fig.text(0.007, 0.012,
             "An Nabe und Kranz liegen die beiden Schaufeln nahe beieinander — Umschlingung −67,2° gegen −64,9° und −57,1° gegen −56,7°. Der Entwurf reproduziert die gebaute Maschine dort auf 2,3° bzw. 0,4°,\n"
             "ohne jede Kalibrierung, allein aus der Belastungsvorgabe. Im Mittelschnitt bleibt er um 6,3° zurück (−63,0° gegen −69,3°). Das ist kein Fehler, sondern die empirische Minderumlenkungs-Zugabe der\n"
             "alten Schaufel: ein direktes Entwurfsverfahren muss sie aufschlagen, das Inversverfahren erzwingt stattdessen, dass die Strömung der Schaufel folgt, und rechnet die Wirkung der endlichen Schaufel-\n"
             "zahl explizit aus. Auslegung mit η$_h$ = 0,92, also r·c̄$_θ$ = 2,2399 m²/s am Eintritt. Erst die CFD entscheidet, welche der beiden Annahmen näher an der Wirklichkeit liegt.",
             ha="left", va="bottom", fontsize=8.5, color=INK2, linespacing=1.8)

    ziel = os.path.join(os.path.dirname(__file__), "6_vergleich_schaufeln.png")
    fig.savefig(ziel, dpi=190)
    plt.close(fig)
    return ziel, neu, alt, st, index


if __name__ == "__main__":
    ziel, neu, alt, st, index = bild()
    print("geschrieben:", ziel)
    print("\n  Station    r [m]  | Umschlingung Entwurf / bestehend | beta_VK  | beta_HK")
    for name, s in st:
        jn, ja = index(neu, s), index(alt, s)
        wn = np.degrees(neu.theta[jn, -1] - neu.theta[jn, 0])
        wa = np.degrees(alt.theta[ja, -1] - alt.theta[ja, 0])
        _, bn = winkel(neu, jn)
        _, ba = winkel(alt, ja)
        print("  %-8s %.3f  |  %+7.2f   %+7.2f   (%+5.2f)  | %5.1f %5.1f | %5.1f %5.1f"
              % (name, neu.radii[jn], wn, wa, wn - wa,
                 bn[3], ba[3], bn[-4], ba[-4]))
