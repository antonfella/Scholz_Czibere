"""Die Meridian-Formfamilien der Schicht 0, nebeneinander.

Erzeugt `formfamilien.png`: die Konturformen auf demselben Betriebspunkt, dazu
was der Loeser daraus macht. Belegt, dass die Zylinderbeschraenkung von
`axial_bladed_mesh` aufgehoben ist -- Nabe und Kranz duerfen gekruemmt sein, die
Kantenindizes bleiben fest.

Gezeigt werden die Formen, die fuer eine **feste Axialschaufel** in Frage
kommen: zylindrisch und kegelig, letzteres in beide Richtungen. Eine Kugelnabe
ist hier bewusst **nicht** dabei -- sie gehoert zur verstellbaren
Kaplanschaufel, wo sie den Schwenkspalt konstant haelt. Ohne Blattverstellung
gibt es dafuer keinen Grund.

Der Nachlauf verjuengt sich in der kegeligen Form zum Saugrohr hin; das ist die
uebliche Bauform und zugleich der Fall, an dem sich zeigt, ob die
Kantenumrechnung auf Bogenlaengenanteile traegt.

Anhaltswerte nach Nechleba (1957), S. 342 --
siehe `Literatur/Kaplan_Auslegung/README.md`.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "app"))
from kern import (  # noqa: E402
    Belastung, Betriebspunkt, Meridian, Rechenoptionen, entwerfen,
)

BLAU, ROT, GRUEN, VIOLETT = "#3b6fd4", "#c8532a", "#00916e", "#8064a2"
INK, INK2, MUTED, GRID, FLAECHE = "#1a1a19", "#55554e", "#8a8a80", "#e6e6e0", "#fcfcfb"

FAMILIEN = [
    ("Vorlage (Zylinder)", BLAU, Meridian()),
    ("Nabe verjüngt", GRUEN, Meridian(form="konisch", nabe_aus=0.32, kranz_aus=0.84)),
    ("Nabe + Kranz auf", VIOLETT, Meridian(form="konisch", nabe_aus=0.42, kranz_aus=0.90)),
]


def _achse(ax, titel="", x="", y=""):
    ax.set_facecolor(FLAECHE)
    if titel:
        ax.set_title(titel, loc="left", fontsize=9.5, fontweight="bold", color=INK, pad=6)
    ax.set_xlabel(x, fontsize=8.5, color=INK2)
    ax.set_ylabel(y, fontsize=8.5, color=INK2)
    ax.tick_params(labelsize=8, colors=INK2)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    return ax


def kanalgrenzen(bp: Betriebspunkt) -> tuple[float, float]:
    """z-Bereich des Rechengebiets -- dieselbe Regel wie in :func:`kern.entwerfen`."""
    from kern import VORLAGE_STANDARD, vorlage_laden
    vorl, _ = vorlage_laden(VORLAGE_STANDARD, bp.r_a)
    sehne = float(np.mean(vorl.z[:, -1] - vorl.z[:, 0]))
    return (float(vorl.z[:, 0].min()) - 1.5 * sehne,
            float(vorl.z[:, -1].max()) + 2.5 * sehne)


def rechnen(stufe: str = "grob"):
    bp, bel, opt = Betriebspunkt(), Belastung(), Rechenoptionen.stufe(stufe)
    z0, z1 = kanalgrenzen(bp)
    aus = []
    for name, farbe, m in FAMILIEN:
        try:
            e = entwerfen(bp, bel, opt, meridian=m)
            aus.append((name, farbe, e, None, m.kontur(bp, z0, z1)))
        except Exception as ex:                     # noqa: BLE001
            aus.append((name, farbe, None, "%s" % ex, m.kontur(bp, z0, z1)))
    return aus


def bild(pfad: str | None = None, stufe: str = "grob") -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pfad = pfad or os.path.join(os.path.dirname(__file__), "formfamilien.png")
    erg = rechnen(stufe)

    fig = plt.figure(figsize=(12.4, 5.3), dpi=130, facecolor=FLAECHE)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 1.0, 1.0], wspace=0.26)

    ax = _achse(fig.add_subplot(gs[0]), "① Meridiankonturen, maßstäblich",
                "z  [m]", "r  [m]")
    for name, farbe, e, fehler, k in erg:
        gestrichelt = (0, (5, 2.5)) if e is None else "-"
        beschr = name + (" — nicht lösbar" if e is None else "")
        if k is not None:
            ax.plot(k.hub_z, k.hub_r, color=farbe, lw=2.0, ls=gestrichelt, label=beschr)
            ax.plot(k.shroud_z, k.shroud_r, color=farbe, lw=2.0, ls=gestrichelt)
        elif e is not None:                      # Vorlagenweg: Kontur aus dem Gitter
            ax.plot(e.mesh.z[:, 0], e.mesh.r[:, 0], color=farbe, lw=2.0, label=beschr)
            ax.plot(e.mesh.z[:, -1], e.mesh.r[:, -1], color=farbe, lw=2.0)
        if e is not None:
            ax.plot(e.mesh.z[e.le], e.mesh.r[e.le], color=farbe, lw=1.1, alpha=0.6)
            ax.plot(e.mesh.z[e.te], e.mesh.r[e.te], color=farbe, lw=1.1, alpha=0.6)

    ers = [e for _n, _f, e, _x, _k in erg if e is not None][0]
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(ers.mesh.z[ers.le].min() - 0.42, ers.mesh.z[ers.te].max() + 0.42)
    ax.set_ylim(0.18, 0.95)
    ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    ax.annotate("dünne Linien: Vorder- und Hinterkante", xy=(0.98, 0.04),
                xycoords="axes fraction", ha="right", fontsize=7.5, color=INK2)

    ax = _achse(fig.add_subplot(gs[1]), "② Versperrungsfaktor an der Nabe",
                "m̂", "B$_f$  [—]")
    for name, farbe, e, fehler, _k in erg:
        if e is None:
            continue
        mh = np.linspace(0, 1, e.te - e.le + 1)
        ax.plot(mh, e.erg.blockage[e.le:e.te + 1, 0], color=farbe, lw=2.0, label=name)
    ax.axhline(1.0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_ylim(0.58, 1.04)
    ax.legend(fontsize=8, frameon=False, loc="upper center")
    ax.annotate("Die schlankere Nabe versperrt stärker —\ngleiche Dicke auf kleinerer Teilung.",
                xy=(0.03, 0.03), xycoords="axes fraction", va="bottom",
                fontsize=8, color=INK2)

    ax = _achse(fig.add_subplot(gs[2]), "③ Schaufelwinkel |β| an der Nabe", "m̂", "[°]")
    for name, farbe, e, fehler, _k in erg:
        if e is None:
            continue
        mh = np.linspace(0, 1, e.te - e.le + 1)
        g = (mh >= 0.03) & (mh <= 0.97)
        ax.plot(mh[g], np.abs(e.winkel()[e.le:e.te + 1, 0])[g],
                color=farbe, lw=2.0, label=name)
    ax.set_ylim(-14, 62)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax.annotate("Die verjüngte Nabe braucht am Austritt mehr\n"
                "Umlenkung: kleinerer Radius, gleicher Drall.",
                xy=(0.03, 0.03), xycoords="axes fraction", va="bottom",
                fontsize=8, color=INK2)

    fig.text(0.007, 0.972, "Meridian-Formfamilien der Schicht 0 — Zylinderbeschränkung aufgehoben",
             ha="left", va="top", fontsize=11, fontweight="bold", color=INK)
    fig.text(0.007, 0.922,
             "gleicher Betriebspunkt und gleiche Belastung (Q = 12 m³/s, H = 5,2 m, "
             "n = 200 min⁻¹, B = 6)   ·   Anhaltswerte der Formen nach Nechleba 1957, S. 342",
             ha="left", va="top", fontsize=8.5, color=INK2)
    fig.subplots_adjust(left=0.055, right=0.99, top=0.845, bottom=0.10)
    fig.savefig(pfad, facecolor=FLAECHE)
    plt.close(fig)
    return pfad


if __name__ == "__main__":
    for name, _f, e, fehler, _k in rechnen():
        if e is None:
            print("%-20s NICHT LOESBAR: %s" % (name, fehler[:90]))
        else:
            k = e.kennzahlen
            print("%-20s Moment %8.1f Nm  Abw. %.2f %%  Blockage %.3f  r_Nabe(ein) %.3f m"
                  % (name, k["Moment (Drall) [Nm]"], k["Abweichung [%]"],
                     k["Versperrung min"], e.mesh.r[0, 0]))
    print("\ngeschrieben:", bild())
