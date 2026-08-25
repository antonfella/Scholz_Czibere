"""Kavitationsvorpruefung MHN-1680 -- was zulaessig ableitbar ist, und was nicht.

**Was hier nicht gemacht wird.** Sigma wird *nicht* aus der Schaufeldruck-
verteilung des Inversverfahrens bestimmt. Diese ist dafuer zu ungenau: rund
12 Prozent mittlerer Fehler gegen Navier-Stokes, kein Staupunkt (die Schaufel
ist im Verfahren unendlich duenn), und die symmetrische Aufteilung
p+- = p_mittel +- dp/2 ist zu grob (`src/inverse_design/loads.py`, Abschnitt
"Grenze des Verfahrens"; Fahrplan-Thema C3). Der Saugspitzenwert an der
Vorderkante -- der die Kavitation tatsaechlich bestimmt -- liegt vollstaendig
ausserhalb des Modells.

**Was gemacht wird.** Drei Dinge, die belastbar sind:

1. Die **Geschwindigkeitsdreiecke** ueber dem Radius. Sie folgen aus der
   Euler-Vorgabe und der Kontinuitaet, nicht aus dem Druckmodell, und sind damit
   so genau wie die Auslegung selbst.
2. Eine **untere Schranke fuer sigma** aus exakten Groessen: die Austritts-
   geschwindigkeitshoehe muss in jedem Fall aufgebracht werden.
3. Die **Saughoehenbeziehung**, die exakt ist. Nur sigma selbst ist unbekannt;
   deshalb wird h_s als Funktion von sigma tabelliert. Das ist die Zahl, die die
   Anlagenplanung braucht, und sie zeigt sofort, ob das Laufrad unter Unterwasser
   gesetzt werden muss.
"""

import os
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "_bilder"))
from auslegung import ETA_H, G, H, N_RPM, OMEGA, Q, RCU_EIN, R_A, R_H  # noqa: E402
from plot_entwurf import C, INK, INK2, MUTED, tidy  # noqa: E402

RHO = 1000.0
P_ATM = 101325.0          # Meereshoehe
P_DAMPF = 2339.0          # Wasser bei 20 Grad C
HIER = os.path.dirname(__file__)


def dreiecke(n=61):
    """Geschwindigkeitsdreiecke vor und hinter dem Laufrad ueber dem Radius."""
    r = np.linspace(R_H, R_A, n)
    u = OMEGA * r
    c_m = Q / (np.pi * (R_A**2 - R_H**2)) * np.ones_like(r)
    c_th1 = RCU_EIN / r
    c_th2 = np.zeros_like(r)                      # drallfreier Austritt, Vorgabe
    w_th1, w_th2 = u - c_th1, u - c_th2
    w1, w2 = np.hypot(w_th1, c_m), np.hypot(w_th2, c_m)
    c1, c2 = np.hypot(c_th1, c_m), np.hypot(c_th2, c_m)
    return dict(r=r, u=u, c_m=c_m, c_th1=c_th1, w1=w1, w2=w2, c1=c1, c2=c2,
                beta1=np.degrees(np.arctan2(c_m, w_th1)),
                beta2=np.degrees(np.arctan2(c_m, w_th2)))


def saughoehe(sigma):
    """Groesste zulaessige Aufstellhoehe ueber Unterwasser.

        h_s = (p_atm - p_dampf) / (rho g)  -  sigma * H

    Exakt; die Unsicherheit steckt allein in sigma. Negatives h_s heisst: das
    Laufrad muss unter den Unterwasserspiegel.
    """
    return (P_ATM - P_DAMPF) / (RHO * G) - np.asarray(sigma, float) * H


def bild(d):
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.9))
    fig.suptitle("Kavitationsvorprüfung MHN-1680", x=0.007, y=0.982,
                 ha="left", fontsize=13.5, fontweight="bold", color=INK)
    fig.text(0.007, 0.916, "Geschwindigkeitsdreiecke aus der Euler-Vorgabe — "
             "σ selbst ist aus diesem Verfahren nicht ableitbar und muss aus der CFD kommen",
             ha="left", fontsize=9.2, color=INK2)
    sp = (d["r"] - R_H) / (R_A - R_H)

    ax = axes[0]
    ax.plot(d["u"], d["r"], color=MUTED, lw=1.6, label="Umfang  u")
    ax.plot(d["w1"], d["r"], color=C[0], lw=2.0, label="relativ vor dem Rad  w₁")
    ax.plot(d["w2"], d["r"], color=C[1], lw=2.0, label="relativ hinter dem Rad  w₂")
    ax.plot(d["c1"], d["r"], color=C[2], lw=2.0, label="absolut vor dem Rad  c₁")
    ax.set_title("① Geschwindigkeiten über dem Radius", loc="left", fontsize=10.5,
                 fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Geschwindigkeit   [m/s]"), ax.set_ylabel("r   [m]")
    tidy(ax), ax.legend(loc="lower right", frameon=False, fontsize=8.4)
    ax.annotate("w₂ > w₁ überall: die Relativströmung\nwird beschleunigt — "
                "keine Diffusion,\nkeine Ablösungsgefahr im Kanal",
                xy=(0.20, 0.80), xycoords="axes fraction", color=INK2, fontsize=8.3)

    ax = axes[1]
    ax.plot(sp, d["w2"] / d["w1"], color=C[0], lw=2.0)
    ax.axhline(1.0, color=MUTED, lw=0.9, ls=(0, (4, 3)))
    ax.set_title("② Beschleunigung der Relativströmung  w₂/w₁", loc="left",
                 fontsize=10.5, fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Spannweite  (0 = Nabe)"), ax.set_ylabel("w₂ / w₁")
    ax.set_xlim(0, 1), tidy(ax)
    ax.annotate("an der Nabe am stärksten —\ndort ist die Umlenkung am größten",
                xy=(0.30, 0.80), xycoords="axes fraction", color=INK2, fontsize=8.3)

    ax = axes[2]
    s = np.linspace(0.4, 2.6, 200)
    hs = saughoehe(s)
    ax.plot(s, hs, color=C[0], lw=2.2)
    ax.axhline(0.0, color=MUTED, lw=1.0, ls=(0, (4, 3)))
    ax.fill_between(s, hs, 0.0, where=hs < 0, color=C[1], alpha=0.13, lw=0)
    s_min = (d["c2"][-1] ** 2 / (2 * G)) / H
    ax.axvline(s_min, color=C[2], lw=1.5, ls=(0, (5, 2.5)))
    ax.annotate("untere Schranke σ ≥ %.2f\naus der Austritts-\ngeschwindigkeitshöhe allein"
                % s_min, xy=(s_min + 0.07, 2.0), color=C[2], fontsize=8.3)
    ax.annotate("Laufrad unter\nUnterwasser", xy=(2.28, -2.4), color=INK2, fontsize=8.6,
                ha="center")
    ax.set_title("③ Zulässige Aufstellhöhe über Unterwasser", loc="left",
                 fontsize=10.5, fontweight="bold", color=INK, pad=9)
    ax.set_xlabel("Thoma-Zahl  σ"), ax.set_ylabel("h$_s$   [m]")
    ax.set_xlim(0.4, 2.6), tidy(ax)

    fig.text(0.007, 0.02,
             "Die Beziehung h$_s$ = (p$_{atm}$ − p$_v$)/ρg − σ·H ist exakt; unbekannt ist allein σ. Bei H = 5,2 m kippt h$_s$ schon bei σ ≈ 1,94 ins Negative — für eine Maschine mit n$_q$ = 201 ist das der\n"
             "Regelfall, nicht die Ausnahme. Die Anlagenplanung sollte von einem Laufrad **unter** Unterwasserspiegel ausgehen. Die genaue Zahl liefert erst die CFD, denn die Saugspitze an der Vorderkante\n"
             "liegt außerhalb dieses Verfahrens (unendlich dünne Schaufel, kein Staupunkt).".replace("**", ""),
             ha="left", va="bottom", fontsize=8.4, color=INK2, linespacing=1.75)

    fig.tight_layout(rect=(0, 0.135, 1, 0.885))
    ziel = os.path.join(HIER, "..", "_bilder", "7_kavitation.png")
    fig.savefig(ziel, dpi=195)
    plt.close(fig)
    return os.path.normpath(ziel), s_min


if __name__ == "__main__":
    d = dreiecke()
    ziel, s_min = bild(d)
    print("Kavitationsvorpruefung MHN-1680   (H %.1f m, n %.0f min-1, eta_h %.2f)\n"
          % (H, N_RPM, ETA_H))
    print("  Spann   r [m]   u      c_m    c_th1   w1     w2     w2/w1  beta1  beta2")
    for e in (0.0, 0.25, 0.5, 0.75, 1.0):
        i = int(round(e * (len(d["r"]) - 1)))
        print("   %.2f   %.3f  %5.2f  %5.2f  %5.2f  %5.2f  %5.2f  %5.3f  %5.1f  %5.1f"
              % (e, d["r"][i], d["u"][i], d["c_m"][i], d["c_th1"][i], d["w1"][i],
                 d["w2"][i], d["w2"][i] / d["w1"][i], d["beta1"][i], d["beta2"][i]))

    print("\n  Umfangsgeschwindigkeit am Kranz     %.2f m/s" % d["u"][-1])
    print("  groesste Relativgeschwindigkeit     %.2f m/s (Kranz, hinter dem Rad)" % d["w2"].max())
    print("  Austrittsgeschwindigkeitshoehe      %.3f m  ->  sigma >= %.3f"
          % (d["c2"][-1] ** 2 / (2 * G), s_min))
    print("\n  Zulaessige Aufstellhoehe h_s ueber Unterwasser (exakt):")
    for s in (0.5, 1.0, 1.5, 1.94, 2.0, 2.5):
        print("     sigma %.2f  ->  h_s %+6.2f m%s"
              % (s, saughoehe(s), "   <- Grenze" if abs(s - 1.94) < 1e-9 else ""))
    print("\n  geschrieben:", ziel)
