"""Meridianschnitt: der gegebene gegen die MATEC-Formelkette.

!!! GUELTIGKEITSVORBEHALT -- ZUERST LESEN !!!
---------------------------------------------
**Die hier gerechnete Formelkette ist eine Axialpumpen-Korrelation und darf
nicht mit Turbinen-Betriebsdaten gefuettert werden.** Der Aufsatz sagt das
selbst (S. 5):

    "...we can perform a recalculation of the design (required) parameters of
     the machine **in turbine mode to pump mode** and apply these parameters
     **as input parameters** for the calculation of the axial runner geometry"

Abschnitt 2.2 heisst "Hydraulic design of axial **pump** runner blade profiles",
Fig. 6 "Velocity triangles and blade cascade of axial **pump** runner". Titel und
Einleitung beanspruchen zwar "axial turbines or pumps", der Rechenweg nimmt aber
Pumpenbetriebsdaten. Das Umrechnungsverhaeltnis Turbine/Pumpe "varies in
principle from machine to machine" und wird **nicht angegeben**.

Dieses Modul rechnet trotzdem mit den Turbinendaten -- **ausdruecklich um den
Fehler dieser Direktanwendung zu beziffern**, nicht um eine Empfehlung zu
erzeugen. Ergebnis: D_A faellt 19 % zu gross aus, und derselbe Betrag (18,7 %)
tritt am Fall des Aufsatzes selbst auf (:func:`gegenprobe_aufsatz`). Eine
plausible Pumpenumrechnung bringt D naeher heran, treibt den Spannwinkel aber
**weiter weg** -- sie erklaert die Diskrepanz also nicht.

Was aus dem Aufsatz gueltig bleibt, weil es keine Korrelation, sondern Geometrie
und Tragfluegeltheorie ist:

    l   = phi_r * r / cos(beta_unendlich)      Sehne aus Spannwinkel
    c_L = 2*t*delta_c_theta / (w_unendlich*l)  Auftriebsbeiwert
    l/t                                        Teilungsverhaeltnis

Ungueltig fuer Turbinen sind die **empirischen** Teile: Gl. (2) K_m, Gl. (5)
Nabenverhaeltnis und das Nomogramm Fig. 4.

**Fuer die Meridianvorgabe der App ist diese Quelle damit nicht zu verwenden.**
Das Projekt hat fuer axiale Wasserturbinen keine gueltige Vorauslegungsquelle --
Bovet und Bodner sind Francis, Thomann ist nicht beschafft, das Kaplan-Papier
`Literatur/14_BullPolishAcad_2019...` setzt die Meridianform ausdruecklich als
"determined in advance" voraus. Anker bleibt die gebaute Vorlageschaufel.

Frage, die das Modul beantwortet
--------------------------------
MHN-1680 hat Hauptabmessungen **als Vorgabe des Anwenders** -- es ist die
Sanierung einer bestehenden Maschine, der Durchmesser liegt durch die vorhandene
Laufradkammer fest. Wie weit liegt dieser Schnitt von dem entfernt, was die
(fuer Turbinen unzulaessig angewandte) Formelkette liefert, und ist deren
Ergebnis wenigstens **in sich** stimmig?

Formelkette
-----------
MATEC Web Conf. 369, 01008 (2022), Tab. 1, Gl. (1)-(5) (Voznesensky-Methode).

    (1)  n_b   = n * sqrt(Q) / (g*H)**0.75          n in s^-1
    (2)  K_m   = 0.0688 + 0.733 * n_b**1.1          gueltig 0.33 < n_b < 1
    (3)  c_m   = K_m * sqrt(2*g*H)
    (4)  D_A   = sqrt( 4/pi * 1.04*Q/c_m * 1/(1-(D_B/D_A)**2) )
    (5)  D_B/D_A = 0.63 - 0.346*(n_b - 0.25)

Der Spannwinkel kommt aus dem Nomogramm derselben Quelle, digitalisiert in
:mod:`nomogramm_phi_r`.

Was der Vergleich zeigt und was nicht
-------------------------------------
Er zeigt **nicht**, dass eine der beiden Maschinen falsch ist, und er liefert
**keine** Auslegungsempfehlung. Er beziffert zweierlei:

1. den Fehler der Direktanwendung einer Pumpenkorrelation auf Turbinendaten
   (19 %, an zwei unabhaengigen Maschinen derselbe Betrag), und
2. ob die Formelkette **in sich** stimmig ist. Das Mass dafuer ist der
   Auftriebsbeiwert -- liegen beide Maschinen in einem aehnlichen c_L-Band,
   rechnet die Kette eine aerodynamisch zulaessige Maschine, nur eben eine
   andere als die gebaute.

Punkt 2 faellt positiv aus: die c_L-Verlaeufe fallen ueber die Spannweite fast
zusammen (Nabe 0,75 gegen 0,91, Kranz 0,25 gegen 0,25). Die Kette ist also nicht
kaputt, sondern schlicht fuer eine andere Maschinenklasse geeicht.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
from nomogramm_phi_r import phi_r, z_phi_r  # noqa: E402

G = 9.806

# Betriebspunkt -- fuer beide Maschinen derselbe, das ist der Sinn des Vergleichs
N_RPM, Q, H, B, ETA_H = 200.0, 12.0, 5.2, 6, 0.92


def kennzahl() -> float:
    """n_b nach Gl. (1). Achtung: n in s^-1, nicht min^-1."""
    return (N_RPM / 60.0) * np.sqrt(Q) / (G * H) ** 0.75


def matec_formelkette() -> dict:
    """Hauptabmessungen nach Gl. (2)-(5).

    **Keine Empfehlung fuer Turbinen** -- siehe Gueltigkeitsvorbehalt im
    Modulkopf. Die Eingangsgroessen muessten Pumpenbetriebsdaten sein.
    """
    n_b = kennzahl()
    K_m = 0.0688 + 0.733 * n_b ** 1.1
    c_m = K_m * np.sqrt(2 * G * H)
    nu = 0.63 - 0.346 * (n_b - 0.25)
    D = np.sqrt(4 / np.pi * 1.04 * Q / c_m / (1 - nu ** 2))
    return {"n_b": n_b, "K_m": K_m, "c_m": c_m, "nu": nu, "d_a": D,
            "gueltig": 0.33 < n_b < 1.0}


def gegeben() -> dict:
    """MHN-1680, wie ausgelegt und als CFD-Paket uebergeben."""
    d_a, nu = 1.680, 0.45
    flaeche = np.pi * ((0.5 * d_a) ** 2 - (0.5 * nu * d_a) ** 2)
    return {"d_a": d_a, "nu": nu, "c_m": Q / flaeche}


def gitter(m: dict, n: int = 21) -> dict:
    """Geschwindigkeitsdreiecke und Gittergroessen ueber die Spannweite.

    Winkelkonvention wie in der Quelle: **gegen die Umfangsrichtung** gemessen
    (Gl. 7, beta = arctan(c_m / w_u_unendlich)), nicht gegen den Meridian. Das
    ist die haeufigste Fehlerquelle beim Nachrechnen dieser Formelkette.
    """
    omega = 2 * np.pi * N_RPM / 60.0
    rcu = ETA_H * G * H / omega                    # Freiwirbel, drallfreier Austritt
    r = np.linspace(0.5 * m["nu"] * m["d_a"], 0.5 * m["d_a"], n)
    c_m = m["c_m"]

    u = omega * r
    c_th1 = rcu / r                                # Austrittsdrall null
    w_th = u - 0.5 * c_th1                         # Gl. (6)
    beta = np.arctan2(c_m, w_th)                   # Gl. (7), gegen Umfang
    w_inf = np.hypot(c_m, w_th)

    phi = np.radians(m["phi_r"])
    laenge = phi * r / np.cos(beta)                # Gl. (9), wahre Sehne
    l_ax = phi * r * np.tan(beta)                  # Meridianprojektion
    teilung = 2 * np.pi * r / B
    return {"r": r, "beta": np.degrees(beta), "w_inf": w_inf, "laenge": laenge,
            "l_ax": l_ax, "teilung": teilung, "solidity": laenge / teilung,
            "c_L": 2 * teilung * c_th1 / (w_inf * laenge)}


def vorlage_phi_r() -> float:
    """Mittlerer Spannwinkel der gebauten Vorlageschaufel [Grad]."""
    from inverse_design.rtzt import read_rtzt
    v = read_rtzt(os.path.join(os.path.dirname(__file__), "..", "_mhn",
                               "vorlage_MHN1550.rtzt"))
    return float(np.degrees(np.abs(v.theta[:, -1] - v.theta[:, 0])).mean())


def gegenprobe_aufsatz() -> dict:
    """Dieselbe Formelkette auf den Fall des Aufsatzes selbst.

    Der Aufsatz gibt D = 1100 mm vor (S. 4). Weicht die Formelkette dort
    ebenso ab wie bei MHN-1680, ist die Abweichung **systematisch** und keine
    Eigenheit unserer Maschine.
    """
    g, q, h, n = 9.81, 4.36, 8.2, 360.0 / 60.0
    n_b = n * np.sqrt(q) / (g * h) ** 0.75
    K_m = 0.0688 + 0.733 * n_b ** 1.1
    c_m = K_m * np.sqrt(2 * g * h)
    nu = 0.63 - 0.346 * (n_b - 0.25)
    D = np.sqrt(4 / np.pi * 1.04 * q / c_m / (1 - nu ** 2))
    return {"n_b": n_b, "d_a_formel": D, "d_a_gebaut": 1.100,
            "abweichung": 100 * (D / 1.100 - 1)}


def bericht() -> tuple[dict, dict]:
    e, g = matec_formelkette(), gegeben()
    e["phi_r"] = phi_r(e["n_b"], B)
    g["phi_r"] = vorlage_phi_r()
    e["gitter"], g["gitter"] = gitter(e), gitter(g)
    return e, g


def bild(pfad: str | None = None) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    e, g = bericht()
    pfad = pfad or os.path.join(os.path.dirname(__file__), "vergleich_meridian.png")
    BLAU, ROT = "#3b6fd4", "#c8532a"
    INK, INK2, GRID, FLAECHE = "#1a1a19", "#55554e", "#e6e6e0", "#fcfcfb"

    def achse(ax, titel, x, y):
        ax.set_facecolor(FLAECHE)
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

    fig = plt.figure(figsize=(12.4, 5.1), dpi=130, facecolor=FLAECHE)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.0, 1.0], wspace=0.28)

    # ① Meridianschnitt, massstaeblich -- die Schaufel sitzt mittig bei z = 0
    ax = achse(fig.add_subplot(gs[0]), "① Meridianschnitt, maßstäblich", "z  [m]", "r  [m]")
    for m, farbe, name in ((g, BLAU, "MHN-1680 (gegeben)"), (e, ROT, "MATEC-Formelkette (Pumpe)")):
        r_h, r_a = 0.5 * m["nu"] * m["d_a"], 0.5 * m["d_a"]
        lax = m["gitter"]["l_ax"]
        rr = m["gitter"]["r"]
        ax.plot([-0.55, 0.55], [r_h, r_h], color=farbe, lw=2.0,
                label=name)                                   # Nabe
        ax.plot([-0.55, 0.55], [r_a, r_a], color=farbe, lw=2.0)   # Kranz
        # Schaufelbereich: Hinterkante radial bei z = 0, Vorderkante nach vorn
        ax.fill_betweenx(rr, -lax, np.zeros_like(lax), color=farbe, alpha=0.16, lw=0)
        ax.plot(-lax, rr, color=farbe, lw=1.6)
        ax.plot(np.zeros_like(rr), rr, color=farbe, lw=1.6)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-0.72, 0.42)
    ax.set_ylim(0, 1.13)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax.annotate("Hinterkante bei z = 0 ausgerichtet", xy=(0.02, 0.02),
                xycoords="axes fraction", fontsize=7.5, color=INK2)

    # ② Solidity
    ax = achse(fig.add_subplot(gs[1]), "② Teilungsverhältnis l/t",
               "Spannweite  (0 = Nabe)", "l / t  [—]")
    for m, farbe, name in ((g, BLAU, "MHN-1680"), (e, ROT, "MATEC (Pumpe)")):
        s = np.linspace(0, 1, len(m["gitter"]["r"]))
        ax.plot(s, m["gitter"]["solidity"], color=farbe, lw=2.0, label=name)
    ax.axhline(1.0, color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.annotate("l/t = 1", xy=(0.75, 1.0), xytext=(0, 4), textcoords="offset points",
                fontsize=7.5, color=INK2)
    ax.legend(fontsize=8, frameon=False)

    # ③ Auftriebsbeiwert -- das Konsistenzmass
    ax = achse(fig.add_subplot(gs[2]), "③ Auftriebsbeiwert c$_L$",
               "Spannweite  (0 = Nabe)", "c$_L$  [—]")
    for m, farbe, name in ((g, BLAU, "MHN-1680"), (e, ROT, "MATEC (Pumpe)")):
        s = np.linspace(0, 1, len(m["gitter"]["r"]))
        ax.plot(s, m["gitter"]["c_L"], color=farbe, lw=2.0, label=name)
    ax.set_ylim(0, 1.15)
    ax.legend(fontsize=8, frameon=False)
    ax.annotate("Beide im selben c$_L$-Band — die Formelkette\nrechnet eine stimmige Maschine, nur eine\nandere als die gebaute.",
                xy=(0.03, 0.03), xycoords="axes fraction", va="bottom",
                fontsize=8, color=INK2)

    # zwei Zeilen von Hand statt suptitle -- der Vorbehalt gehoert in den Titel,
    # passt aber einzeilig nicht in die Breite
    fig.text(0.007, 0.972, "Meridianschnitt — MHN-1680 gegen die MATEC-Formelkette",
             ha="left", va="top", fontsize=11, fontweight="bold", color=INK)
    fig.text(0.007, 0.922,
             "Axialpumpen-Korrelation, hier bewusst unzulässig mit Turbinendaten gerechnet, um den Fehler zu beziffern"
             "   ·   Q = 12 m³/s, H = 5,2 m, n = 200 min⁻¹, B = 6",
             ha="left", va="top", fontsize=8.5, color=INK2)
    fig.subplots_adjust(left=0.055, right=0.99, top=0.815, bottom=0.105)
    fig.savefig(pfad, facecolor=FLAECHE)
    plt.close(fig)
    return pfad


if __name__ == "__main__":
    e, g = bericht()
    print("n_b = %.4f   Gueltigkeitsbereich Gl.(2) 0,33 < n_b < 1: %s\n"
          % (e["n_b"], "erfuellt" if e["gueltig"] else "VERLETZT"))

    print("%-24s %12s %12s %10s" % ("", "gegeben", "MATEC (Pumpe)", "Abw."))
    zeilen = [
        ("Aussendurchmesser D_A [m]", g["d_a"], e["d_a"]),
        ("Nabenverhaeltnis d_n/D", g["nu"], e["nu"]),
        ("Meridiangeschw. c_m [m/s]", g["c_m"], e["c_m"]),
        ("Ringflaeche [m2]", np.pi * ((0.5 * g["d_a"]) ** 2 - (0.5 * g["nu"] * g["d_a"]) ** 2),
         np.pi * ((0.5 * e["d_a"]) ** 2 - (0.5 * e["nu"] * e["d_a"]) ** 2)),
        ("Spannwinkel phi_r [Grad]", g["phi_r"], e["phi_r"]),
    ]
    for nm, a, b in zeilen:
        print("%-24s %12.4f %12.4f %+9.1f %%" % (nm, a, b, 100 * (a / b - 1)))

    print()
    for nm, schl in (("axiale Sehne l_ax [m]", "l_ax"), ("wahre Sehne l [m]", "laenge"),
                     ("Teilungsverh. l/t", "solidity"), ("Auftriebsbeiw. c_L", "c_L"),
                     ("Staffelung beta [Grad]", "beta")):
        gv, ev = g["gitter"][schl], e["gitter"][schl]
        print("%-24s Nabe %6.3f / %6.3f    Kranz %6.3f / %6.3f   (gegeben / MATEC)"
              % (nm, gv[0], ev[0], gv[-1], ev[-1]))

    a = gegenprobe_aufsatz()
    print("\nGegenprobe am Fall des Aufsatzes selbst (n_b = %.4f):" % a["n_b"])
    print("  Formelkette %.4f m gegen gebaute %.3f m  ->  %+.1f %%"
          % (a["d_a_formel"], a["d_a_gebaut"], a["abweichung"]))
    print("\ngeschrieben:", bild())
