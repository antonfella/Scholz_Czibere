"""Digitalisierung des Schaufelspannwinkel-Nomogramms (Voznesensky-Methode).

Quelle
------
Hlbocan, P.; Murgasova, M.; Csuka, Z.; Varchola, M. (2022): *Hydraulic Design of
an Axial Runner Using Classical Methods and CFD Simulation.* MATEC Web of
Conferences **369**, 01008, **Fig. 4, S. 7** -- "Nomogram for determining the
number of blades and the blade span angle with the marking of the upper limit
curve". Lizenz CC-BY 4.0. Das Nomogramm stammt dort aus Ref. [3] (Varchola,
Bielik & Hlbocan 2013).

Aufsatz liegt unter `Literatur/10_MATEC_2022_...pdf`, Auswertung in
`Referenz/_phase0/auswertung_matec2022_axial.md`.

Warum das kein Ablesen ist
--------------------------
Die Abbildung ist im PDF als **Vektorgrafik** eingebettet (ein Excel-Diagramm),
nicht als Rastergrafik. Die sechs Kurven sind farbcodierte Bezierzuege, die
Achsen und Gitterlinien eigene Pfade. Damit laesst sich das Nomogramm exakt
rekonstruieren statt aus dem Bild abgelesen. Die Achsenkalibrierung wird gegen
die Gitterlinien gefuehrt; der Restfehler der linearen Regression liegt bei
**0,04 Grad** in phi_r und **exakt null** in n_b (18 Gitterlinien, gleicher
Abstand auf vier Nachkommastellen).

Zuordnung der Farben zur Legende ueber die Reihenfolge der Legendenstriche
(Zeichenobjekte 12..17 auf der Seite): fi max, z = 2, 3, 4, 5, 6.

Kennzahl
--------
n_b ist der "coefficient of specific speed" nach Tab. 1, Gl. (1) des Aufsatzes:

    n_b = n * sqrt(Q) / (g*H)**0.75          n in **s^-1**, nicht min^-1

Fuer MHN-1680 (n = 200 min^-1, Q = 12 m3/s, H = 5,2 m): n_b = 0,605.

!!! GUELTIGKEITSVORBEHALT -- ZUERST LESEN !!!
---------------------------------------------
**Das Nomogramm ist Teil einer Axialpumpen-Formelkette und nicht direkt auf
Wasserturbinen anwendbar.** Es steht im Abschnitt 2.2 "Hydraulic design of axial
**pump** runner blade profiles"; die zugehoerige Fig. 6 heisst "Velocity
triangles and blade cascade of axial **pump** runner". Der Aufsatz legt sein
Kaplan-Laufrad ausdruecklich als Axialpumpe aus und sagt zum Rechenweg (S. 5):

    "...we can perform a recalculation of the design (required) parameters of
     the machine **in turbine mode to pump mode** and apply these parameters
     **as input parameters** for the calculation of the axial runner geometry"

Das n_b des Nomogramms ist also ein **Pumpen-n_b**. Das Umrechnungsverhaeltnis
"varies in principle from machine to machine" und wird nicht veroeffentlicht
(siehe auswertung_matec2022_axial.md, Abschn. 6.4).

Mit einem Turbinen-n_b ausgewertet liefert es fuer MHN-1680 rund ein Drittel zu
wenig Spannwinkel gegenueber der gebauten Vorlage (:func:`abgleich_vorlage`).
**Der frueher hier vermutete Kalibrierfaktor traegt nicht**: eine plausible
Pumpenumrechnung (H_t/H_p = 1,1...1,5) vergroessert n_b und treibt phi_r damit
noch weiter nach unten, statt die Luecke zu schliessen. Fuer phi_r = 66,5 Grad
braeuchte es n_b = 0,431, also H_t/H_p < 1 -- das widerspricht der Physik
reversibler Maschinen.

**Konsequenz: nicht als Auslegungsquelle fuer Wasserturbinen verwenden.** Was
aus dem Aufsatz gueltig bleibt, ist der geometrische Teil -- die Beziehung
l = phi_r * r / cos(beta_unendlich) ist reine Geometrie und identisch mit der
Aussage, dass die Schaufel der mittleren Relativstroemung folgt. Die
**empirischen** Teile (dieses Nomogramm, Gl. 2 und Gl. 5) sind Pumpendaten.

Der Wert dieses Moduls liegt damit im Dokumentierten, nicht im Anwendbaren: es
haelt fest, was die Quelle hergibt und wo ihre Grenze liegt.
"""

from __future__ import annotations

import os

import numpy as np

PDF = os.path.join(os.path.dirname(__file__), "..", "..", "Literatur",
                   "10_MATEC_2022_Hydraulic-Design-Axial-Runner-Classical-Methods-CFD.pdf")
CSV = os.path.join(os.path.dirname(__file__), "nomogramm_phi_r.csv")

SEITE = 6                      # 0-basiert, gedruckte Seite 7
# Zeichenobjekt-Index auf der Seite -> Legendeneintrag
KURVEN = {5: "fi_max", 6: "z2", 7: "z3", 8: "z4", 9: "z5", 10: "z6"}

# Achsen und Gitter, aus den Pfaden der Seite (Objekt 3 = y-Achse, 4 = x-Achse)
X_LINKS, X_RECHTS = 100.56, 409.32        # n_b = 0,3 bzw. 2,1
N_TEILUNGEN = 18                          # Gitterlinien 0,4 ... 2,1
Y_GITTER = np.array([173.52, 156.96, 140.28, 123.60, 106.92, 90.24, 73.56])
PHI_GITTER = np.arange(40.0, 101.0, 10.0)


def _kalibrierung():
    sx = (X_RECHTS - X_LINKS) / N_TEILUNGEN
    ay, by = np.polyfit(Y_GITTER, PHI_GITTER, 1)
    return sx, ay, by


def aus_pdf() -> dict[str, np.ndarray]:
    """Kurven direkt aus der Vektorgrafik ziehen. Braucht PyMuPDF."""
    import fitz

    zeichnungen = fitz.open(PDF)[SEITE].get_drawings()
    sx, ay, by = _kalibrierung()
    aus = {}
    for i, name in KURVEN.items():
        punkte = []
        for art, p0, p1, p2, p3 in zeichnungen[i]["items"]:
            if art != "c":
                continue
            for t in np.linspace(0.0, 1.0, 9):     # Bezier fein abtasten
                w = ((1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t * t, t ** 3)
                x = w[0] * p0.x + w[1] * p1.x + w[2] * p2.x + w[3] * p3.x
                y = w[0] * p0.y + w[1] * p1.y + w[2] * p2.y + w[3] * p3.y
                punkte.append((0.3 + (x - X_LINKS) / sx * 0.1, ay * y + by))
        p = np.array(punkte)
        # auf den Plotbereich beschneiden -- die Kurven laufen im PDF darueber
        # hinaus und werden nur durch den Clip-Pfad abgeschnitten
        p = p[(p[:, 1] >= 39.99) & (p[:, 1] <= 100.01)]
        aus[name] = p[np.argsort(p[:, 0])]
    return aus


def schreiben(kurven: dict[str, np.ndarray] | None = None, pfad: str = CSV) -> str:
    """Auf ein n_b-Raster von 0,01 gelegt als CSV ablegen."""
    kurven = kurven or aus_pdf()
    raster = np.round(np.arange(0.30, 2.101, 0.01), 2)
    spalten = [raster]
    for name in KURVEN.values():
        k = kurven[name]
        v = np.interp(raster, k[:, 0], k[:, 1])
        v[(raster < k[:, 0].min()) | (raster > k[:, 0].max())] = np.nan
        spalten.append(v)
    with open(pfad, "w", encoding="utf-8", newline="\n") as f:
        f.write("# Schaufelspannwinkel phi_r [Grad] ueber n_b [-]\n")
        f.write("# MATEC Web Conf. 369, 01008 (2022), Fig. 4 S. 7, CC-BY 4.0\n")
        f.write("# aus der eingebetteten Vektorgrafik rekonstruiert, nicht abgelesen\n")
        f.write("# leeres Feld = Kurve dort nicht gezeichnet\n")
        f.write("n_b," + ",".join(KURVEN.values()) + "\n")
        for zeile in np.column_stack(spalten):
            f.write("%.2f," % zeile[0] + ",".join(
                "" if np.isnan(x) else "%.2f" % x for x in zeile[1:]) + "\n")
    return pfad


def lesen(pfad: str = CSV) -> dict[str, np.ndarray]:
    """Digitalisierung aus der CSV lesen -- ohne PDF und ohne PyMuPDF."""
    with open(pfad, encoding="utf-8") as f:
        zeilen = [z for z in f if not z.startswith("#")]
    roh = np.genfromtxt(zeilen, delimiter=",", names=True)
    aus = {}
    for name in KURVEN.values():
        m = ~np.isnan(roh[name])
        aus[name] = np.column_stack([roh["n_b"][m], roh[name][m]])
    return aus


# ------------------------------------------------------------------ Auswertung

def phi_r(n_b: float, z: int, kurven: dict[str, np.ndarray] | None = None) -> float:
    """Spannwinkel [Grad] fuer Schnellläufigkeit und Schaufelzahl.

    Ausserhalb des gezeichneten Bereichs der jeweiligen z-Kurve wird ueber die
    Produktregel :func:`z_phi_r` extrapoliert -- das ist der Sinn des Befunds,
    dass z*phi_r praktisch nur von n_b abhaengt.
    """
    kurven = kurven or lesen()
    k = kurven.get("z%d" % z)
    if k is not None and k[0, 0] <= n_b <= k[-1, 0]:
        return float(np.interp(n_b, k[:, 0], k[:, 1]))
    return z_phi_r(n_b) / z


def phi_max(n_b: float, kurven: dict[str, np.ndarray] | None = None) -> float:
    """Obere Grenzkurve "fi max" [Grad]."""
    k = (kurven or lesen())["fi_max"]
    return float(np.interp(n_b, k[:, 0], k[:, 1]))


def z_phi_r(n_b):
    """Umfangsueberdeckung z*phi_r [Grad] -- die Kernaussage des Nomogramms.

    Befund der Digitalisierung: bei festem n_b ist das Produkt z*phi_r ueber
    alle gezeichneten Schaufelzahlen praktisch konstant (Spanne meist unter
    12 %). Die fuenf z-Kurven sind damit Iso-z-Schnitte durch **eine** Funktion.
    Regression ueber n_b = 0,4 ... 1,7:

        z*phi_r = 186,8 * n_b**(-0,901)      max. Abweichung 11 %

    Der Exponent liegt dicht an -1, das Produkt ist also nahezu umgekehrt
    proportional zur Schnellläufigkeit.

    Nimmt Skalare und Felder.
    """
    return 186.8 * np.asarray(n_b, dtype=float) ** (-0.901)


def schaufelzahl_vorschlag(n_b: float, phi_min: float = 40.0) -> list[tuple[int, float]]:
    """Zulaessige (z, phi_r) -- phi_r zwischen phi_min und der Grenzkurve."""
    grenze = phi_max(n_b)
    aus = []
    for z in range(2, 9):
        p = z_phi_r(n_b) / z
        if phi_min <= p <= grenze:
            aus.append((z, p))
    return aus


def abgleich_vorlage() -> dict:
    """Nomogramm gegen die gebaute Vorlageschaufel MHN1550.

    Die Vorlage ist der einzige harte Anker, den das Projekt fuer diese Groesse
    hat: eine gebaute Maschine derselben Bauart. Sie liefert den Kalibrierfaktor
    fuer den in der Quelle unveroeffentlichten Turbine/Pumpe-Uebergang.
    """
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
    from inverse_design.rtzt import read_rtzt

    G = 9.806
    n_rpm, Q, H, z = 200.0, 12.0, 5.2, 6
    n_b = (n_rpm / 60.0) * np.sqrt(Q) / (G * H) ** 0.75

    v = read_rtzt(os.path.join(os.path.dirname(__file__), "..", "_mhn",
                               "vorlage_MHN1550.rtzt"))
    phi_vorlage = np.degrees(np.abs(v.theta[:, -1] - v.theta[:, 0]))
    phi_mittel = float(phi_vorlage.mean())

    return {
        "n_b": n_b,
        "phi_r_nomogramm": phi_r(n_b, z),
        "phi_max": phi_max(n_b),
        "phi_r_vorlage_mittel": phi_mittel,
        "phi_r_vorlage_spanne": (float(phi_vorlage.min()), float(phi_vorlage.max())),
        "z_phi_r_nomogramm": z_phi_r(n_b),
        "z_phi_r_vorlage": z * phi_mittel,
        "kalibrierfaktor": z * phi_mittel / z_phi_r(n_b),
    }


def bild(pfad: str | None = None, kurven: dict[str, np.ndarray] | None = None) -> str:
    """Kontrollreproduktion -- zum Vergleich mit Fig. 4 des Aufsatzes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    kurven = kurven or lesen()
    pfad = pfad or os.path.join(os.path.dirname(__file__), "nomogramm_phi_r.png")
    farbe = {"fi_max": "#276a7c", "z2": "#4f81bd", "z3": "#c0504d",
             "z4": "#9bbb59", "z5": "#8064a2", "z6": "#4bacc6"}
    beschr = {"fi_max": "fi max", "z2": "z = 2", "z3": "z = 3",
              "z4": "z = 4", "z5": "z = 5", "z6": "z = 6"}

    fig, ax = plt.subplots(figsize=(9.5, 4.4), dpi=130)
    for name, k in kurven.items():
        ax.plot(k[:, 0], k[:, 1], color=farbe[name], lw=1.9, label=beschr[name])
    ax.set_xlim(0.3, 2.1)
    ax.set_ylim(40, 100)
    ax.set_xticks(np.arange(0.3, 2.11, 0.1))
    ax.set_yticks(np.arange(40, 101, 10))
    ax.set_xlabel("n$_b$  [-]")
    ax.set_ylabel("$\\varphi_r$  [°]")
    ax.grid(True, color="#d9d9d9", lw=0.7)
    ax.set_axisbelow(True)
    ax.legend(fontsize=8, frameon=False, loc="upper right", ncol=2)
    ax.set_title("Schaufelspannwinkel $\\varphi_r$ — Digitalisierung von MATEC 369, 01008 (2022) Fig. 4",
                 loc="left", fontsize=9.5)

    a = abgleich_vorlage()
    ax.plot([a["n_b"]], [a["phi_r_nomogramm"]], "o", color="#c0504d", ms=6, zorder=5)
    ax.plot([a["n_b"]], [a["phi_r_vorlage_mittel"]], "s", color="#1a1a19", ms=6, zorder=5)
    ax.annotate("MHN-1680, z = 6\nNomogramm %.0f°\ngebaute Vorlage %.0f°"
                % (a["phi_r_nomogramm"], a["phi_r_vorlage_mittel"]),
                xy=(a["n_b"], a["phi_r_vorlage_mittel"]), xytext=(a["n_b"] + 0.13, 88),
                fontsize=8, color="#1a1a19",
                arrowprops=dict(arrowstyle="-", color="#8a8a80", lw=0.8))
    fig.tight_layout()
    fig.savefig(pfad)
    plt.close(fig)
    return pfad


def bild_produkt(pfad: str | None = None, kurven: dict[str, np.ndarray] | None = None) -> str:
    """Der Kollapsbefund: alle fuenf z-Kurven sind **eine** Funktion.

    Farbwahl, ausdruecklich: die fuenf Schaufelzahlkurven werden **gleichfarbig**
    gezeichnet. Fuenf Farben wuerden einen Unterschied behaupten, den die Daten
    gerade nicht zeigen -- die Identitaet traegt die Direktbeschriftung am
    Kurvenende. Das Farbschema ist das im Projekt gefuehrte (siehe
    `app/oberflaeche.py`), auf Rot-Gruen-Schwaeche geprueft.

    Die Reproduktion in :func:`bild` behaelt dagegen die Originalfarben des
    Aufsatzes -- dort ist der Abgleich mit Fig. 4 der Zweck.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    kurven = kurven or lesen()
    pfad = pfad or os.path.join(os.path.dirname(__file__), "nomogramm_produkt.png")
    BLAU, ROT, GRUEN = "#3b6fd4", "#c8532a", "#00916e"
    INK, INK2, MUTED, GRID, FLAECHE = "#1a1a19", "#55554e", "#8a8a80", "#e6e6e0", "#fcfcfb"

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

    a = abgleich_vorlage()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=130,
                                   facecolor=FLAECHE, gridspec_kw={"wspace": 0.24})

    # Direktbeschriftung ans **Ende** jeder Kurve: die Anfaenge draengen sich
    # oben links auf einem Fleck, die Enden liegen weit auseinander.
    achse(ax1, "① Umfangsüberdeckung z·$\\varphi_r$ — die fünf Kurven fallen zusammen",
          "n$_b$  [-]", "z · $\\varphi_r$  [°]")
    for z in (2, 3, 4, 5, 6):
        k = kurven["z%d" % z]
        ax1.plot(k[:, 0], z * k[:, 1], color=BLAU, lw=2.0,
                 label="Nomogramm, z = 2…6" if z == 2 else None)
        ax1.annotate("z = %d" % z, xy=(k[-1, 0], z * k[-1, 1]), xytext=(5, -1),
                     textcoords="offset points", ha="left", va="center",
                     fontsize=8, color=INK2)
    nb = np.linspace(0.35, 2.05, 200)
    ax1.plot(nb, z_phi_r(nb), color=ROT, lw=2.0, ls=(0, (5, 2.5)),
             label="186,8 · n$_b^{-0,901}$")
    ax1.plot([a["n_b"]], [a["z_phi_r_vorlage"]], "s", color=GRUEN, ms=9,
             zorder=5, label="gebaute Vorlage MHN1550")
    ax1.annotate("Vorlage %.0f°\nNomogramm %.0f°\nFaktor %.2f"
                 % (a["z_phi_r_vorlage"], a["z_phi_r_nomogramm"], a["kalibrierfaktor"]),
                 xy=(a["n_b"], a["z_phi_r_vorlage"]), xytext=(16, -4),
                 textcoords="offset points", va="top", fontsize=8, color=INK)
    ax1.set_xlim(0.3, 2.15)
    ax1.set_ylim(70, 510)
    ax1.legend(fontsize=8, frameon=False, loc="upper right")

    achse(ax2, "② Abweichung vom Potenzgesetz", "n$_b$  [-]", "Abweichung  [%]")
    for z in (2, 3, 4, 5, 6):
        k = kurven["z%d" % z]
        d = 100.0 * (z * k[:, 1] / z_phi_r(k[:, 0]) - 1.0)
        ax2.plot(k[:, 0], d, color=BLAU, lw=2.0)
        ax2.annotate("z = %d" % z, xy=(k[-1, 0], d[-1]), xytext=(5, -1),
                     textcoords="offset points", ha="left", va="center",
                     fontsize=8, color=INK2)
    ax2.axhline(0, color=ROT, lw=2.0, ls=(0, (5, 2.5)))
    d_v = 100.0 * (a["z_phi_r_vorlage"] / a["z_phi_r_nomogramm"] - 1.0)
    ax2.plot([a["n_b"]], [d_v], "s", color=GRUEN, ms=9, zorder=5)
    ax2.annotate("gebaute Vorlage  +%.0f %%" % d_v, xy=(a["n_b"], d_v), xytext=(14, 0),
                 textcoords="offset points", va="center", fontsize=8.5,
                 color=INK, fontweight="bold")
    ax2.set_xlim(0.3, 2.15)
    ax2.set_ylim(-22, 46)
    # Erlaeuterung unten links -- dort laeuft keine Kurve, die Enden liegen rechts
    ax2.annotate("Die Streuung des Nomogramms selbst bleibt unter ±12 %.\n"
                 "Die gebaute Maschine liegt weit darüber — die Diskrepanz\n"
                 "ist kein Digitalisier- oder Modellrauschen.",
                 xy=(0.03, 0.03), xycoords="axes fraction", va="bottom",
                 fontsize=8, color=INK2)

    fig.suptitle("Schaufelspannwinkel-Nomogramm, ausgewertet — MATEC 369, 01008 (2022) Fig. 4",
                 x=0.008, ha="left", fontsize=10.5, fontweight="bold", color=INK)
    # von Hand statt tight_layout -- das linksbuendige suptitle ist damit
    # nicht vertraeglich und wuerde eine Warnung ausloesen
    fig.subplots_adjust(left=0.065, right=0.985, top=0.855, bottom=0.115, wspace=0.20)
    fig.savefig(pfad, facecolor=FLAECHE)
    plt.close(fig)
    return pfad


if __name__ == "__main__":
    k = aus_pdf()
    print("aus dem PDF gezogen:")
    for name, v in k.items():
        print("  %-7s %4d Punkte   n_b %.3f..%.3f   phi_r %.1f..%.1f"
              % (name, len(v), v[0, 0], v[-1, 0], v[:, 1].min(), v[:, 1].max()))
    print("\ngeschrieben:", schreiben(k))
    print("geschrieben:", bild(kurven=k))
    print("geschrieben:", bild_produkt(kurven=k))

    a = abgleich_vorlage()
    print("\nAbgleich mit der gebauten Vorlage MHN1550")
    print("  n_b (Turbinenbetrieb)      %.3f" % a["n_b"])
    print("  phi_r Nomogramm, z = 6     %.1f Grad" % a["phi_r_nomogramm"])
    print("  phi_r Grenzkurve fi max    %.1f Grad" % a["phi_max"])
    print("  phi_r Vorlage, Mittel      %.1f Grad  (Spanne %.1f ... %.1f)"
          % (a["phi_r_vorlage_mittel"], *a["phi_r_vorlage_spanne"]))
    print("  z*phi_r Nomogramm          %.0f Grad" % a["z_phi_r_nomogramm"])
    print("  z*phi_r Vorlage            %.0f Grad" % a["z_phi_r_vorlage"])
    print("  Kalibrierfaktor            %.2f" % a["kalibrierfaktor"])
    print("\n  zulaessige Schaufelzahlen bei n_b = %.3f:" % a["n_b"])
    for z, p in schaufelzahl_vorschlag(a["n_b"]):
        print("    z = %d  ->  phi_r = %.1f Grad" % (z, p))
