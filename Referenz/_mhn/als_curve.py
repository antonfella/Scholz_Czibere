"""MHN-1680 als BladeGen-Export (.inf + drei .curve) fuer SchaufelNetzer.

Warum dieser Weg und nicht die vorhandene `.rtzt`
--------------------------------------------------
Der Vernetzer `SchaufelNetzer` (bladegrid) liest **echte Oberflaechen**, keine
Skelettlinie mit Dicke -- seine Regel R9. Der Grund dort: bei `t -> 0` an
beiden Kanten entsteht ein Cusp mit Radius null, an dem der O-Block entartet.

Diese Regel bleibt unangetastet: der Konverter sitzt auf **unserer** Seite und
liefert dem Vernetzer eine geschlossene Kontur. Im Vernetzer wird kein
Meanline-Import eingefuehrt.

Aufloesung der Vorderkante -- der eigentliche Grund fuer dieses Modul
---------------------------------------------------------------------
Der 120-Punkt-Export `MHN1680_inverse.rtzt` loest die Nase nicht auf: am Kranz
betraegt der Nasenradius rund 1,5 mm, der Punktabstand an der Vorderkante aber
11 mm. Linear interpoliert wird daraus ein Keil mit ~110 Grad Oeffnung statt
einer Nase -- der O-Block-Marschierer sieht dort keine Kante, sondern einen
Knick.

Zwei Massnahmen dagegen:

1. **Verdichtung.** Abgetastet wird auf einer Kosinusverteilung ueber der Sehne
   (dicht an beiden Kanten) statt gleichverteilt.
2. **Nasenmodell.** Die Dickenverteilung folgt an der Vorderkante einem
   Potenzgesetz ``t = A * mhat^p`` mit p nahe 0,5 (gemessen 0,36...0,50). Fuer
   ``mhat < MHAT_NASE`` wird dieses Gesetz **angepasst und verwendet** statt
   zwischen Auslegungsknoten zu interpolieren; darueber wird glatt auf die
   PCHIP-Interpolation der Auslegung ueberblendet. Ohne das bringt auch die
   feinste Abtastung nur einen feiner aufgeloesten Keil.

Die Hinterkante ist stumpf (9,2...10,3 mm). Sie wird mit einem Halbkreis
geschlossen -- fuer den O-Block deutlich vertraeglicher als zwei rechte Winkel
und gegenueber der stumpfen Kante eine Verlaengerung um t/2 (~0,5 % Sehne).
Das ist eine bewusste Modellierungsentscheidung, keine Naeherung aus Versehen.

Koordinatensystem
-----------------
Geschrieben wird im **solvereigenen** System der Auslegung, nicht in der
Dateikonvention der `.rtzt`: Durchstroemung in **+z**, Drehachse +z,
omega = +20,944 rad/s, Eintrittsdrall +2,2399 m2/s. Damit entfaellt jede
Transformation -- und damit Fallstrick 5 aus PROJEKTSTAND.md (Spiegelung von z
ohne theta kippt die Haendigkeit). Geprueft wird das durch die drei
Zwangspruefungen am Ende dieses Moduls.

Spannweitige Verteilung
-----------------------
Die Schnitte werden hier bereits **an Nabe und Kranz verdichtet** ausgegeben.
SchaufelNetzer stapelt auf den gelieferten Schnitten; die spannweitige
Clusterung im Vernetzer wird damit nicht gebraucht.

Aufruf
------
    python Referenz\\_mhn\\als_curve.py [--nblade 101] [--nspan 57]
"""

import argparse
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from auslegung import B, OMEGA, RCU_EIN, R_A, R_H  # noqa: E402
from entwurf_final import auslegen, parameter  # noqa: E402

HIER = os.path.dirname(__file__)
ZIEL = os.path.join(HIER, "_curve")
BASIS = "MHN1680"

# --- Abtastung ------------------------------------------------------------
# Kosinusverteilung: erste Schrittweite ~ pi^2/(4 N^2). Bei N = 401 sind das
# 0,3...0,8 mm an der Vorderkante gegen einen Nasenradius von 8...17 mm, also
# rund 20 Punkte je Nasenradius.
N_CHORD = 401          # Punkte je Schaufelseite, Kosinusverteilung (ungerade)
N_TE_FACE = 9          # Punkte der stumpfen Hinterkantenflaeche, ungerade
N_FEIN = 4001          # Hilfsgitter (gleichverteilt) fuer die Dickenanpassung
N_SPAN = 57            # Spannweitenschnitte, an beiden Waenden verdichtet
DY_WAND = 0.25e-3      # erste spannweitige Schrittweite [m]
# Das Nasenmodell darf nur so weit reichen, wie die Quelldaten wirklich
# entartet sind. Die Dicke stammt aus der bestehenden Schaufel mit 240 Punkten,
# Stuetzstellenabstand mhat ~ 0,0045...0,0053; erst UNTERHALB der ersten
# Stuetzstelle ist die lineare Interpolation ein Keil. Angepasst wird das
# Potenzgesetz deshalb an gesunden Daten oberhalb davon und nach unten
# extrapoliert. (Zuvor stand hier 0,015/0,05 -- das ueberschrieb gesunde Daten
# und wich um 5,3 % von tangential_thickness ab.)
MHAT_NASE = 0.005      # unterhalb: reines Potenzgesetz
MHAT_BLEND = 0.015     # darueber: reine Interpolation; dazwischen Ueberblendung
MHAT_FIT_LO = 0.005    # Anpassungsbereich des Potenzgesetzes
MHAT_FIT_HI = 0.030
N_MERIDIAN = 200       # Punkte der Nabe-/Kranzkontur

# --- Kanalkontur (Solverkonvention, Stroemung +z) -------------------------
#
# Geschrieben wird BEWUSST etwas mehr Kanal, als das Rechengebiet braucht: der
# Vernetzer setzt Ein- und Auslauf ueber `domain.inlet_offset` / `outlet_offset`
# meridional von der Kante aus und KLEMMT auf die Kontur. Nabe und Kranz sind
# exakte Zylinder -- die Verlaengerung ist damit keine Extrapolation, sondern
# exakt. Vorderkante 2707 (Nabe) bis 2904 mm (Kranz), Hinterkante 3286...3306.
Z_KANAL_EIN = 1.90     # [m]
Z_KANAL_AUS = 4.60     # [m]


# ==========================================================================
# Verteilungen
# ==========================================================================

def kosinusverteilung(n: int) -> np.ndarray:
    """mhat in [0, 1], an beiden Enden verdichtet. Erste Schrittweite ~ pi^2/(4n^2)."""
    return 0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, n)))


def wandverteilung(n: int, laenge: float, erste: float) -> np.ndarray:
    """Verteilung in [0, 1] mit vorgegebener erster Schrittweite an beiden Enden.

    Zwei gespiegelte geometrische Reihen, in der Mitte auf gleichmaessigen
    Abstand ausgelaufen. Ueber tanh-Streckung, damit der Uebergang glatt ist.
    """
    d = erste / laenge
    # Streckungsparameter so, dass die erste Schrittweite getroffen wird
    lo, hi = 1e-6, 20.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        u = np.linspace(-1.0, 1.0, n)
        s = 0.5 * (1.0 + np.tanh(mid * u) / np.tanh(mid))
        if s[1] - s[0] > d:
            lo = mid
        else:
            hi = mid
    u = np.linspace(-1.0, 1.0, n)
    s = 0.5 * (1.0 + np.tanh(hi * u) / np.tanh(hi))
    s -= s[0]
    return s / s[-1]


# ==========================================================================
# Auslegung -> Felder auf dem Schaufelbereich
# ==========================================================================

def auslegung_felder(n_blade: int, n_eta: int):
    """Liefert die Auslegung und die Felder auf dem Schaufelbereich."""
    p, _ = parameter()
    erg, mesh, le, te, t_n, swirl, _, _ = auslegen(p, n_blade=n_blade, n_eta=n_eta)

    f_xi = idx.d1(erg.f, mesh.xi, axis=0)
    f_eta = idx.d1(erg.f, mesh.eta, axis=1)
    t_th = idx.tangential_thickness(t_n, mesh.r, mesh.metric, f_xi, f_eta)

    blatt = slice(le, te + 1)
    return {
        "xi": mesh.xi[blatt],
        "eta": mesh.eta,
        "r": mesh.r[blatt],
        "z": mesh.z[blatt],
        "f": erg.f[blatt],
        "t_n": t_n[blatt],
        "t_th": t_th[blatt],
        "erg": erg,
        "mesh": mesh,
        "le": le,
        "te": te,
    }


def nach_span(feld: np.ndarray, eta: np.ndarray, eta_q: np.ndarray) -> np.ndarray:
    """Formerhaltende Interpolation ueber die Spannweite (Achse 1)."""
    return PchipInterpolator(eta, feld, axis=1)(eta_q)


# ==========================================================================
# Nasenmodell
# ==========================================================================

K_RAND = 0.01          # Randbereich, in dem t_theta/t_n verworfen wird


def stapelfaktor(mhat: np.ndarray, t_n: np.ndarray, t_th: np.ndarray) -> np.ndarray:
    """k = t_theta / t_n, von Randartefakten der Ableitungsstencils befreit.

    ``tangential_thickness`` liefert t_theta = t_n * sqrt(1 + r^2 * Q) mit einer
    quadratischen Form Q aus f_xi, f_eta und der Metrik. Im Inneren ist
    k = 1/cos(beta) und ausgesprochen glatt -- am Kranz zum Beispiel
    2,988 / 2,981 / 2,974 / 2,966 / 2,954 / 2,967 ueber die letzten Prozent der
    Sehne. **Auf den letzten beiden Knoten kippt es**: 4,278 am vorletzten,
    dann 1,019 am Hinterkantenknoten selbst.

    Ursache sind die einseitigen Stencils von f_xi am Blattende zusammen mit
    dem ``np.maximum(quad, 0.0)`` in ``fields.tangential_thickness`` -- wird Q
    dort negativ, faellt der Faktor auf 1. In der Kontur ergibt das einen
    sichtbaren Haken kurz vor der Hinterkante: die Flaeche baucht um mehrere
    Millimeter aus und springt zurueck. An der Vorderkante dasselbe in klein.

    Hier wird k deshalb nur im gesunden Bereich verwendet und zu den Raendern
    konstant fortgesetzt. Die Normaldicke t_n bleibt unangetastet -- sie ist
    die Vorgabe des Entwurfs und an den Raendern in Ordnung.

    Das ist eine Korrektur an der Geometrie fuer die CFD, **keine** Aenderung
    der Auslegung. Fuer die Bibliothek ist es ein offener Punkt.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.where(t_n > 1e-9, t_th / t_n, np.nan)
    gesund = (mhat >= K_RAND) & (mhat <= 1.0 - K_RAND) & np.isfinite(k)
    if gesund.sum() < 8:
        raise ValueError("zu wenige gesunde Knoten fuer den Stapelfaktor")
    innen = PchipInterpolator(mhat[gesund], k[gesund], extrapolate=False)
    kq = innen(mhat)
    lo, hi = mhat[gesund][0], mhat[gesund][-1]
    kq[mhat < lo] = k[gesund][0]
    kq[mhat > hi] = k[gesund][-1]
    return kq


def nasenanpassung(mhat: np.ndarray, t: np.ndarray) -> tuple[float, float]:
    """Potenzgesetz t = A * mhat^p, angepasst an gesunde Daten vor der Nase."""
    sel = (mhat >= MHAT_FIT_LO) & (mhat <= MHAT_FIT_HI) & (t > 0.0)
    if sel.sum() < 4:
        raise ValueError("zu wenige Punkte fuer die Nasenanpassung")
    p, lna = np.polyfit(np.log(mhat[sel]), np.log(t[sel]), 1)
    return float(np.exp(lna)), float(p)


def dicke_mit_nase(mhat_q: np.ndarray, mhat: np.ndarray, t: np.ndarray,
                   a: float, p: float) -> np.ndarray:
    """PCHIP-Interpolation, an der Vorderkante durch das Potenzgesetz ersetzt.

    Ueberblendet wird mit einer glatten Stufe (3s^2 - 2s^3) zwischen
    MHAT_NASE und MHAT_FIT -- dieselbe Funktion, die das Entwurfsverfahren
    fuer die spannweitige Ueberblendung verwendet (D7).
    """
    t_pchip = PchipInterpolator(mhat, t)(mhat_q)
    t_nase = a * np.power(np.maximum(mhat_q, 0.0), p)

    s = np.clip((mhat_q - MHAT_NASE) / (MHAT_BLEND - MHAT_NASE), 0.0, 1.0)
    w = 3.0 * s**2 - 2.0 * s**3          # 0 = Nasenmodell, 1 = Interpolation
    return (1.0 - w) * t_nase + w * t_pchip


# ==========================================================================
# Kontur eines Schnitts
# ==========================================================================

def schnittkontur(z_q, y_c_q, tth_q):
    """Geschlossene Kontur in der abgewickelten Ebene (z, r*theta).

    **Genau die Flaechendefinition des Projekts** -- dieselbe wie
    ``inverse_design.geometry.build_blade``::

        theta_saug/druck = f +- (t_theta / 2) / r
        y_saug/druck     = r*f +- t_theta / 2

    also ein reiner Umfangsversatz um die halbe **Umfangsdicke** an derselben
    Meridianstation. Nichts anderes. Frueher stand hier eine Huellkurve der
    einbeschriebenen Kreisschar; die ist geometrisch elegant, aber sie ist
    **nicht die Schaufel des Entwurfs**: der Term -rho'*T verschiebt den
    Beruehrpunkt bei grossem rho' um fast einen Nasenradius stromauf, wodurch
    die Nase dicker und die Schaufel laenger wurde (an der Nabe um 5 mm).
    Gegen `build_blade` gehalten war das sofort sichtbar -- der Abgleich ist
    jetzt eine Zwangspruefung, siehe `pruefe_gegen_build_blade`.

    Die Nase ist bei dieser Definition **von selbst rund**: mit t ~ A*mhat^p
    und p = 1/2 ist y - y_c = +-(A/2)*sqrt(mhat), also eine Parabel mit dem
    Nasenradius A^2/(8L). Sie muss nur fein genug abgetastet werden -- das
    war die eigentliche Luecke des 120-Punkt-Exports, nicht die Flaechenform.

    **Die Hinterkante wird senkrecht zur Skelettlinie abgeschnitten**, nicht
    bei konstantem z. Der Unterschied ist nicht kosmetisch: bei 68 Grad
    Staffelung am Kranz erzeugt ein Schnitt bei konstantem z eine Ecke mit
    22 Grad Innenwinkel -- eine Messerschneide -- und eine Endflaeche von
    27 mm Breite statt der 9,2 mm Normaldicke, die der Entwurf vorgibt.
    Gemessen wurden daraus Normalenspruenge bis 169 Grad auf der Schaufel.

    Geschnitten wird an der Ebene senkrecht zur Skelettlinientangente durch
    den **stromauf liegenden** der beiden Endpunkte; die andere Seite wird
    darauf zurueckgestutzt. Die Schaufel wird dadurch auf einer Seite um
    t_theta*sin(beta) kuerzer -- am Kranz rund 25 mm, also 2,7 % der Sehne.
    Beide Ecken haben danach 90 Grad, die Endflaeche hat die Normaldicke.

    Rueckgabe: Kontur (z, y), Index der Hinterkantenmitte, Seitenflaechen.
    """
    halb = 0.5 * tth_q
    s_z, s_y = z_q, y_c_q + halb        # Saugseite
    d_z, d_y = z_q, y_c_q - halb        # Druckseite

    # --- Hinterkante senkrecht zur Skelettlinie abschneiden ---------------
    tz = z_q[-1] - z_q[-2]
    ty = y_c_q[-1] - y_c_q[-2]
    laenge = float(np.hypot(tz, ty))
    tz, ty = tz / laenge, ty / laenge

    proj_s = s_z * tz + s_y * ty
    proj_d = d_z * tz + d_y * ty
    ebene = float(min(proj_s[-1], proj_d[-1]))

    def stutzen(pz, py, proj):
        """Kurve an der Ebene proj = ebene abschneiden, Schnittpunkt anhaengen."""
        drin = proj <= ebene
        i = int(np.argmax(~drin)) if (~drin).any() else pz.size
        if i == 0:
            raise ValueError("Hinterkantenebene liegt vor der Vorderkante")
        if i >= pz.size:
            return pz, py
        w = (ebene - proj[i - 1]) / (proj[i] - proj[i - 1])
        zs = pz[i - 1] + w * (pz[i] - pz[i - 1])
        ys = py[i - 1] + w * (py[i] - py[i - 1])
        return np.append(pz[:i], zs), np.append(py[:i], ys)

    s_z, s_y = stutzen(s_z, s_y, proj_s)
    d_z, d_y = stutzen(d_z, d_y, proj_d)

    # Hinterkantenflaeche: gerade Strecke von Saug- nach Druckseite,
    # per Konstruktion senkrecht zur Skelettlinie
    t = np.linspace(0.0, 1.0, N_TE_FACE)
    f_z = s_z[-1] + t * (d_z[-1] - s_z[-1])
    f_y = s_y[-1] + t * (d_y[-1] - s_y[-1])

    # Umlauf: VK -> Saugseite -> HK-Flaeche -> Druckseite -> zurueck zur VK.
    # Der VK-Punkt (t = 0) gehoert beiden Seiten und steht nur einmal drin.
    kz = np.concatenate([s_z, f_z[1:-1], d_z[::-1][:-1]])
    ky = np.concatenate([s_y, f_y[1:-1], d_y[::-1][:-1]])

    te_idx = (s_z.size - 1) + (N_TE_FACE - 1) // 2
    return kz, ky, te_idx, (s_z, s_y, d_z, d_y)


def umfangsdicke_der_kontur(seiten, z_soll):
    """Umfangsdicke der konstruierten Kontur bei festem z.

    Gegenprobe zu ``tangential_thickness``: bei festem z ist der Abstand der
    beiden Flaechen in Umfangsrichtung t_theta = t_n / cos(beta).
    """
    saug_z, saug_y, druck_z, druck_y = seiten[:4]
    ordn_s, ordn_d = np.argsort(saug_z), np.argsort(druck_z)
    y_s = np.interp(z_soll, saug_z[ordn_s], saug_y[ordn_s])
    y_d = np.interp(z_soll, druck_z[ordn_d], druck_y[ordn_d])
    return y_s - y_d


# ==========================================================================
# Schreiben
# ==========================================================================

def schreibe_profile(pfad, span, konturen, te_indizes, radien):
    zeilen = []
    for k, (kz, ky) in enumerate(konturen):
        zeilen.append(f"# Profile {k + 1}  t={span[k]:.4f}")
        theta = ky / radien[k]
        x = radien[k] * np.cos(theta) * 1000.0
        y = radien[k] * np.sin(theta) * 1000.0
        z = kz * 1000.0
        for i in range(x.size):
            marke = ""
            if i == 0:
                marke = " le"
            elif i == te_indizes[k]:
                marke = " te"
            zeilen.append(f"{x[i]:18.6f}{y[i]:16.6f}{z[i]:16.6f}{marke}")
    with open(pfad, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(zeilen) + "\n")


def schreibe_meridian(pfad, radius, z0, z1, n=N_MERIDIAN):
    z = np.linspace(z0, z1, n)
    with open(pfad, "w", encoding="ascii", newline="\n") as fh:
        for zi in z:
            fh.write(f"{radius * 1000.0:18.6f}{0.0:16.6f}{zi * 1000.0:16.6f}\n")


def schreibe_inf(pfad):
    with open(pfad, "w", encoding="ascii", newline="\n") as fh:
        fh.write("!======  CFX-BladeGen Export  ========\n")
        fh.write("Axis of Rotation: Z\n")
        fh.write(f"Number of Blade Sets: {B}\n")
        fh.write("Number of Blades Per Set: 1\n")
        fh.write("Geometry Units: MM\n")
        fh.write("Blade 0 LE: EllipseEnd\n")
        fh.write("Blade 0 TE: EllipseEnd\n")
        fh.write(f"Hub Data File: {BASIS}_hub.curve\n")
        fh.write(f"Shroud Data File: {BASIS}_shroud.curve\n")
        fh.write(f"Profile Data File: {BASIS}_profile.curve\n")


# ==========================================================================
# Hauptlauf
# ==========================================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    # 501 statt der 101 des gelieferten Entwurfs: der Umschlingungswinkel ist
    # bei 101 Sehnenknoten nicht gitterkonvergent (Nabe -67,2 -> -65,4 Grad,
    # Kranz -57,1 -> -58,5 Grad von n_blade 101 auf 501). Die Integralgroessen
    # sind es sehr wohl (Drehmoment 0,09 % Streuung). Die CFD soll das
    # Verfahren pruefen, nicht dessen Diskretisierungsfehler -- deshalb wird
    # die konvergente Schaufel vernetzt. Siehe CFD/CFD_PLAN.md Abschnitt 5c.
    ap.add_argument("--nblade", type=int, default=501)
    ap.add_argument("--nspan", type=int, default=N_SPAN)
    ap.add_argument("--neta", type=int, default=33)
    args = ap.parse_args()

    os.makedirs(ZIEL, exist_ok=True)

    print(f"Auslegung: n_blade = {args.nblade}, n_eta = {args.neta}")
    d = auslegung_felder(args.nblade, args.neta)

    # --- spannweitige Verteilung, an beiden Waenden verdichtet ------------
    eta_q = wandverteilung(args.nspan, R_A - R_H, DY_WAND)
    r = nach_span(d["r"], d["eta"], eta_q)
    z = nach_span(d["z"], d["eta"], eta_q)
    f = nach_span(d["f"], d["eta"], eta_q)
    t_n = nach_span(d["t_n"], d["eta"], eta_q)
    t_th = nach_span(d["t_th"], d["eta"], eta_q)

    radien = r[0, :]
    print(f"Spannweite: {args.nspan} Schnitte, r {radien[0]:.4f}..{radien[-1]:.4f} m, "
          f"erster Abstand {(radien[1] - radien[0]) * 1000:.3f} mm")

    # --- Abtastung ueber der Sehne ---------------------------------------
    xi = d["xi"]
    mhat = (xi - xi[0]) / (xi[-1] - xi[0])
    mhat_q = kosinusverteilung(N_CHORD)

    konturen, te_indizes, umschlingung = [], [], []
    exponenten, nasenradien = [], []
    abweichung_max, k_korrektur_max = 0.0, 0.0
    for j in range(args.nspan):
        # Stapelfaktor k = t_theta/t_n, Randartefakte entfernt
        k_roh = np.where(t_n[:, j] > 1e-9, t_th[:, j] / np.maximum(t_n[:, j], 1e-12), np.nan)
        k_j = stapelfaktor(mhat, t_n[:, j], t_th[:, j])
        gut = np.isfinite(k_roh) & (k_roh > 0)
        k_korrektur_max = max(k_korrektur_max,
                              float(np.max(np.abs(k_j[gut] - k_roh[gut]) / k_roh[gut])))

        a_n, p_n = nasenanpassung(mhat, t_n[:, j])
        exponenten.append(p_n)

        z_j = PchipInterpolator(mhat, z[:, j])(mhat_q)
        f_j = PchipInterpolator(mhat, f[:, j])(mhat_q)
        tn_j = dicke_mit_nase(mhat_q, mhat, t_n[:, j], a_n, p_n)
        k_q = PchipInterpolator(mhat, k_j)(mhat_q)
        tth_j = k_q * tn_j
        tth_j[0] = 0.0                     # Vorderkante ist ein Punkt

        rj = float(radien[j])
        kz, ky, te_idx, seiten = schnittkontur(z_j, rj * f_j, tth_j)

        # --- Zwangsabgleich gegen build_blade -----------------------------
        # Die Kontur MUSS an den Auslegungsknoten die Flaeche des Projekts
        # treffen -- geprueft gegen k*t_n, also gegen tangential_thickness
        # ohne die Randartefakte. Ohne diese Pruefung ist eine geaenderte
        # Flaechendefinition nicht zu bemerken; genau das ist mit der
        # Huellkurvenkonstruktion passiert (Nase 5 mm zu weit vorn).
        soll_halb = 0.5 * k_j * t_n[:, j]
        ist_halb = 0.5 * np.interp(mhat, mhat_q, tth_j)
        innen = (mhat > MHAT_BLEND) & (mhat < 1.0 - K_RAND)
        rel = float(np.max(np.abs(ist_halb - soll_halb)[innen]
                           / np.maximum(soll_halb[innen], 1e-9)))
        abweichung_max = max(abweichung_max, rel)
        if rel > 0.01:
            raise AssertionError(
                f"Schnitt {j}: Umfangsdicke weicht um {rel * 100:.2f} % von "
                f"tangential_thickness ab -- Flaechendefinition stimmt nicht")

        # Nasenradius: y - y_c = (k*A/2) mhat^0.5  ->  R = (k*A)^2 / (8 L)
        laenge = float(abs(z_j[-1] - z_j[0]))
        a_th = a_n * float(k_q[1])
        nasenradien.append(a_th**2 / (8.0 * laenge) if laenge > 0 else 0.0)

        konturen.append((kz, ky))
        te_indizes.append(te_idx)
        umschlingung.append(np.degrees(f_j[-1] - f_j[0]))

    umschlingung = np.array(umschlingung)
    erste = np.array([abs(k[1][1] - k[1][0]) for k in konturen])
    print(f"Nasenexponent p: {min(exponenten):.3f}...{max(exponenten):.3f} "
          f"(0,5 = runde Nase, 1,0 = Keil)")
    print(f"Nasenradius:     {min(nasenradien) * 1000:.2f}...{max(nasenradien) * 1000:.2f} mm; "
          f"erster Punktabstand an der VK {erste.min() * 1000:.3f}...{erste.max() * 1000:.3f} mm")
    print(f"Stapelfaktor k = t_theta/t_n: groesste Randkorrektur "
          f"{k_korrektur_max * 100:.1f} % (Stencil-Artefakt, s. stapelfaktor())")
    print(f"Umfangsdicke gegen build_blade: max {abweichung_max * 100:.3f} % Abweichung")

    # --- Zwangspruefungen (PROJEKTSTAND Fallstrick 5) ---------------------
    #
    # Achtung, das Vorzeichen: `entwurf_final.als_rtzt` spiegelt beim Schreiben
    # NUR z (theta_Datei = f_Entwurf). Im Auslegungssystem ist die Umschlingung
    # deshalb ebenso NEGATIV wie in der Datei -- die Schaufel wickelt entgegen
    # der Drehrichtung, was fuer ein Axiallaufrad der Normalfall ist. Hier wird
    # nichts transformiert: die Kontur entsteht direkt aus mesh.z und erg.f,
    # also aus genau dem System, in dem die Drehmomentbilanz mit +26 879 Nm
    # aufgeht. Damit ist Fallstrick 5 nicht umgangen, sondern gegenstandslos.
    print("\nZwangspruefungen")
    # Toleranz 8 Grad: die Pruefung soll eine gekippte Haendigkeit fangen (die
    # wuerde ~135 Grad danebenliegen), nicht die Gitterabhaengigkeit des
    # Umschlingungswinkels von wenigen Grad -- die ist bekannt und dokumentiert.
    soll = {0: -67.21, args.nspan - 1: -57.06}
    for k, s in soll.items():
        ist = umschlingung[k]
        lage = "Nabe" if k == 0 else "Kranz"
        print(f"  Umschlingung {lage:6s} {ist:+7.2f} Grad  "
              f"(geliefertes Blatt bei n_blade=101: {s:+.2f})")
        assert abs(ist - s) < 8.0, f"Umschlingung {lage} weicht ab: {ist} statt {s}"
    assert np.all(umschlingung < 0.0), "Umschlingung wechselt das Vorzeichen"
    assert RCU_EIN > 0.0 and OMEGA > 0.0, "Drall und Drehung haben verschiedene Vorzeichen"
    print(f"  Eintrittsdrall {RCU_EIN:+.4f} m2/s und omega {OMEGA:+.3f} 1/s gleichsinnig")
    print(f"  Durchstroemung in +z: z {z.min():.4f} -> {z.max():.4f} m")
    print("  -> CFD: axis (0 0 1), omega +%.3f 1/s, Eintritt c_z = +c_m, c_theta = +%.4f/r"
          % (OMEGA, RCU_EIN))

    # --- schreiben --------------------------------------------------------
    schreibe_profile(os.path.join(ZIEL, f"{BASIS}_profile.curve"),
                     eta_q, konturen, te_indizes, radien)
    schreibe_meridian(os.path.join(ZIEL, f"{BASIS}_hub.curve"), R_H,
                      Z_KANAL_EIN, Z_KANAL_AUS)
    schreibe_meridian(os.path.join(ZIEL, f"{BASIS}_shroud.curve"), R_A,
                      Z_KANAL_EIN, Z_KANAL_AUS)
    schreibe_inf(os.path.join(ZIEL, f"{BASIS}.inf"))

    n_pts = konturen[0][0].size
    print(f"\ngeschrieben nach {ZIEL}")
    print(f"  {BASIS}.inf              {B} Schaufeln, Teilung {360.0 / B:.1f} Grad")
    print(f"  {BASIS}_profile.curve    {args.nspan} Schnitte a {n_pts} Punkte, "
          f"HK-Index {te_indizes[0]}")
    print(f"  {BASIS}_hub.curve        r = {R_H * 1000:.1f} mm, "
          f"z {Z_KANAL_EIN * 1000:.1f}..{Z_KANAL_AUS * 1000:.1f} mm")
    print(f"  {BASIS}_shroud.curve     r = {R_A * 1000:.1f} mm")


if __name__ == "__main__":
    main()
