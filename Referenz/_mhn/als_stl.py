"""MHN-1680 als STL-Flaechensatz fuer cfMesh oder snappyHexMesh.

Erzeugt die Berandung des Rechengebiets -- ein Schaufelkanal, 60-Grad-Sektor --
als eine STL-Datei mit benannten Solids. Beide Vernetzer lesen das direkt;
cfMesh ueber `surfaceFile`, snappyHexMesh ueber `geometry`.

Solids
------
    blade     Schaufelflaeche, radial etwas in Nabe und Kranz hineingezogen
    hub       Zylinder r = 378 mm
    shroud    Zylinder r = 840 mm
    inlet     Ringsektor bei z = Z_EIN
    outlet    Ringsektor bei z = Z_AUS
    per1      periodische Flaeche, Skelettmittellinie + Teilung/2
    per2      dieselbe Flaeche, - Teilung/2  (per2 = per1 um -60 Grad gedreht)

Koordinaten: **solvereigenes System** der Auslegung, Laengen in **mm**.
Durchstroemung +z, Drehachse +z, omega = +20,944 1/s, Eintrittsdrall
+2,2399 m2/s. Es wird nichts transformiert -- siehe `als_curve.py`.

Die periodischen Flaechen
-------------------------
Die Umschlingung betraegt 65,4 Grad an der Nabe, die Teilung nur 60 -- zwei
Ebenen theta = const wuerden die Schaufel schneiden. Die periodische Flaeche
folgt deshalb der Skelettlinie und wird stromauf und stromab **mit
auslaufender Steigung** verlaengert (Hermite-artig, C1): sonst entstuende
entweder ein Knick an der Kante oder, bei ungebremster Verlaengerung der
Hinterkantensteigung, eine Umwicklung von ueber 200 Grad.

per2 entsteht aus per1 durch Drehung um genau -60 Grad. Damit ist die
rotatorische Zuordnung exakt, auch wenn die Vernetzung darauf spaeter nur
`cyclicAMI` legen kann.

Aufruf
------
    python Referenz\\_mhn\\als_stl.py [--nblade 501] [--nspan 57]
"""

import argparse
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
from als_curve import (  # noqa: E402
    N_CHORD, R_A, R_H, auslegung_felder, dicke_mit_nase, kosinusverteilung,
    nach_span, nasenanpassung, schnittkontur, stapelfaktor, wandverteilung,
)
from auslegung import B, OMEGA, RCU_EIN  # noqa: E402
from inverse_design.draft_tube import ConicalDraftTube  # noqa: E402

HIER = os.path.dirname(__file__)
ZIEL = os.path.join(HIER, "_stl")

# --- Abtastung der STL ----------------------------------------------------
#
# Eine STL ist kein Rechengitter. Sie muss die Form treffen und ANNAEHERND
# gleichseitige Dreiecke haben -- der Vernetzer verfeinert selbst. Die
# Kosinusverteilung von `als_curve` (0,3 mm an der Nase) gegen einen radialen
# Abstand von bis zu 17 mm ergab Seitenverhaeltnisse bis 795 und kleinste
# Winkel von 0,07 Grad. Solche Splitter bringen die Flaechenschnitte und die
# Featureerkennung von snappyHexMesh und cfMesh durcheinander.
#
# Deshalb hier: Umfangsabtastung nach BOGENLAENGE mit einer Schrittweite, die
# von H_KANTE an Vorder- und Hinterkante auf H_MITTE anwaechst, und radial
# gleichverteilt mit vergleichbarer Schrittweite. Verhaeltnis damit rund 3.
N_UMFANG = 400          # Punkte je geschlossener Kontur
N_SPAN = 116            # Spannweitenschnitte, gleichverteilt (~4 mm)
H_KANTE = 0.0015        # [m] Zielschrittweite an VK und HK
H_MITTE = 0.0050        # [m] Zielschrittweite im mittleren Sehnenbereich
D_RAMPE = 0.040         # [m] Bogenlaenge, ueber die H_KANTE auf H_MITTE laeuft

Z_EIN = 2.1968          # [m]
Z_AUS = 4.4639
UEBERSTAND = 0.005      # [m] Schaufel in Nabe und Kranz hineingezogen
L_BLEND = 0.250         # [m] Auslauflaenge der Steigung der periodischen Flaeche
L_STEIGUNG = 0.060      # [m] Bogenlaenge, ueber die die Kantensteigung gefittet wird
N_Z_PER = 400           # Punkte der periodischen Flaeche in z
N_R_PER = 60            # dito radial
N_UMF = 90              # Umfangsaufloesung von Nabe, Kranz, Ein- und Auslass


# ==========================================================================
# STL
# ==========================================================================

def dreiecke_aus_gitter(p: np.ndarray, geschlossen_i: bool = False) -> np.ndarray:
    """Strukturiertes Punktgitter (ni, nj, 3) -> Dreiecke (n, 3, 3)."""
    ni, nj, _ = p.shape
    ii = np.arange(ni if geschlossen_i else ni - 1)
    i2 = (ii + 1) % ni
    a = p[ii[:, None], np.arange(nj - 1)[None, :]]
    b = p[i2[:, None], np.arange(nj - 1)[None, :]]
    c = p[i2[:, None], np.arange(1, nj)[None, :]]
    d = p[ii[:, None], np.arange(1, nj)[None, :]]
    t1 = np.stack([a, b, c], axis=-2).reshape(-1, 3, 3)
    t2 = np.stack([a, c, d], axis=-2).reshape(-1, 3, 3)
    return np.concatenate([t1, t2], axis=0)


def schreibe_stl(pfad: str, solids: dict) -> None:
    """Mehrere benannte Solids in eine ASCII-STL."""
    with open(pfad, "w", encoding="ascii", newline="\n") as fh:
        for name, tris in solids.items():
            fh.write(f"solid {name}\n")
            v0, v1, v2 = tris[:, 0], tris[:, 1], tris[:, 2]
            n = np.cross(v1 - v0, v2 - v0)
            laenge = np.linalg.norm(n, axis=1, keepdims=True)
            n = np.divide(n, np.where(laenge < 1e-300, 1e-300, laenge))
            for k in range(tris.shape[0]):
                fh.write(f"  facet normal {n[k, 0]:.6e} {n[k, 1]:.6e} {n[k, 2]:.6e}\n")
                fh.write("    outer loop\n")
                for v in tris[k]:
                    fh.write(f"      vertex {v[0]:.6e} {v[1]:.6e} {v[2]:.6e}\n")
                fh.write("    endloop\n  endfacet\n")
            fh.write(f"endsolid {name}\n")


def schreibe_stl_binaer(pfad: str, tris: np.ndarray) -> None:
    """Ein Solid als binaere STL -- rund fuenfmal kleiner und viel schneller
    einzulesen als ASCII. Binaere STL kennt keine Solid-Namen, deshalb je
    Patch eine eigene Datei (snappyHexMesh referenziert sie einzeln)."""
    import struct

    v0, v1, v2 = tris[:, 0], tris[:, 1], tris[:, 2]
    n = np.cross(v1 - v0, v2 - v0)
    laenge = np.linalg.norm(n, axis=1, keepdims=True)
    n = np.divide(n, np.where(laenge < 1e-300, 1e-300, laenge))
    with open(pfad, "wb") as fh:
        fh.write(b"\0" * 80)
        fh.write(struct.pack("<I", tris.shape[0]))
        satz = np.concatenate([n[:, None, :], tris], axis=1).astype("<f4")
        for k in range(tris.shape[0]):
            fh.write(satz[k].tobytes())
            fh.write(b"\0\0")


def zyl_nach_kart(r, theta, z) -> np.ndarray:
    """(r, theta, z) in m -> (x, y, z) in mm. Skalare werden mitgezogen."""
    r, theta, z = np.broadcast_arrays(*np.atleast_1d(r, theta, z))
    return np.stack([r * np.cos(theta) * 1000.0,
                     r * np.sin(theta) * 1000.0,
                     z * 1000.0], axis=-1)


def axiales_gitter(stuetzstellen, n=N_Z_PER) -> np.ndarray:
    """Stueckweise gleichverteiltes z-Gitter, das alle Stuetzstellen trifft."""
    p = np.unique(np.asarray(stuetzstellen, dtype=float))
    if p.size < 2 or np.any(np.diff(p) <= 0.0):
        raise ValueError("axiale Stuetzstellen muessen streng steigen")
    laengen = np.diff(p)
    intervalle = np.maximum(1, np.rint((n - 1) * laengen / laengen.sum()).astype(int))
    teile = [np.linspace(a, b, k + 1) for a, b, k in zip(p[:-1], p[1:], intervalle)]
    return np.concatenate([teile[0], *[t[1:] for t in teile[1:]]])


def rotationswand(z, r, theta_mitte, teilung, n_umfang=N_UMF) -> np.ndarray:
    """Sektor einer Rotationswand; ein letzter Punkt auf der Achse ist erlaubt."""
    z = np.asarray(z, dtype=float)
    r = np.asarray(r, dtype=float)
    theta_mitte = np.asarray(theta_mitte, dtype=float)
    if z.shape != r.shape or z.shape != theta_mitte.shape or z.size < 2:
        raise ValueError("z, r und theta_mitte brauchen dieselbe Laenge >= 2")
    if np.any(r < 0.0) or np.any(np.diff(z) <= 0.0):
        raise ValueError("Rotationswand braucht steigendes z und nichtnegative Radien")

    positiv = np.flatnonzero(r > 1e-12)
    if positiv.size < 2 or not np.array_equal(positiv, np.arange(positiv[-1] + 1)):
        raise ValueError("nur eine einzelne Konusspitze am Wandende ist zulaessig")
    letzte = positiv[-1]
    gitter = np.empty((letzte + 1, n_umfang, 3))
    for i in range(letzte + 1):
        th = np.linspace(theta_mitte[i] - 0.5 * teilung,
                         theta_mitte[i] + 0.5 * teilung, n_umfang)
        gitter[i] = zyl_nach_kart(r[i], th, z[i])
    tris = dreiecke_aus_gitter(gitter)

    if letzte + 1 < r.size:
        if letzte + 2 != r.size or r[-1] > 1e-12:
            raise ValueError("hinter einer Konusspitze darf die Wand nicht weiterlaufen")
        ring = gitter[-1]
        spitze = zyl_nach_kart(0.0, theta_mitte[-1], z[-1])[0]
        fan = np.stack([
            ring[:-1],
            np.broadcast_to(spitze, ring[:-1].shape),
            ring[1:],
        ], axis=1)
        tris = np.concatenate([tris, fan], axis=0)
    return tris


# ==========================================================================
# Periodische Mittellinie
# ==========================================================================

def _im_polygon(punkte, polygon):
    """Punkt-in-Polygon per Strahlverfahren, vektorisiert."""
    x, y = punkte[:, 0], punkte[:, 1]
    px, py = polygon[:, 0], polygon[:, 1]
    qx, qy = np.roll(px, -1), np.roll(py, -1)
    drin = np.zeros(x.size, dtype=bool)
    for k in range(px.size):
        a = (py[k] > y) != (qy[k] > y)
        with np.errstate(divide="ignore", invalid="ignore"):
            xs = px[k] + (y - py[k]) * (qx[k] - px[k]) / (qy[k] - py[k])
        drin ^= a & (x < xs)
    return drin


def flaeche_mit_loch(rand, loch, h):
    """Ebene Flaeche zwischen einer aeusseren Randkurve und einem Loch.

    Beide Kurven werden als geschlossene Polygone uebergeben und **unveraendert
    als Dreieckskanten uebernommen** -- nur so passt die Vernetzung Knoten auf
    Knoten zu den angrenzenden Flaechen. Dazwischen ein Punktraster im Abstand
    h, danach Delaunay und Wegwerfen aller Dreiecke, deren Schwerpunkt
    ausserhalb des Randes oder innerhalb des Lochs liegt.

    Gebraucht wird das fuer Nabe und Kranz: die Schaufel muss dort ein **Loch**
    haben, nicht durch die Wand hindurchstecken. Sich durchdringende Flaechen
    sind der Grund, warum cfMesh 563 Zellen mit negativem Volumen erzeugt hat.
    """
    from scipy.spatial import Delaunay

    from scipy.spatial import cKDTree

    x0, x1 = rand[:, 0].min(), rand[:, 0].max()
    y0, y1 = rand[:, 1].min(), rand[:, 1].max()
    baum_loch = cKDTree(loch)
    baum_rand = cKDTree(rand)

    # Gestaffeltes Raster: fein am Loch, grob weiter draussen. Ein einziges
    # Raster kann es nicht: die Konturpunkte liegen an der Vorderkante 1,5 mm
    # auseinander, ein 5-mm-Raster daneben zwingt Delaunay zu Splittern
    # (gemessen 0,15 Grad). Versatzringe entlang der Kurven waren die erste
    # Idee und machten es schlimmer (Seitenverhaeltnis bis 93) -- sie legen
    # Punkte auf fast dieselbe Stelle.
    # Nur am Loch verfeinern. Wird auch nach aussen hin vergroebert, laesst
    # Delaunay Randkanten aus (gemessen 138 statt 6 offene Kanten) -- scipy
    # kann keine erzwungenen Kanten, die Randtreue haengt allein daran, dass
    # die Randpunkte dichter liegen als das Innenraster.
    baender = ((0.0, 5.0 * h, 0.5 * h), (5.0 * h, 1e9, h))
    teile = []
    for d_lo, d_hi, hh in baender:
        gx = np.arange(x0 + 0.5 * hh, x1, hh)
        gy = np.arange(y0 + 0.5 * hh, y1, hh)
        g = np.stack(np.meshgrid(gx, gy, indexing="ij"), axis=-1).reshape(-1, 2)
        d = baum_loch.query(g)[0]
        g = g[(d >= d_lo) & (d < d_hi)]
        teile.append(g)
    kandidaten = np.vstack(teile)

    behalten = _im_polygon(kandidaten, rand) & ~_im_polygon(kandidaten, loch)
    lokal = np.clip(baum_loch.query(kandidaten)[0] / (5.0 * h), 0.0, 1.0)
    mindest = 0.45 * (0.5 * h + (h - 0.5 * h) * lokal)
    behalten &= baum_loch.query(kandidaten)[0] > mindest
    # Zum AEUSSEREN Rand bewusst mehr Abstand: liegt ein Innenpunkt zu dicht
    # daran, ueberspringt Delaunay die Randkante und es entsteht ein Schlitz
    # in der Gebietsberandung (gemessen 150 statt 6 offene Kanten bei 0,45 h).
    behalten &= baum_rand.query(kandidaten)[0] > 0.75 * h
    punkte = np.vstack([rand, loch, kandidaten[behalten]])

    tri = Delaunay(punkte)
    ecken = punkte[tri.simplices]

    # Nur der Schwerpunkt. Zusaetzlich die Kantenmitten zu pruefen liegt nahe
    # (Delaunay ueberbrueckt an duennen Stellen), verwirft aber entlang des
    # gekruemmten Aussenrandes zu viel: gemessen 4168 statt 147 offene Kanten.
    schwer = ecken.mean(axis=1)
    gut = _im_polygon(schwer, rand) & ~_im_polygon(schwer, loch)
    return punkte, tri.simplices[gut]


def kontur_nach_bogenlaenge(kz, ky, n=N_UMFANG):
    """Geschlossene Kontur neu abtasten: Schrittweite H_KANTE an den Kanten,
    H_MITTE dazwischen. Ergibt annaehernd gleichseitige Dreiecke.

    Umgesetzt ueber die Dichte w(s) = Integral ds/h(s): gleiche Schritte in w
    bedeuten Schritte der Laenge h(s) in s.
    """
    p = np.column_stack([kz, ky])
    d = np.linalg.norm(np.diff(np.vstack([p, p[:1]]), axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(d)])          # (n+1,), s[-1] = Umfang

    # Bogenabstand zur Vorderkante (Index 0) bzw. zur Hinterkantenmitte
    i_hk = int(np.argmax(kz))
    d_le = np.minimum(s[:-1], s[-1] - s[:-1])
    d_te = np.abs(s[:-1] - s[i_hk])
    naehe = np.minimum(d_le, d_te)
    h = H_KANTE + (H_MITTE - H_KANTE) * np.clip(naehe / D_RAMPE, 0.0, 1.0)

    w = np.concatenate([[0.0], np.cumsum(d / h)])
    wq = np.linspace(0.0, w[-1], n, endpoint=False)
    sq = np.interp(wq, w, s)
    pz = np.interp(sq, s, np.concatenate([kz, kz[:1]]))
    py = np.interp(sq, s, np.concatenate([ky, ky[:1]]))
    return pz, py


def kantensteigung(z_bl, f_bl, am_anfang: bool) -> float:
    """d theta / dz an Vorder- bzw. Hinterkante, als Ausgleichsgerade.

    **Nicht** aus dem ersten bzw. letzten Intervall: die Kosinusverteilung hat
    dort Schrittweiten von Bruchteilen eines Millimeters, die Einpunkt-
    Differenz ist entsprechend verrauscht. Mit L_BLEND = 250 mm multipliziert
    ergab das Ausschlaege, die den periodischen Flaechen Knicke von bis zu
    64 Grad eingetragen haben. Gefittet wird ueber L_STEIGUNG Bogenlaenge.
    """
    if am_anfang:
        sel = z_bl <= z_bl[0] + L_STEIGUNG
    else:
        sel = z_bl >= z_bl[-1] - L_STEIGUNG
    if sel.sum() < 3:
        sel = np.zeros_like(z_bl, dtype=bool)
        if am_anfang:
            sel[:5] = True
        else:
            sel[-5:] = True
    steigung, _ = np.polyfit(z_bl[sel], f_bl[sel], 1)
    return float(steigung)


def periodische_mittellinie(z_bl, f_bl, z_gitter):
    """theta der Mittellinie ueber z, mit auslaufender Steigung ausserhalb.

    Innerhalb der Schaufel ist es die Skelettlinie. Stromauf und stromab wird
    mit ``h(u) = u - u^2/2`` verlaengert: Wert und Steigung stimmen an der
    Kante, die Steigung laeuft ueber L_BLEND auf null aus und die Linie bleibt
    danach konstant. C1 und ohne Umwicklung.
    """
    z_le, z_te = z_bl[0], z_bl[-1]
    s_le = kantensteigung(z_bl, f_bl, True)
    s_te = kantensteigung(z_bl, f_bl, False)
    innen = PchipInterpolator(z_bl, f_bl)

    th = np.empty_like(z_gitter)
    for i, zi in enumerate(z_gitter):
        if zi < z_le:
            u = min((z_le - zi) / L_BLEND, 1.0)
            th[i] = f_bl[0] - s_le * L_BLEND * (u - 0.5 * u * u)
        elif zi > z_te:
            u = min((zi - z_te) / L_BLEND, 1.0)
            th[i] = f_bl[-1] + s_te * L_BLEND * (u - 0.5 * u * u)
        else:
            th[i] = innen(zi)
    return th


# ==========================================================================
# Hauptlauf
# ==========================================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nblade", type=int, default=501)
    ap.add_argument("--nspan", type=int, default=N_SPAN)
    ap.add_argument("--neta", type=int, default=33)
    ap.add_argument("--saugrohr", action="store_true",
                    help="Nabenkonus und gerades konisches Saugrohr anbauen")
    ap.add_argument("--saugrohr-halbwinkel", type=float, default=4.0,
                    help="Halboeffnungswinkel der Aussenwand in Grad")
    ap.add_argument("--nabenkonus-spitze", type=float, default=4.65,
                    help="rechnerische z-Lage der Nabenkonusspitze in m; muss hinter dem Auslass liegen")
    ap.add_argument("--auslass-z", type=float, default=Z_AUS,
                    help="z-Lage des Saugrohraustritts in m")
    args = ap.parse_args()

    teilung = 2.0 * np.pi / B
    print(f"Auslegung: n_blade = {args.nblade}, Teilung {np.degrees(teilung):.1f} Grad")
    d = auslegung_felder(args.nblade, args.neta)

    # Spannweitig GLEICHVERTEILT. Die Wandverdichtung aus als_curve.py gehoert
    # in ein Rechengitter, nicht in eine STL: sie erzeugt hier nur radiale
    # Abstaende von 0,25 mm an den Waenden gegen 17 mm in der Mitte und damit
    # die Splitterdreiecke.
    eta_q = np.linspace(0.0, 1.0, args.nspan)
    r = nach_span(d["r"], d["eta"], eta_q)
    z = nach_span(d["z"], d["eta"], eta_q)
    f = nach_span(d["f"], d["eta"], eta_q)
    t_n = nach_span(d["t_n"], d["eta"], eta_q)
    t_th = nach_span(d["t_th"], d["eta"], eta_q)
    radien = r[0, :]

    xi = d["xi"]
    mhat = (xi - xi[0]) / (xi[-1] - xi[0])
    mhat_q = kosinusverteilung(N_CHORD)

    # --- Schaufelflaeche ---------------------------------------------------
    # Gleiche Konstruktion wie in als_curve.py: Skelettlinie +- halbe
    # Umfangsdicke, also exakt geometry.build_blade. Stapelfaktor k von den
    # Randartefakten befreit, Nase per Potenzgesetz.
    konturen, skelett = [], []
    for j in range(args.nspan):
        k_j = stapelfaktor(mhat, t_n[:, j], t_th[:, j])
        a_n, p_n = nasenanpassung(mhat, t_n[:, j])

        z_j = PchipInterpolator(mhat, z[:, j])(mhat_q)
        f_j = PchipInterpolator(mhat, f[:, j])(mhat_q)
        tn_j = dicke_mit_nase(mhat_q, mhat, t_n[:, j], a_n, p_n)
        tth_j = PchipInterpolator(mhat, k_j)(mhat_q) * tn_j
        tth_j[0] = 0.0

        rj = float(radien[j])
        kz, ky, _, _ = schnittkontur(z_j, rj * f_j, tth_j)
        kz, ky = kontur_nach_bogenlaenge(kz, ky)
        konturen.append((kz, ky / rj))
        skelett.append((z_j, f_j))

    n_pt = konturen[0][0].size
    kz_alle = np.array([k[0] for k in konturen])
    kt_alle = np.array([k[1] for k in konturen])

    # Der Diffusor beginnt erst stromab des letzten Schaufelpunktes. Damit
    # bleiben Schaufel/Wand-Verschneidung und die validierte Laufradgeometrie
    # unveraendert. Die vorhandene Auslassebene bleibt per Default erhalten;
    # die Erweiterung isoliert also die Form, nicht die Domaenenlaenge.
    # 100 mm zylindrischer Beruhigungs-/Anschlussabschnitt hinter der letzten
    # Hinterkante. Dadurch liegt die Schaufelbohrung nicht auf dem Wandknick
    # und die Prismenschichten koennen sauber in den Konus uebergehen.
    z_saugrohr_start = float(kz_alle.max() + 0.100)
    if args.saugrohr:
        rohr = ConicalDraftTube(
            z_start=z_saugrohr_start,
            z_outlet=args.auslass_z,
            hub_radius=R_H,
            shroud_radius=R_A,
            shroud_half_angle_deg=args.saugrohr_halbwinkel,
            hub_apex_z=args.nabenkonus_spitze,
        )
        if rohr.hub_apex_z <= rohr.z_outlet:
            raise ValueError(
                "Die Nabenkonusspitze muss fuer den periodischen CFD-Sektor hinter "
                "dem Auslass liegen; auf der Achse kollabiert cyclicAMI."
            )
        ziel = os.path.join(HIER, "_stl_saugrohr")
        stamm = "MHN1680_saugrohr"
        print("\nSaugrohrgeometrie")
        print(f"  Start z = {rohr.z_start:.4f} m, Auslass z = {rohr.z_outlet:.4f} m")
        print(f"  Aussen-Halbwinkel {rohr.shroud_half_angle_deg:.2f} Grad, "
              f"R_Auslass = {rohr.outlet_radius:.4f} m")
        print(f"  rechnerische Nabenkonusspitze z = {rohr.hub_apex_z:.4f} m "
              f"(hinter Auslass), Halbwinkel {rohr.hub_cone_half_angle_deg:.2f} Grad")
        print(f"  R_Nabe am numerischen Auslass = "
              f"{rohr.hub_radius_at(rohr.z_outlet):.4f} m")
        print(f"  Flaechenverhaeltnis A_aus/A_ein = {rohr.area_ratio:.3f}, "
              f"ideale Rueckgewinnung bei Q=12: {rohr.ideal_recovery_head(12.0):.3f} m")
    else:
        rohr = None
        ziel = ZIEL
        stamm = "MHN1680"
    os.makedirs(ziel, exist_ok=True)

    # Die Schaufel endet EXAKT an r = R_H und r = R_A. Der frueher verwendete
    # Ueberstand von 5 mm liess sie durch die Waende hindurchstecken; cfMesh
    # kennt keine Boolesche Verschneidung und erzeugte daraus 563 Zellen mit
    # negativem Volumen. Stattdessen bekommen Nabe und Kranz ein Loch, dessen
    # Rand aus GENAU diesen Konturpunkten besteht.
    r_reihe = radien
    blatt = np.empty((n_pt, r_reihe.size, 3))
    for j, rj in enumerate(r_reihe):
        blatt[:, j, :] = zyl_nach_kart(rj, kt_alle[j], kz_alle[j])
    tri_blatt = dreiecke_aus_gitter(blatt, geschlossen_i=True)
    print(f"blade   {tri_blatt.shape[0]:7d} Dreiecke  "
          f"({n_pt} Kontur x {r_reihe.size} radial, r {r_reihe[0]:.3f}..{r_reihe[-1]:.3f} m)")

    # --- periodische Flaechen ---------------------------------------------
    if rohr is None:
        z_gitter = np.linspace(Z_EIN, Z_AUS, N_Z_PER)
    else:
        # Die AMI-Patches werden nicht genau am Knick der Wandsteigung
        # getrennt, sondern 100 mm stromab auf einer glatten Konusflaeche.
        # Sonst bleibt je eine Randflaeche nur teilweise ueberdeckt.
        z_ami_split = rohr.z_start + min(0.100, 0.2 * (rohr.z_outlet - rohr.z_start))
        z_layer_start = float(kz_alle.min() - 0.100)
        z_layer_end = float(rohr.z_outlet - 0.080)
        z_gitter = axiales_gitter(
            [Z_EIN, z_layer_start, rohr.z_start, z_ami_split,
             z_layer_end, rohr.z_outlet], N_Z_PER
        )
    r_basis = np.linspace(R_H, R_A, N_R_PER)
    th_basis = np.empty((z_gitter.size, N_R_PER))
    for j, rj in enumerate(r_basis):
        # Skelettlinie auf diesem Radius interpolieren
        k = np.interp(rj, radien, np.arange(args.nspan))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), args.nspan - 1)
        w = k - k0
        z_bl = (1 - w) * skelett[k0][0] + w * skelett[k1][0]
        f_bl = (1 - w) * skelett[k0][1] + w * skelett[k1][1]
        th_basis[:, j] = periodische_mittellinie(z_bl, f_bl, z_gitter)

    if rohr is None:
        r_innen = np.full(z_gitter.size, R_H)
        r_aussen = np.full(z_gitter.size, R_A)
    else:
        r_innen = rohr.hub_radius_at(z_gitter)
        r_aussen = rohr.shroud_radius_at(z_gitter)
    eta_per = np.linspace(0.0, 1.0, N_R_PER)
    rr = r_innen[:, None] + eta_per[None, :] * (r_aussen - r_innen)[:, None]
    th_mitte = np.empty_like(rr)
    for i in range(z_gitter.size):
        th_mitte[i] = np.interp(rr[i], r_basis, th_basis[i],
                                left=th_basis[i, 0], right=th_basis[i, -1])

    zz = np.broadcast_to(z_gitter[:, None], th_mitte.shape)
    per1 = zyl_nach_kart(rr, th_mitte + 0.5 * teilung, zz)
    per2 = zyl_nach_kart(rr, th_mitte - 0.5 * teilung, zz)
    tri_per1 = dreiecke_aus_gitter(per1)
    tri_per2 = dreiecke_aus_gitter(per2)
    print(f"per1/2  {tri_per1.shape[0]:7d} Dreiecke je Seite")

    # --- Nabe, Kranz, Ein- und Auslass ------------------------------------
    def mantel(radius, loch_index, z_wand=None, tm_wand=None):
        """Zylindermantel mit dem Schaufelfuss bzw. der Schaufelspitze als Loch.

        Vernetzt wird in der abgewickelten Ebene (z, radius*theta); bei
        konstantem Radius ist sie euklidisch, die Rueckabbildung also exakt.
        Der Lochrand besteht aus genau den Konturpunkten des betreffenden
        Schaufelschnitts -- damit passen Wand und Schaufel Knoten auf Knoten.
        """
        z_wand = z_gitter if z_wand is None else np.asarray(z_wand)
        if tm_wand is None:
            k = np.interp(radius, r_basis, np.arange(N_R_PER))
            k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), N_R_PER - 1)
            w = k - k0
            tm = (1 - w) * th_basis[:, k0] + w * th_basis[:, k1]
        else:
            tm = np.asarray(tm_wand)

        # aeusserer Rand, gegen den Uhrzeigersinn: per2-Kante, Auslass,
        # per1-Kante zurueck, Einlass
        y_u = radius * (tm - 0.5 * teilung)
        y_o = radius * (tm + 0.5 * teilung)
        stirn_a = np.linspace(y_u[-1], y_o[-1], N_UMF)[1:-1]
        stirn_e = np.linspace(y_o[0], y_u[0], N_UMF)[1:-1]
        rand = np.vstack([
            np.column_stack([z_wand, y_u]),
            np.column_stack([np.full(stirn_a.size, z_wand[-1]), stirn_a]),
            np.column_stack([z_wand[::-1], y_o[::-1]]),
            np.column_stack([np.full(stirn_e.size, z_wand[0]), stirn_e]),
        ])

        loch = np.column_stack([kz_alle[loch_index],
                                radius * kt_alle[loch_index]])

        punkte, simplizes = flaeche_mit_loch(rand, loch, H_MITTE)
        theta = punkte[:, 1] / radius
        xyz = zyl_nach_kart(radius, theta, punkte[:, 0])
        return xyz[simplizes]

    def stirn(i):
        """Ringsektor oder, hinter der Konusspitze, Kreissektor."""
        r_linie = rr[i]
        tm_linie = th_mitte[i]
        z0 = z_gitter[i]
        start = 0 if r_linie[0] > 1e-12 else 1
        gitter = np.empty((N_R_PER - start, N_UMF, 3))
        for j in range(start, N_R_PER):
            th = np.linspace(tm_linie[j] - 0.5 * teilung,
                             tm_linie[j] + 0.5 * teilung, N_UMF)
            gitter[j - start] = zyl_nach_kart(r_linie[j], th, z0)
        tris = dreiecke_aus_gitter(gitter)
        if start:
            spitze = zyl_nach_kart(0.0, tm_linie[0], z0)[0]
            ring = gitter[0]
            fan = np.stack([
                np.broadcast_to(spitze, ring[:-1].shape),
                ring[1:],
                ring[:-1],
            ], axis=1)
            tris = np.concatenate([fan, tris], axis=0)
        return tris

    if rohr is None:
        solids = {
            "blade": tri_blatt,
            "hub": mantel(R_H, 0),
            "shroud": mantel(R_A, args.nspan - 1),
            "inlet": stirn(0),
            "outlet": stirn(-1),
            "per1": tri_per1,
            "per2": tri_per2,
        }
    else:
        i_start = int(np.flatnonzero(np.isclose(z_gitter, rohr.z_start, atol=1e-12))[0])
        i_ami = int(np.flatnonzero(np.isclose(z_gitter, z_ami_split, atol=1e-12))[0])
        i_layer_start = int(np.flatnonzero(
            np.isclose(z_gitter, z_layer_start, atol=1e-12))[0])
        i_layer_end = int(np.flatnonzero(
            np.isclose(z_gitter, z_layer_end, atol=1e-12))[0])
        tri_per1_laufrad = dreiecke_aus_gitter(per1[:i_ami + 1])
        tri_per2_laufrad = dreiecke_aus_gitter(per2[:i_ami + 1])
        tri_per1_saugrohr = dreiecke_aus_gitter(per1[i_ami:])
        tri_per2_saugrohr = dreiecke_aus_gitter(per2[i_ami:])
        solids = {
            "blade": tri_blatt,
            "hub_inlet": rotationswand(
                z_gitter[:i_layer_start + 1], r_innen[:i_layer_start + 1],
                th_mitte[:i_layer_start + 1, 0], teilung,
            ),
            "hub": mantel(R_H, 0, z_gitter[i_layer_start:i_start + 1],
                           th_mitte[i_layer_start:i_start + 1, 0]),
            "hub_cone": rotationswand(
                z_gitter[i_start:i_layer_end + 1],
                r_innen[i_start:i_layer_end + 1],
                th_mitte[i_start:i_layer_end + 1, 0], teilung,
            ),
            "hub_outlet": rotationswand(
                z_gitter[i_layer_end:], r_innen[i_layer_end:],
                th_mitte[i_layer_end:, 0], teilung,
            ),
            "shroud_inlet": rotationswand(
                z_gitter[:i_layer_start + 1], r_aussen[:i_layer_start + 1],
                th_mitte[:i_layer_start + 1, -1], teilung,
            ),
            "shroud": mantel(
                R_A, args.nspan - 1, z_gitter[i_layer_start:i_start + 1],
                th_mitte[i_layer_start:i_start + 1, -1],
            ),
            "draft_tube": rotationswand(
                z_gitter[i_start:i_layer_end + 1],
                r_aussen[i_start:i_layer_end + 1],
                th_mitte[i_start:i_layer_end + 1, -1], teilung,
            ),
            "draft_outlet": rotationswand(
                z_gitter[i_layer_end:], r_aussen[i_layer_end:],
                th_mitte[i_layer_end:, -1], teilung,
            ),
            "inlet": stirn(0),
            "outlet": stirn(-1),
            "per1": tri_per1_laufrad,
            "per2": tri_per2_laufrad,
            "per1_draft": tri_per1_saugrohr,
            "per2_draft": tri_per2_saugrohr,
        }

    # --- Zwangspruefungen --------------------------------------------------
    print("\nZwangspruefungen")
    dreh = np.array([[np.cos(-teilung), -np.sin(-teilung), 0.0],
                     [np.sin(-teilung), np.cos(-teilung), 0.0],
                     [0.0, 0.0, 1.0]])
    fehler = np.max(np.abs(tri_per1 @ dreh.T - tri_per2))
    print(f"  per2 = per1 um -60 Grad gedreht: max. Abweichung {fehler:.3e} mm")
    assert fehler < 1e-6, "periodische Flaechen sind nicht deckungsgleich"

    wrap = np.degrees(skelett[0][1][-1] - skelett[0][1][0])
    print(f"  Umschlingung Nabe {wrap:+.2f} Grad (negativ = wie die Auslegung)")
    assert wrap < 0.0, "Umschlingung positiv -- Haendigkeit gekippt"
    assert RCU_EIN > 0.0 and OMEGA > 0.0
    print(f"  Eintrittsdrall {RCU_EIN:+.4f} m2/s, omega {OMEGA:+.3f} 1/s, Stroemung +z")

    # Schaufel innerhalb der Teilung?
    br = np.hypot(blatt[..., 0], blatt[..., 1])
    bt = np.arctan2(blatt[..., 1], blatt[..., 0])
    print(f"  Schaufel r {br.min() / 1000:.4f}..{br.max() / 1000:.4f} m, "
          f"z {blatt[..., 2].min():.1f}..{blatt[..., 2].max():.1f} mm")

    # --- Ausgabe ----------------------------------------------------------
    # ASCII mit benannten Solids fuer cfMesh (dessen surfaceFeatureEdges
    # braucht die Namen), zusaetzlich je Patch eine binaere STL fuer
    # snappyHexMesh -- das spart beim Einlesen Faktor 5 an Groesse.
    pfad = os.path.join(ziel, stamm + ".stl")
    schreibe_stl(pfad, solids)
    einzeln = os.path.join(ziel, "patches")
    os.makedirs(einzeln, exist_ok=True)
    for name, t in solids.items():
        schreibe_stl_binaer(os.path.join(einzeln, f"{name}.stl"), t)

    gesamt = sum(t.shape[0] for t in solids.values())
    print(f"\ngeschrieben: {pfad}")
    for name, t in solids.items():
        mb = os.path.getsize(os.path.join(einzeln, f"{name}.stl")) / 1e6
        print(f"  {name:8s} {t.shape[0]:7d} Dreiecke   patches/{name}.stl {mb:5.1f} MB")
    print(f"  {'gesamt':8s} {gesamt:7d} Dreiecke, ASCII "
          f"{os.path.getsize(pfad) / 1e6:.1f} MB")

    # --- Punkt im Stroemungsgebiet fuer snappyHexMesh ---------------------
    # Mitte des Einlaufbereichs: auf halbem Radius, auf der Mittellinie, ein
    # Stueck stromab des Eintritts -- sicher im Fluid und weit von jeder Wand.
    i_ref = int(np.argmin(np.abs(z_gitter - (Z_EIN + 0.15))))
    j_ref = N_R_PER // 2
    p_ref = zyl_nach_kart(rr[i_ref, j_ref], th_mitte[i_ref, j_ref], z_gitter[i_ref])[0]
    print(f"\n  locationInMesh fuer snappyHexMesh (mm): "
          f"({p_ref[0]:.3f} {p_ref[1]:.3f} {p_ref[2]:.3f})")
    ecke_min = np.minimum.reduce([t.reshape(-1, 3).min(axis=0) for t in solids.values()])
    ecke_max = np.maximum.reduce([t.reshape(-1, 3).max(axis=0) for t in solids.values()])
    print(f"  Huellquader (mm): ({ecke_min[0]:.1f} {ecke_min[1]:.1f} {ecke_min[2]:.1f}) "
          f"bis ({ecke_max[0]:.1f} {ecke_max[1]:.1f} {ecke_max[2]:.1f})")


if __name__ == "__main__":
    main()
