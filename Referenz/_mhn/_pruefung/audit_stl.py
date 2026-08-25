"""Geometrieaudit des STL-Flaechensatzes.

Prueft je Solid:
  * entartete und Sliver-Dreiecke (Seitenverhaeltnis, kleinster Winkel)
  * Normalenstetigkeit zwischen Nachbardreiecken (Knickwinkel)
  * Wasserdichtheit (Kanten, die nicht genau zweimal vorkommen)
  * fuer die Schaufel zusaetzlich den spannweitigen Verlauf

    python Referenz\\_mhn\\_pruefung\\audit_stl.py [STL]
"""

import os
import sys
from collections import defaultdict

import numpy as np

HIER = os.path.dirname(os.path.abspath(__file__))
STL = os.path.join(HIER, "..", "_stl", "MHN1680.stl")


def lade_solids(pfad):
    solids, name, tris, tri = {}, None, [], []
    with open(pfad, "r", encoding="ascii") as fh:
        for zeile in fh:
            s = zeile.strip()
            if s.startswith("solid "):
                name, tris = s[6:].strip(), []
            elif s.startswith("vertex "):
                tri.append([float(v) for v in s.split()[1:4]])
                if len(tri) == 3:
                    tris.append(tri)
                    tri = []
            elif s.startswith("endsolid"):
                solids[name] = np.asarray(tris, dtype=float)
    return solids


def dreiecksmasse(t):
    a = np.linalg.norm(t[:, 1] - t[:, 0], axis=1)
    b = np.linalg.norm(t[:, 2] - t[:, 1], axis=1)
    c = np.linalg.norm(t[:, 0] - t[:, 2], axis=1)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    flaeche = 0.5 * np.linalg.norm(n, axis=1)
    laengen = np.sort(np.stack([a, b, c], axis=1), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        seitenverh = laengen[:, 2] / np.maximum(laengen[:, 0], 1e-30)
        # kleinster Winkel ueber den Kosinussatz an der kuerzesten Seite
        s0, s1, s2 = laengen[:, 0], laengen[:, 1], laengen[:, 2]
        cos = np.clip((s1**2 + s2**2 - s0**2) / (2 * s1 * s2), -1.0, 1.0)
        winkel = np.degrees(np.arccos(cos))
    return flaeche, seitenverh, winkel


def kantenbilanz(t, tol=1e-7):
    """Kanten zaehlen -- bei einer geschlossenen Flaeche genau zweimal."""
    schluessel = defaultdict(int)
    runde = lambda p: tuple(np.round(p / tol).astype(np.int64))
    for k in range(t.shape[0]):
        for i in range(3):
            p, q = runde(t[k, i]), runde(t[k, (i + 1) % 3])
            schluessel[tuple(sorted([p, q]))] += 1
    zaehl = np.array(list(schluessel.values()))
    return int(np.sum(zaehl == 1)), int(np.sum(zaehl > 2)), len(zaehl)


def knickwinkel(t, tol=1e-7):
    """Groesster Knick zwischen Dreiecken, die eine Kante teilen."""
    runde = lambda p: tuple(np.round(p / tol).astype(np.int64))
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    laenge = np.linalg.norm(n, axis=1, keepdims=True)
    n = n / np.maximum(laenge, 1e-30)
    kanten = defaultdict(list)
    for k in range(t.shape[0]):
        for i in range(3):
            p, q = runde(t[k, i]), runde(t[k, (i + 1) % 3])
            kanten[tuple(sorted([p, q]))].append(k)
    winkel = []
    for paar in kanten.values():
        if len(paar) == 2:
            c = float(np.clip(np.dot(n[paar[0]], n[paar[1]]), -1.0, 1.0))
            winkel.append(np.degrees(np.arccos(c)))
    return np.asarray(winkel)


def main():
    pfad = sys.argv[1] if len(sys.argv) > 1 else STL
    solids = lade_solids(pfad)
    print(f"{'Solid':8s} {'Dreiecke':>9s} {'A_min':>10s} {'entartet':>9s} "
          f"{'AR p99':>8s} {'AR max':>9s} {'Winkel min':>11s} {'Knick p99':>10s} "
          f"{'Knick max':>10s} {'offen':>7s} {'>2':>5s}")
    for name, t in solids.items():
        flaeche, ar, w = dreiecksmasse(t)
        entartet = int(np.sum(flaeche < 1e-9))
        offen, mehrfach, _ = kantenbilanz(t)
        kn = knickwinkel(t)
        print(f"{name:8s} {t.shape[0]:9d} {flaeche.min():10.3e} {entartet:9d} "
              f"{np.percentile(ar, 99):8.1f} {ar.max():9.1f} {w.min():11.2f} "
              f"{np.percentile(kn, 99):10.2f} {kn.max():10.2f} "
              f"{offen:7d} {mehrfach:5d}")

    # --- Wasserdichtheit der GESAMTEN Berandung -------------------------
    # Jede Kante muss genau zweimal vorkommen -- auch ueber Solidgrenzen
    # hinweg. Das ist die Bedingung, an der cfMesh haengt: eine Schaufel, die
    # durch die Wand hindurchsteckt statt dort ein Loch zu haben, laesst das
    # Gebiet auslaufen und erzeugt Zellen mit negativem Volumen.
    print("\n--- Wasserdichtheit der Gesamtflaeche ---")
    alle = np.concatenate(list(solids.values()), axis=0)
    offen, mehrfach, gesamt = kantenbilanz(alle)
    print(f"  {gesamt} Kanten, davon {offen} nur einmal, {mehrfach} mehr als zweimal")
    if offen == 0 and mehrfach == 0:
        print("  -> geschlossen")
    else:
        print("  -> NICHT geschlossen")

    # --- Schaufel: spannweitiger Verlauf --------------------------------
    print("\n--- Schaufel, spannweitig ---")
    t = solids["blade"]
    p = t.reshape(-1, 3)
    r = np.hypot(p[:, 0], p[:, 1])
    print(f"  r {r.min():.2f}..{r.max():.2f} mm")
    kn = knickwinkel(t)
    print(f"  Knickwinkel: Median {np.median(kn):.3f}  p99 {np.percentile(kn, 99):.2f}  "
          f"max {kn.max():.2f} Grad")
    schlimm = np.sum(kn > 20.0)
    print(f"  {schlimm} Kanten mit Knick > 20 Grad "
          f"({schlimm / kn.size * 100:.2f} % aller Kanten)")


if __name__ == "__main__":
    main()
