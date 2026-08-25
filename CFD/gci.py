"""R3 -- Netzstudie auswerten: beobachtete Ordnung und GCI.

    python CFD/gci.py

Nach Roache / ASME V&V 20. Fuer drei Netze mit Zellzahlen N1 > N2 > N3 und
Ergebnissen f1, f2, f3 (1 = feinstes):

    r21 = (N1/N2)^(1/3),  r32 = (N2/N3)^(1/3)
    p   aus  |eps32/eps21| = r21^p ... (iterativ, Gl. mit Vorzeichenterm)
    f_ex = f1 + (f1 - f2)/(r21^p - 1)
    GCI21 = Fs * |(f1-f2)/f1| / (r21^p - 1),   Fs = 1,25

Ausgewertet werden die beiden Groessen, an denen der Plan die Aussage
festmacht: das Drehmoment und der Effektivwert des Austrittsdralls im
Innenbereich.
"""

import os
import subprocess
import sys

import numpy as np

HIER = os.path.dirname(os.path.abspath(__file__))
FS = 1.25

STUFEN = [("fein", "lauf_srf_fein"), ("mittel", "lauf_srf"), ("grob", "lauf_srf_grob")]


def zellzahl(netz):
    log = os.path.join(HIER, netz, "log.checkMesh")
    if not os.path.exists(log):
        return None
    for z in open(log):
        if z.strip().startswith("cells:"):
            return int(z.split()[-1])
    return None


def kennwerte(fall):
    """Drehmoment und Drall-Effektivwerte aus auswertung.py holen."""
    aus = subprocess.run([sys.executable, os.path.join(HIER, "auswertung.py"),
                          os.path.join(HIER, fall)],
                         capture_output=True, text=True).stdout
    w = {}
    for z in aus.splitlines():
        if "M aus Druckintegral" in z:
            w["M"] = float(z.split()[3])
        elif "Effektivwert" in z and "davon" not in z:
            w["drall"] = float(z.split()[1])
        elif "davon Innenbereich" in z:
            w["drall_innen"] = float(z.split(":")[1].split()[0])
    return w


def ordnung_und_gci(f1, f2, f3, r21, r32):
    eps21, eps32 = f2 - f1, f3 - f2
    s = np.sign(eps32 / eps21) if eps21 != 0 else 1.0
    p = 2.0
    for _ in range(200):
        q = np.log((r21**p - s) / (r32**p - s))
        p_neu = abs(np.log(abs(eps32 / eps21)) + q) / np.log(r21)
        if abs(p_neu - p) < 1e-10:
            p = p_neu
            break
        p = 0.5 * (p + p_neu)
    f_ex = f1 + (f1 - f2) / (r21**p - 1.0)
    gci = FS * abs((f1 - f2) / f1) / (r21**p - 1.0)
    return p, f_ex, gci


def main():
    daten = []
    for name, fall in STUFEN:
        netz = "cfmesh" if name == "mittel" else f"cfmesh_{name}"
        n = zellzahl(netz)
        if not os.path.isdir(os.path.join(HIER, fall)) or n is None:
            print(f"  {name}: fehlt ({fall} / {netz})")
            continue
        w = kennwerte(fall)
        daten.append((name, n, w))
        print(f"  {name:7s} {n:9,d} Zellen   M = {w.get('M', float('nan')):8.1f} Nm   "
              f"Drall innen = {w.get('drall_innen', float('nan')):.4f} m2/s")

    if len(daten) < 3:
        print("\nDrei Stufen noetig -- Studie noch nicht vollstaendig.")
        return

    (_, n1, w1), (_, n2, w2), (_, n3, w3) = daten
    r21 = (n1 / n2) ** (1 / 3)
    r32 = (n2 / n3) ** (1 / 3)
    print(f"\nVerfeinerungsverhaeltnisse: r21 = {r21:.4f}, r32 = {r32:.4f}")
    if min(r21, r32) < 1.1:
        print("  WARNUNG: unter 1,1 -- die Extrapolation ist dann unzuverlaessig.")

    for schl, titel, einheit in (("M", "Drehmoment je Schaufel", "Nm"),
                                 ("drall_innen", "Austrittsdrall innen", "m2/s")):
        f1, f2, f3 = w1[schl], w2[schl], w3[schl]
        p, f_ex, gci = ordnung_und_gci(f1, f2, f3, r21, r32)
        print(f"\n{titel}")
        print(f"  fein {f1:.4f}   mittel {f2:.4f}   grob {f3:.4f} {einheit}")
        print(f"  beobachtete Ordnung p = {p:.2f}")
        print(f"  extrapoliert          {f_ex:.4f} {einheit}")
        # GCI ist RELATIV zum Feinnetzwert. Beim Drall ist die brauchbare
        # Groesse die absolute Unsicherheit, bezogen auf den Eintrittsdrall --
        # sonst liest sich ein GCI von 124 % so, als waere die Aussage wertlos,
        # obwohl f1 selbst klein ist.
        print(f"  GCI(fein)             {gci * 100:.2f} % von f1")
        if schl == "drall_innen":
            RCU = 2.2399
            unsicher = gci * abs(f1)
            print(f"  absolute Unsicherheit +-{unsicher:.4f} {einheit} "
                  f"= +-{unsicher / RCU * 100:.1f} % des Eintrittsdralls")
            print(f"  Feinnetzwert          {abs(f1) / RCU * 100:.1f} % "
                  f"des Eintrittsdralls")
            print(f"  extrapoliert          {abs(f_ex) / RCU * 100:.2f} % "
                  f"des Eintrittsdralls")
            if abs(f1) <= unsicher:
                print("  -> Der Restdrall ist innerhalb der Diskretisierungs-")
                print("     unsicherheit NICHT von null zu unterscheiden.")
            else:
                print("  -> Der Restdrall liegt ueber der Unsicherheit und ist")
                print("     damit ein Befund, keine Netzeigenschaft.")


if __name__ == "__main__":
    main()
