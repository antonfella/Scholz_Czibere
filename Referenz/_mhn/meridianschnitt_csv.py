r"""Meridianschnitt von MHN-1680 und konischem Saugrohr als CSV.

Halber Oeffnungswinkel der Aussenwand und mittlere Austrittsgeschwindigkeit
sind Vorgaben. Aus ``A_aus = Q / c_aus`` wird die notwendige Saugrohrlaenge
bestimmt. Die freigegebene RTZT-Datei liefert Vorder- und Hinterkante.

    python Referenz\_mhn\meridianschnitt_csv.py
    python Referenz\_mhn\meridianschnitt_csv.py --halbwinkel 4.0 \
        --austrittsgeschwindigkeit 4.60
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

HIER = Path(__file__).resolve().parent
ROOT = HIER.parents[1]
sys.path.insert(0, str(ROOT / "src"))

from inverse_design.draft_tube import ConicalDraftTube  # noqa: E402
from inverse_design.rtzt import read_rtzt  # noqa: E402

R_NABE = 0.378
R_KRANZ = 0.840
Q_DEFAULT = 12.0
Z_EIN = 2.1968
Z_SAUGROHR_START = 3.4059
Z_NABENKONUS_SPITZE = 4.6500
RTZT = HIER / "MHN1680_inverse.rtzt"
CSV_DEFAULT = HIER / "MHN1680_meridianschnitt_saugrohr.csv"

FELDER = [
    "kurve",
    "punkt",
    "bereich",
    "z_m",
    "r_m",
    "r_nabe_m",
    "r_aussen_m",
    "flaeche_m2",
    "c_m_m_s",
    "volumenstrom_m3_s",
    "halbwinkel_deg",
    "c_austritt_soll_m_s",
    "z_saugrohr_start_m",
    "z_austritt_m",
]


def _zahl(wert) -> str:
    return "" if wert is None else f"{float(wert):.8f}"


def erzeuge_zeilen(
    *,
    halbwinkel: float,
    austrittsgeschwindigkeit: float,
    volumenstrom: float,
    z_start: float,
    hub_apex_z: float,
    n_kanal: int,
    n_saugrohr: int,
):
    rohr = ConicalDraftTube.from_outlet_velocity(
        z_start=z_start,
        hub_radius=R_NABE,
        shroud_radius=R_KRANZ,
        discharge=volumenstrom,
        outlet_velocity=austrittsgeschwindigkeit,
        shroud_half_angle_deg=halbwinkel,
        hub_apex_z=hub_apex_z,
    )

    z_kanal = np.linspace(Z_EIN, z_start, n_kanal)
    z_rohr = np.linspace(z_start, rohr.z_outlet, n_saugrohr)[1:]
    z = np.concatenate([z_kanal, z_rohr])
    ri = np.where(z <= z_start, R_NABE, rohr.hub_radius_at(z))
    ra = np.where(z <= z_start, R_KRANZ, rohr.shroud_radius_at(z))
    flaeche = np.pi * (ra**2 - ri**2)
    cm = volumenstrom / flaeche

    basis = {
        "volumenstrom_m3_s": _zahl(volumenstrom),
        "halbwinkel_deg": _zahl(halbwinkel),
        "c_austritt_soll_m_s": _zahl(austrittsgeschwindigkeit),
        "z_saugrohr_start_m": _zahl(z_start),
        "z_austritt_m": _zahl(rohr.z_outlet),
    }
    zeilen = []
    blade = read_rtzt(RTZT)
    z_hk_max = float((-blade.z[:, -1]).max())
    for kurve, radius in (("nabe", ri), ("kranz", ra)):
        for i, (zi, rr, rii, raa, aa, cc) in enumerate(
            zip(z, radius, ri, ra, flaeche, cm)
        ):
            if zi <= z_hk_max:
                bereich = "laufradkanal"
            elif zi < z_start:
                bereich = "anschluss"
            else:
                bereich = "saugrohr"
            zeilen.append({
                **basis,
                "kurve": kurve,
                "punkt": i,
                "bereich": bereich,
                "z_m": _zahl(zi),
                "r_m": _zahl(rr),
                "r_nabe_m": _zahl(rii),
                "r_aussen_m": _zahl(raa),
                "flaeche_m2": _zahl(aa),
                "c_m_m_s": _zahl(cc),
            })

    # Die RTZT-Datei verwendet stromab negatives z. Fuer den CFD-/CSV-Export
    # wird die axiale Koordinate gespiegelt; r bleibt unveraendert.
    radien = blade.r[:, 0]
    for kurve, z_kante in (
        ("vorderkante", -blade.z[:, 0]),
        ("hinterkante", -blade.z[:, -1]),
    ):
        for i, (zi, rr) in enumerate(zip(z_kante, radien)):
            zeilen.append({
                **basis,
                "kurve": kurve,
                "punkt": i,
                "bereich": "laufradkante",
                "z_m": _zahl(zi),
                "r_m": _zahl(rr),
                "r_nabe_m": "",
                "r_aussen_m": "",
                "flaeche_m2": "",
                "c_m_m_s": "",
            })
    return rohr, zeilen


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--halbwinkel", type=float, default=4.0,
                    help="halber Oeffnungswinkel der aeusseren Saugrohrwand [Grad]")
    ap.add_argument("--austrittsgeschwindigkeit", type=float, default=4.60,
                    help="vorgegebene mittlere Geschwindigkeit am Austritt [m/s]")
    ap.add_argument("--volumenstrom", type=float, default=Q_DEFAULT,
                    help="Gesamtvolumenstrom der Maschine [m3/s]")
    ap.add_argument("--z-start", type=float, default=Z_SAUGROHR_START,
                    help="Beginn von Nabenkonus und Saugrohr [m]")
    ap.add_argument("--nabenkonus-spitze", type=float, default=Z_NABENKONUS_SPITZE,
                    help="rechnerische z-Lage der Nabenkonusspitze [m]")
    ap.add_argument("--punkte-kanal", type=int, default=80)
    ap.add_argument("--punkte-saugrohr", type=int, default=100)
    ap.add_argument("--ausgabe", type=Path, default=CSV_DEFAULT)
    args = ap.parse_args()
    if args.punkte_kanal < 2 or args.punkte_saugrohr < 2:
        ap.error("beide Punktzahlen muessen mindestens 2 sein")

    rohr, zeilen = erzeuge_zeilen(
        halbwinkel=args.halbwinkel,
        austrittsgeschwindigkeit=args.austrittsgeschwindigkeit,
        volumenstrom=args.volumenstrom,
        z_start=args.z_start,
        hub_apex_z=args.nabenkonus_spitze,
        n_kanal=args.punkte_kanal,
        n_saugrohr=args.punkte_saugrohr,
    )
    args.ausgabe.parent.mkdir(parents=True, exist_ok=True)
    with args.ausgabe.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FELDER, lineterminator="\n")
        writer.writeheader()
        writer.writerows(zeilen)

    print(f"CSV: {args.ausgabe}")
    print(f"  Vorgaben: Halbwinkel {args.halbwinkel:.3f} Grad, "
          f"c_aus {args.austrittsgeschwindigkeit:.3f} m/s, Q {args.volumenstrom:.3f} m3/s")
    print(f"  Ergebnis: z_aus {rohr.z_outlet:.6f} m, "
          f"R_aus {rohr.outlet_radius:.6f} m, "
          f"A_aus {rohr.flow_area(rohr.z_outlet):.6f} m2")
    print(f"  {len(zeilen)} Zeilen: Nabe, Kranz, Vorderkante, Hinterkante")


if __name__ == "__main__":
    main()
