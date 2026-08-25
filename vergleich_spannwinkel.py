#!/usr/bin/env python3
"""Vergleich zweier Laufradvarianten mit unterschiedlichem Spannwinkel phi_r.

Der Spannwinkel ist in diesem Projekt der **ueberstrichene Umfangswinkel** der
Schaufel (:func:`inverse_design.preliminary.span_angle_of_blade`), gemessen als
|theta_HK - theta_VK| je Spannweitenschnitt. Er wirkt nur bei
``Kanten(quelle="spannwinkel")``; bei ``quelle="vorlage"`` kommt die Kantenlage
aus der Vorlageschaufel und phi_r bleibt ohne Wirkung.

Aufsetzung
----------
Beide Varianten laufen **ungeglaettet** (``glaettung = 0``) und erreichen das
Konvergenzkriterium df_l2 < 0,1 Grad und dc < 1e-3.

Glaettung ist hier ausdruecklich **nicht** zu verwenden. Sie laesst zwar beide
Winkel auf feinem Gitter durchlaufen, aber ``iterate.py`` glaettet ``f`` erst
*nach* der Relaxation, waehrend ``df`` aus ``f_neu - f`` davor gebildet wird:
das Residuum bleibt dann bei df_l2 = 2,2 Grad und df_max = 11,6 Grad stehen,
unabhaengig von der Iterationszahl (geprueft bis 300). Das ist kein
Iterationsrest, sondern ein systematischer Klaffungsfehler -- die geglaettete
Mittelflaeche erfuellt die Tangentialitaetsbedingung Gl. (35) nicht. Die
Drehmomentbilanz reisst entsprechend von 0,3 auf 1,5 % auf.

Kantenlage
----------
Es gibt **keinen** ``hk_anteil``, bei dem beide Winkel laufen (Raster 0,40 ...
0,70). Jede Variante bekommt daher den Wert, bei dem sie konvergiert. Das ist
beim Vergleich mitzulesen: die Laufradlage im Rechengebiet ist nicht identisch.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "app"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "src"))

from kern import (  # noqa: E402
    Belastung, Betriebspunkt, Drall, Kanten, Meridian, Rechenoptionen,
    cfd_paket, entwerfen,
)
from inverse_design.preliminary import span_angle_of_blade  # noqa: E402
from inverse_design.rtzt import read_rtzt  # noqa: E402

BETRIEBSPUNKT = dict(d_a=2.25, nu=0.40, n_rpm=150.0, h=4.0, q=12.0, b=5, eta_h=0.92)
AUSGABE = Path(__file__).parent / "ausgabe_referenzlaufrad"
STUFE = Rechenoptionen(n_blade=61, n_eta=21, n_harmonics=2,
                       max_iterations=120, glaettung=0.0)

# (Etikett, phi_r [Grad], hk_anteil). ``None`` = Automatik, 2,5 Sehnen Nachlauf.
VARIANTEN = [
    ("A -- Vorlagenwert", 66.5, None),
    ("B -- Vorgabe 72 Grad", 72.0, 0.46),
]


def umschlingung(pfad: Path) -> tuple[float, float, float]:
    """Ueberstrichener Umfangswinkel einer .rtzt-Schaufel: min, mittel, max."""
    phi = span_angle_of_blade(read_rtzt(str(pfad)).theta)
    return float(phi.min()), float(phi.mean()), float(phi.max())


def entwurf(etikett: str, phi_r_grad: float, hk_anteil: float | None) -> dict:
    hk_text = "Automatik" if hk_anteil is None else f"{hk_anteil:.2f}"
    print(f"\n{'=' * 74}")
    print(f"VARIANTE {etikett}   phi_r = {phi_r_grad:.1f} Grad   hk_anteil = {hk_text}")
    print(f"{'=' * 74}")

    kanten = Kanten(quelle="spannwinkel", phi_r_grad=phi_r_grad, hk_anteil=hk_anteil)
    ziel = AUSGABE / f"phi_{phi_r_grad:.0f}deg"
    ziel.mkdir(parents=True, exist_ok=True)

    try:
        erg = entwerfen(Betriebspunkt(**BETRIEBSPUNKT), Belastung(), STUFE,
                        meridian=Meridian(), kanten=kanten, drall=Drall())
    except Exception as exc:  # noqa: BLE001
        print(f"  FEHLGESCHLAGEN: {exc}")
        return {"etikett": etikett, "ok": False, "fehler": str(exc)}

    kz = dict(erg.kennzahlen)
    letzte = list(erg.erg.history)[-1]
    print(f"  Durchlaeufe            : {kz['Durchlaeufe']}")
    print(f"  konvergiert            : {kz['konvergiert']}"
          f"   (df_l2 = {letzte.df_l2_deg:.4f} deg, Grenze 0,1)")
    print(f"  Versperrung min        : {kz['Versperrung min']:.4f}")
    print(f"  Moment (Druck) [Nm]    : {kz['Moment (Druck) [Nm]']:.1f}")
    print(f"  Abweichung [%]         : {kz['Abweichung [%]']:.3f}")
    print(f"  Leistung [kW]          : {kz['Leistung [kW]']:.3f}")
    print(f"  max |dp| [kPa]         : {kz['max |dp| [kPa]']:.1f}")

    cfd_paket(erg, str(ziel))
    phi_min, phi_mit, phi_max = umschlingung(ziel / "entwurf.rtzt")
    print(f"  Umschlingung gerechnet : {phi_min:.1f} .. {phi_mit:.1f} .. {phi_max:.1f} Grad")

    ergebnis = {
        "etikett": etikett,
        "phi_r_vorgabe": phi_r_grad,
        "hk_anteil": hk_anteil,
        "konvergiert": bool(kz["konvergiert"]),
        "df_l2_deg": float(letzte.df_l2_deg),
        "umschlingung": {"min": phi_min, "mittel": phi_mit, "max": phi_max},
        "kennzahlen": {k: (float(v) if isinstance(v, (int, float, np.number)) else str(v))
                       for k, v in kz.items()},
        "ok": True,
    }
    (ziel / "metadata.json").write_text(json.dumps(ergebnis, indent=2), encoding="utf-8")
    return ergebnis


def main() -> int:
    vorlage = Path(__file__).parent / "Referenz" / "_mhn" / "vorlage_MHN1550.rtzt"
    v = umschlingung(vorlage)
    print(f"Vorlage MHN1550: Umschlingung {v[0]:.1f} .. {v[1]:.1f} .. {v[2]:.1f} Grad")
    print(f"Betriebspunkt:   {BETRIEBSPUNKT}")

    laeufe = [entwurf(*v) for v in VARIANTEN]
    if not all(l["ok"] for l in laeufe):
        print("\nMindestens eine Variante ist fehlgeschlagen -- kein Vergleich.")
        return 1

    a, b = laeufe
    print(f"\n{'=' * 74}")
    print("VERGLEICH")
    print(f"{'=' * 74}")
    zeilen = [
        ("Spannwinkel Vorgabe [Grad]", a["phi_r_vorgabe"], b["phi_r_vorgabe"]),
        ("Umschlingung mittel [Grad]", a["umschlingung"]["mittel"], b["umschlingung"]["mittel"]),
        ("Residuum df_l2 [Grad]", a["df_l2_deg"], b["df_l2_deg"]),
    ] + [
        (name, a["kennzahlen"][name], b["kennzahlen"][name])
        for name in ("Moment (Druck) [Nm]", "Abweichung [%]", "Leistung [kW]",
                     "Versperrung min", "max |dp| [kPa]")
    ]
    print(f"{'Groesse':28s} {'Variante A':>14s} {'Variante B':>14s} {'Delta':>12s}")
    print("-" * 72)
    for name, x, y in zeilen:
        d = f"{y - x:+.2f}" if abs(x) < 1e-9 else f"{(y - x) / abs(x) * 100:+.2f}%"
        print(f"{name:28s} {x:>14.4f} {y:>14.4f} {d:>12s}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
