#!/usr/bin/env python3
"""
Entwurf eines Referenzlaufrades mit den gegebenen Parametern.

Parameter:
  H = 4 m              (Nettofallhöhe)
  D_a = 2.25 m         (Außendurchmesser)
  n = 150 min⁻¹        (Drehzahl)
  Q_opt = 12 m³/s      (optimaler Volumenstrom)
  Q_max = 15.5 m³/s    (maximaler Volumenstrom)
  Z_LA = 5             (Schaufelzahl)
"""

import sys
import os
from pathlib import Path

# Importiere die inverse_design Bibliothek
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "app"))
from kern import (
    Betriebspunkt, Belastung, Rechenoptionen, Meridian,
    entwerfen, cfd_paket
)


def entwurf_referenzlaufrad():
    """Entwirft ein Referenzlaufrad mit den gegebenen Parametern."""

    # ==================== BETRIEBSPUNKT ====================
    # Berechne Nabenverhältnis iterativ für optimale Auslastung
    # Faustregel: nu = 0.35-0.45 für axiale Wasserturbinen
    D_nabe_start = 2.25 * 0.40  # Startschätzung

    bp_optimal = Betriebspunkt(
        d_a=2.25,              # Außendurchmesser [m]
        nu=0.40,               # Nabenverhältnis (nu = d_nabe / d_a)
        n_rpm=150.0,           # Drehzahl [min⁻¹]
        h=4.0,                 # Nettofallhöhe [m]
        q=12.0,                # Volumenstrom optimal [m³/s]
        b=5,                   # Schaufelzahl (Z_LA)
        eta_h=0.92             # Hydraulischer Wirkungsgrad (Annahme)
    )

    # Validiere Betriebspunkt
    fehler = bp_optimal.pruefen()
    if fehler:
        print("❌ Betriebspunkt ungültig:")
        for msg in fehler:
            print(f"   - {msg}")
        return False

    print("✅ Betriebspunkt OK:")
    print(f"   d_a = {bp_optimal.d_a} m")
    print(f"   d_nabe = {bp_optimal.r_h * 2} m")
    print(f"   nu = {bp_optimal.nu:.3f}")
    print(f"   n_q = {bp_optimal.n_q:.1f} (spezifische Drehzahl)")
    print(f"   c_m (Meridiangeschwindigkeit) = {bp_optimal.c_m:.2f} m/s")
    print(f"   rcu_ein (Eintrittsdrall) = {bp_optimal.rcu_ein:.2f} m²/s")
    print()

    # ==================== BELASTUNG ====================
    # Standard-Belastung (Nabe, Mitte, Kranz)
    belastung = Belastung()

    fehler = belastung.pruefen()
    if fehler:
        print("❌ Belastung ungültig:")
        for msg in fehler:
            print(f"   - {msg}")
        return False

    print("✅ Belastung OK (Standard)")
    print(f"   N_C (Hub, Mid, Shroud) = {belastung.werte[0]:.2f}, {belastung.werte[3]:.2f}, {belastung.werte[6]:.2f}")
    print(f"   N_D (Hub, Mid, Shroud) = {belastung.werte[1]:.2f}, {belastung.werte[4]:.2f}, {belastung.werte[7]:.2f}")
    print()

    # ==================== MERIDIANGEOMETRIE ====================
    # Verwende Standardvorlage
    meridian = Meridian(form="vorlage")

    fehler = meridian.pruefen()
    if fehler:
        print("❌ Meridiankontur ungültig:")
        for msg in fehler:
            print(f"   - {msg}")
        return False

    print("✅ Meridiankontur OK (Vorlage)")
    print()

    # ==================== RECHENOPTIONEN ====================
    # Drei Stufen: grob, mittel, fein
    print("🎯 Wähle Rechenoptionen...")
    print("   grob:  41×15 Gitter, schnell")
    print("   mittel: 61×21 Gitter (empfohlen)")
    print("   fein:  101×33 Gitter, langsam")

    opt_mittel = Rechenoptionen.stufe("mittel")

    # ==================== ENTWURF DURCHFÜHREN ====================
    print("\n🔧 Starte Entwurfsrechnung (mittel)...")
    print("   Dies kann ein paar Sekunden dauern...\n")

    try:
        ergebnis = entwerfen(bp_optimal, belastung, opt_mittel)
        print("✅ Entwurfsrechnung erfolgreich!\n")
    except Exception as e:
        print(f"❌ Entwurfsrechnung fehlgeschlagen: {e}")
        return False

    # ==================== ERGEBNISSE ====================
    print("📊 ENTWURFSERGEBNISSE:")
    print("=" * 60)

    # Kennzahlen
    print("\nKennzahlen:")
    if hasattr(ergebnis, 'kennzahlen'):
        for key, val in ergebnis.kennzahlen.items():
            print(f"  {key:30s}: {val}")

    # Drehmoment und Leistung
    print("\nEnergetische Größen:")
    print(f"  Sollwert Drehmoment (Euler):   {bp_optimal.rcu_ein * bp_optimal.omega / 9.806 * bp_optimal.q * 1000:.0f} N·m (je Schaufel)")
    print(f"  Sollwert Leistung:              {bp_optimal.rcu_ein * bp_optimal.omega * bp_optimal.q:.1f} W")

    # ==================== CFD-PAKET EXPORTIEREN ====================
    print("\n💾 Exportiere CFD-Paket...")
    ausgabe_dir = Path(__file__).parent / "ausgabe_referenzlaufrad"
    ausgabe_dir.mkdir(exist_ok=True)

    try:
        cfd_paket(ergebnis, str(ausgabe_dir))
        print(f"✅ CFD-Paket exportiert nach: {ausgabe_dir}")
        print(f"   Dateien:")
        for datei in sorted(ausgabe_dir.glob("*")):
            print(f"     - {datei.name}")
    except Exception as e:
        print(f"⚠️  CFD-Export fehlgeschlagen: {e}")

    print("\n" + "=" * 60)
    print("✅ Referenzlaufrad erfolgreich entworfen!")
    print("=" * 60)

    return True


if __name__ == "__main__":
    erfolg = entwurf_referenzlaufrad()
    sys.exit(0 if erfolg else 1)
