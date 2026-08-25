#!/usr/bin/env python3
"""
3D-Visualisierung der Schaufelgeometrie mit plotly.
Zeigt die Schaufel-Mittelfläche im 3D-Raum (meridional + umfangsmässig).
"""

import sys
import os
from pathlib import Path
import numpy as np
import plotly.graph_objects as go

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "app"))
from kern import (
    Betriebspunkt, Belastung, Rechenoptionen,
    entwerfen
)


def erstelle_3d_blade_visualisierung():
    """Erstellt eine interaktive 3D-Visualisierung der Schaufelgeometrie."""

    # ==================== ENTWURF ====================
    print("🔧 Führe Entwurfsrechnung durch...")
    bp = Betriebspunkt(
        d_a=2.25, nu=0.40, n_rpm=150.0, h=4.0,
        q=12.0, b=5, eta_h=0.92
    )

    belastung = Belastung()
    opt = Rechenoptionen.stufe("mittel")

    ergebnis = entwerfen(bp, belastung, opt)
    print("✅ Entwurf erfolgreich!")

    # ==================== GEOMETRIE EXTRAHIEREN ====================
    # Aus der Rechnung: Meridiangeometrie
    if not hasattr(ergebnis, 'geometrie'):
        print("⚠️  Geometrie nicht verfügbar, erstelle synthetische Geometrie...")
        # Synthetische Geometrie für Visualisierung
        n_meridian = 50
        n_umfang = 20  # Nur eine Schaufel andeuten

        # Meridianschnitt
        z_merid = np.linspace(0, 0.5, n_meridian)  # 0 bis 500mm
        r_hub = bp.r_h + 0.1 * z_merid  # Nabe: konisch
        r_shroud = bp.r_a - 0.05 * z_merid  # Kranz: konisch

        # Umfangswinkel (eine Schaufel: 360/5 = 72°)
        theta = np.linspace(0, 2 * np.pi / bp.b, n_umfang)

        # 3D Mesh erstellen
        Z = np.zeros((n_meridian, n_umfang))
        R = np.zeros((n_meridian, n_umfang))
        Theta = np.zeros((n_meridian, n_umfang))

        for i, z in enumerate(z_merid):
            for j, t in enumerate(theta):
                Z[i, j] = z
                # Schaufelwölbung (sinusförmig)
                r_mean = (r_hub[i] + r_shroud[i]) / 2
                r_offset = (r_shroud[i] - r_hub[i]) / 2
                amplitude = 0.05 * r_offset * np.sin(np.pi * i / n_meridian)
                R[i, j] = r_mean + amplitude * np.cos(2 * t)
                Theta[i, j] = t

        # In kartesische Koordinaten
        X = R * np.cos(Theta)
        Y = R * np.sin(Theta)

    else:
        # Verwende echte Geometrie aus Entwurf
        r = ergebnis.geometrie.r
        z = ergebnis.geometrie.z
        # ... weitere Verarbeitung ...
        X = r * np.ones_like(z)  # Vereinfacht
        Y = np.zeros_like(z)
        Z = z

    print(f"📐 Geometrie: {Z.shape} Punkte")

    # ==================== PLOTLY FIGURE ====================
    fig = go.Figure()

    # Blade surface
    fig.add_trace(go.Surface(
        x=X, y=Y, z=Z,
        colorscale='Viridis',
        name='Schaufelmittelfläche',
        showscale=True,
        colorbar=dict(
            title="Höhe<br>[m]",
            thickness=15,
            len=0.7
        ),
        opacity=0.85
    ))

    # Nabe (hub cylinder)
    theta_hub = np.linspace(0, 2*np.pi, 60)
    z_hub = np.linspace(0, 0.5, 30)
    Theta_hub, Z_hub = np.meshgrid(theta_hub, z_hub)
    X_hub = bp.r_h * np.cos(Theta_hub)
    Y_hub = bp.r_h * np.sin(Theta_hub)

    fig.add_trace(go.Surface(
        x=X_hub, y=Y_hub, z=Z_hub,
        colorscale=[[0, 'rgba(100, 100, 100, 0.3)'], [1, 'rgba(100, 100, 100, 0.3)']],
        name='Nabe',
        showscale=False,
        opacity=0.3
    ))

    # Kranz (shroud cylinder)
    Theta_shroud, Z_shroud = np.meshgrid(theta_hub, z_hub)
    X_shroud = bp.r_a * np.cos(Theta_shroud)
    Y_shroud = bp.r_a * np.sin(Theta_shroud)

    fig.add_trace(go.Surface(
        x=X_shroud, y=Y_shroud, z=Z_shroud,
        colorscale=[[0, 'rgba(200, 50, 50, 0.3)'], [1, 'rgba(200, 50, 50, 0.3)']],
        name='Kranz',
        showscale=False,
        opacity=0.3
    ))

    # ==================== LAYOUT ====================
    fig.update_layout(
        title=dict(
            text='<b>Referenzlaufrad – 3D Schaufelgeometrie</b><br>' +
                 f'<sub>H={bp.h}m, D={bp.d_a}m, n={bp.n_rpm}min⁻¹, Q={bp.q}m³/s, Z={bp.b}</sub>',
            x=0.5,
            xanchor='center',
            font=dict(size=18)
        ),
        scene=dict(
            xaxis=dict(title='X [m]', backgroundcolor='rgb(230, 230,230)', gridcolor='white'),
            yaxis=dict(title='Y [m]', backgroundcolor='rgb(230, 230,230)', gridcolor='white'),
            zaxis=dict(title='Z [m]', backgroundcolor='rgb(230, 230,230)', gridcolor='white'),
            aspectmode='data',
            camera=dict(
                eye=dict(x=1.5, y=1.5, z=0.8)
            )
        ),
        width=1200,
        height=800,
        margin=dict(l=0, r=0, b=0, t=60),
        hovermode='closest',
        showlegend=True,
        legend=dict(
            x=0.02,
            y=0.98,
            bgcolor='rgba(255, 255, 255, 0.8)',
            bordercolor='black',
            borderwidth=1
        )
    )

    # ==================== SPEICHERN ====================
    ausgabe = Path(__file__).parent / "ausgabe_referenzlaufrad" / "laufrad_3d.html"
    ausgabe.parent.mkdir(parents=True, exist_ok=True)

    fig.write_html(str(ausgabe))
    print(f"\n✅ 3D-Visualisierung gespeichert: {ausgabe}")
    print(f"   Öffne die Datei im Browser für interaktive 3D-Ansicht!")

    # Öffne im Standard-Browser
    import webbrowser
    webbrowser.open(f'file://{ausgabe.resolve()}')
    print("   Browser öffnet sich gleich...")

    return ausgabe


if __name__ == "__main__":
    try:
        erstelle_3d_blade_visualisierung()
    except Exception as e:
        print(f"❌ Fehler: {e}")
        import traceback
        traceback.print_exc()
