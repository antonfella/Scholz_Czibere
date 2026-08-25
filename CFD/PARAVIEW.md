# MHN-1680 in ParaView ansehen

ParaView 5.11.2 liegt unter `C:\Program Files\ParaView 5.11.2\bin\paraview.exe`.

## Fall öffnen

Datei öffnen: `CFD\lauf_nurkranz\fall.foam` (bzw. `CFD\lauf\fall.foam`).

Im Properties-Panel vor **Apply**:

- **Case Type** → `Reconstructed Case`
- **Mesh Regions** → `internalMesh` ankreuzen, dazu die Patches `blade`,
  `hub`, `shroud`, `per1`, `per2` nach Bedarf
- **Cell Arrays** → `U`, `p` (und `k`, `nut`, falls gewünscht)

Dann **Apply**. Oben rechts den Zeitschritt auf den letzten stellen.

Einheiten: Länge in **Metern**, Geschwindigkeit in m/s. **`p` ist kinematisch**
(m²/s²) — für Pascal mit ρ = 1000 multiplizieren.

## ACHTUNG bei den SRF-Läufen: `Urel`, nicht `U`

Die Fälle `lauf_srf*` sind mit **SRFSimpleFoam** gerechnet. Der speichert die
**Relativgeschwindigkeit** `Urel`. Sämtliche Vergleichsgrößen des Entwurfs --
Eintrittsdrall, Austrittsdrall, Totaldruckhöhe, Wirkungsgrad -- sind dagegen
**absolut** definiert:

    U_abs = Urel + omega x r,   omega = 20,944 1/s um +z
          = Urel + (-omega*y, omega*x, 0)

Wer `Urel` wie `U` auswertet, sieht am Austritt scheinbar Starrkörperrotation
und einen Drall von r·c_θ ≈ ω·r² (am Kranz 14,8 m²/s statt 0).

Die MRF-Läufe (`lauf`, `lauf_test`, `lauf_nurkranz`) speichern dagegen `U`
direkt — **sie tragen aber den MRF-Fehler** und sind nicht als Ergebnis zu
lesen.

| Fall | Feld | brauchbar? |
|---|---|---|
| `lauf_srf` | `Urel` | **ja — R1, das Hauptergebnis** |
| `lauf_srf_r2` | `Urel` | ja — R2, slip an Nabe und Kranz |
| `lauf_srf_grob`, `lauf_srf_fein` | `Urel` | ja — Netzstudie |
| `lauf`, `lauf_test`, `lauf_nurkranz` | `U` | nein, MRF-Fehler |
| `lauf_omega0` | `U` | nur als Kontrolllauf (ω = 0) |

## Die Prüfgröße: r·c_θ

Der Kern der Validierung ist der Austrittsdrall. In kartesischen Koordinaten
ist er erfreulich einfach:

    r * c_theta = x * U_y - y * U_x

Filter **Calculator**, *Attribute Type* `Point Data`, Result Array Name
`rCtheta`. Sollwert hinter der Hinterkante: **0 über den ganzen Radius**, am
Eintritt +2,2399 m²/s.

**Für die SRF-Läufe** (`lauf_srf*`), mit dem Führungsanteil ω(x²+y²):

    coordsX*Urel_Y - coordsY*Urel_X + 20.944*(coordsX^2 + coordsY^2)

**Für die MRF-Läufe** (`lauf*`), wo `U` schon absolut ist:

    coordsX*U_Y - coordsY*U_X

Weitere Ausdrücke, jeweils für SRF (`Urel`). Bei MRF `Urel` durch `U` ersetzen
und den ω-Term weglassen:

| Größe | Ausdruck (SRF) |
|---|---|
| Radius r | `sqrt(coordsX^2 + coordsY^2)` |
| c_θ | `(coordsX*Urel_Y - coordsY*Urel_X)/sqrt(coordsX^2+coordsY^2) + 20.944*sqrt(coordsX^2+coordsY^2)` |
| c_m | `Urel_Z` (die Achskomponente ist von der Drehung unberührt) |
| \|c\|² für die Totalhöhe | `Urel_X^2+Urel_Y^2+Urel_Z^2 + 2*20.944*(coordsX*Urel_Y-coordsY*Urel_X) + 20.944^2*(coordsX^2+coordsY^2)` |
| Totaldruckhöhe H [m] | `(p + 0.5*(<Ausdruck oben>))/9.81` |
| statischer Druck [Pa] | `1000*p` |
| relative Umfangskomponente w_θ | `(coordsX*Urel_Y - coordsY*Urel_X)/sqrt(coordsX^2+coordsY^2)` |

## Was anzusehen ist

**1. Austrittsdrall.** Filter *Slice*, Normale `(0 0 1)`, Origin z = **3.336**
(rund 30 mm hinter der Hinterkante). Darauf den Calculator mit `rCtheta`,
Farbskala symmetrisch um 0 setzen (z. B. −2,3 … +2,3). Erwartet wird flächig
Null. Zum Quantifizieren: Filter *Plot Over Line* radial durch die Ebene, oder
`python CFD\auswertung.py`.

**2. Die Kontrollebenen stromauf.** Slices bei z = 2.300 und z = 2.600, beide
vor der Vorderkante (die liegt bei 2,707 an der Nabe). Dort muss `rCtheta`
konstant +2,2399 sein und die Totaldruckhöhe darf **nicht steigen**. Genau das
war der Befund, der die MRF-Aufsetzung als fehlerhaft entlarvt hat.

**3. Schaufeldruck.** `blade` einblenden, nach `p` einfärben (×1000 für Pa).
Erwartet: Δp über der Schaufel bis 57,8 kPa, an der Hinterkante gegen null
(Kutta).

**4. Grenzschichtlagen.** Slice bei z = 3.276, stark hineinzoomen, Darstellung
**Surface With Edges**. Auf der Schaufel liegen 4 Lagen; an Nabe und Kranz ist
die erste Zelle rund 0,8 bzw. 1,1 mm dick (y⁺ 123 bzw. 287).

**5. Rückströmung am Auslass.** Slice bei z = 4.46, nach `U_Z` einfärben.
Negative Werte zeigen Rückströmung durch den Auslass — im Lauf `lauf` ging sie
bis −3,3 m/s.

## Geometrie ohne Lösung

Der reine Flächensatz liegt als `Referenz\_mhn\_stl\MHN1680.stl` (eine
ASCII-Datei mit sieben benannten Solids) und als Einzeldateien unter
`_stl\patches\`.

## Bilder ohne ParaView

    python CFD\zeige_netz.py CFD\lauf_nurkranz

legt Screenshots in `<fall>\bilder` ab.
