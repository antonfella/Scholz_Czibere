# MHN-1680 — Übergabe an die CFD

Erzeugt von `cfd_paket.py` aus dem Entwurf in `entwurf_final.py`.

## 1. Dateien

| Datei | Inhalt |
|---|---|
| `MHN1680_inverse.rtzt` | Schaufel, 20 Schnitte × 120 Punkte, Skelettfläche + Normaldicke |
| `MHN1680_kanal.csv` | Nabe- und Kranzkontur inkl. Ein- und Auslaufstrecke, 151 Punkte |
| `MHN1680_eintritt.csv` | Eintrittsprofil c_m, c_θ, r·c_θ über r |
| `MHN1680_vorhersage.csv` | radiale Sollverteilung hinter der Hinterkante |
| `MHN1680_belastung.csv` | vorgegebener Drall- und Druckverlauf über der Sehne, drei Stationen |

## 2. Konventionen — bitte zuerst lesen

**Die `.rtzt`-Datei hält die Drehrichtung nicht fest.** Sie enthält nur r, θ, z, t.
Die Ausgabedatei ist deshalb bewusst in **derselben Konvention wie die vorhandene
MHN-Schaufel** geschrieben: z fällt stromab ins Negative, θ zählt im Sinn der
Originaldatei. Nachgeprüft am Umschlingungswinkel der Rohdateien: Nabe −65,8°
gegen −64,9°, Kranz −56,5° gegen −56,7°.

**Praktische Folge: MHN-1680 ist ein Drop-in-Ersatz.** Wer die bestehende Schaufel
schon vernetzt und gerechnet hat, übernimmt Drehsinn, Achsenrichtung und
Sektorlage unverändert. Es gibt keine Konvention, die von außen neu gesetzt
werden müsste — außer der Schaufelzahl, siehe unten.

`MHN1680_kanal.csv` steht in derselben z-Konvention.

## 3. Geometrie und Betriebspunkt

| Größe | Wert |
|---|---|
| Außendurchmesser D_a | 1,680 m |
| Nabendurchmesser | 0,756 m (ν = 0,45) |
| **Schaufelzahl B** | **6** (Sektor 60°) — die alte Schaufel hat eine andere Zahl, Periodizität anpassen |
| Drehzahl n | 200 min⁻¹, ω = 20,944 rad/s |
| Volumenstrom Q | 12,0 m³/s (= Q_max) |
| Fallhöhe H (netto) | 5,2 m |
| hydraulischer Wirkungsgrad η_h (Auslegungsannahme) | 0,92 |
| spezifische Drehzahl n_q | 201,2 |
| Druckzahl ψ / Durchflusszahl φ | 0,3295 / 0,3858 |

z-Lagen in Dateikonvention: Eintrittsrand −2,0002 m, Vorderkante −2,7071 m,
Hinterkante −3,3054 m, Austrittsrand −4,4836 m. Die Ein- und Auslaufstrecke ist
im Kanalfile enthalten (1,5 bzw. 2,5 mittlere Sehnenlängen).

## 4. Randbedingungen

**Eintritt** (Ebene z = −2,0002 m), Freiwirbel mit r·c_θ = 2,2399 m²/s = konstant:

- c_m = 6,788 m/s, gleichverteilt über den Radius
- c_θ = 2,2399 / r → 5,926 m/s an der Nabe, 2,667 m/s am Kranz
- c_r = 0

Der Wert folgt aus ω·r·c̄_θ,ein = η_h·g·H mit η_h = 0,92 (§6).

Profil punktweise in `MHN1680_eintritt.csv`. Ein Leitapparat wird **nicht**
gebraucht: das Drallprofil ist genau das, was er zu liefern hätte, und als
Randbedingung vorzugeben ist für die Laufradvalidierung sauberer, weil es
Leitapparatverluste aus dem Vergleich heraushält.

**Austritt** statischer Druck, radiales Gleichgewicht zugelassen.
**Wände** Nabe und Kranz haftend, Schaufel haftend. **Periodizität** 60°.
**Rotation** ω = 20,944 rad/s, Drehsinn wie bei der bestehenden Schaufel (§2).

Ohne Spaltströmung rechnen — der Entwurf kennt keinen Spalt, und der Vergleich
soll das Verfahren prüfen, nicht die Spaltmodellierung.

## 5. Vorhersagen — woran das Verfahren scheitern kann

| Größe | Vorhersage |
|---|---|
| Drehmoment (Druckintegral) | 26 779 Nm |
| Drehmoment (Drallbilanz) | 26 879 Nm |
| Leistung an der Welle | 562,9 kW |
| max. Druckdifferenz über der Schaufel | 57,8 kPa |
| min. Versperrungsfaktor | 0,783 |
| **Austrittsdrall r·c̄_θ hinter der Hinterkante** | **0 über den ganzen Radius** |

Die Leistung ist ρ·g·Q·H·η_h = 562,9 kW, also bereits die hydraulisch nutzbare
Größe. Wenn die CFD deutlich mehr liefert, ist η_h zu niedrig angesetzt und die
Maschine schluckt bei 5,2 m mehr als 12 m³/s; liefert sie deutlich weniger, ist
η_h zu hoch. Die beiden Drehmomentwerte sind zwei unabhängige Rechenwege im
Verfahren selbst (Druckintegral gegen Drallbilanz); ihre Abweichung von 0,37 %
ist die numerische Genauigkeit, keine Vorhersage.

**Der eigentliche Prüfstein ist die letzte Zeile.** Wirkungsgrad und Fallhöhe
stimmen bei fast jedem halbwegs vernünftigen Laufrad ungefähr; sie können das
Verfahren nicht widerlegen. Die radiale Verteilung des Austrittsdralls dagegen
ist punktweise vorgegeben, und jede Abweichung ist unmittelbar zuzuordnen:

- **gleichmäßiger Restdrall über den ganzen Radius** → die Minderumlenkung ist
  systematisch unterschätzt; der periodische Anteil trägt zu wenig bei. Erster
  Verdächtiger ist dann die offene Faktor-B-Frage (§6).
- **Restdrall konzentriert im Mittelschnitt** → genau dort, wo die bestehende
  Schaufel ihre 7,2° Zugabe trägt. Das wäre der Nachweis, dass die empirische
  Zugabe der alten Maschine an dieser Stelle berechtigt war.
- **Restdrall nur an Nabe oder Kranz** → Endwandeffekt, nicht vom Verfahren
  abgedeckt (Grenzschicht, Sekundärströmung).

Auswertung deshalb bitte als **r·c_θ über r**, umfangsgemittelt, in einer Ebene
dicht hinter der Hinterkante — nicht integral. Sollwerte in
`MHN1680_vorhersage.csv`.

Zweiter Prüfstein: die **Druckdifferenz über der Sehne** an Nabe, Mitte und
Kranz gegen `MHN1680_belastung.csv`. Sie prüft die Belastungsvorgabe direkt.
Erwartet wird an der Hinterkante Δp → 0 (Kutta-Bedingung).

## 6. Offene Punkte, ehrlich benannt

**Hydraulischer Wirkungsgrad: 0,92, eine Annahme.** H = 5,2 m ist als
Nettofallhöhe gelesen, das Laufrad entnimmt daraus η_h·g·H als Euler-Arbeit, also
r·c̄_θ,ein = 2,2399 m²/s. Der Wert 0,92 ist erfahrungsbasiert für n_q ≈ 200 und
**nicht aus diesem Entwurf abgeleitet** — das Verfahren ist reibungsfrei und kann
η_h nicht vorhersagen.

Genau hier hilft die CFD am schnellsten: sie liefert η_h für diese Geometrie.
Weicht der Wert deutlich ab, ist ein zweiter Auslegungslauf mit dem gemessenen
η_h fällig (eine Zeile in `auslegung.py`, `ETA_H`). Das ist kein Mangel des
Verfahrens, sondern die übliche Iteration zwischen reibungsfreiem Entwurf und
Verlustrechnung.

**Faktor B im periodischen Anteil.** Publizierte Gleichungen (Borges 10a/11a,
Leguizamón & Avellan Gl. 11/30) und die eigene Fourier-Herleitung haben keinen
Faktor 1/B, die Referenzimplementierung hat ihn. Gemessener Unterschied auf
diesen Entwurf: **0,96° Effektivwert, maximal 2,1°** im Umschlingungswinkel — an
der Hinterkante 0,35° an der Nabe, 0,05° in der Mitte, 0,55° am Kranz. Damit ist
die Frage für diese Maschine zweitrangig; bei kleinerer Schaufelzahl oder
höherer Belastung wäre sie es nicht. Geliefert wird die publizierte Skalierung
(`reference_normalisation=False`).

**Anströmwinkel an der Vorderkante.** Der Schaufelwinkel liegt dort 3 bis 8° unter
dem Winkel der **mittleren** Strömung (Nabe 8,2° gegen 16,3°, Kranz 62,2° gegen
65,5°). Das ist erwartet und kein Fehler: die Schaufel richtet sich nach der
örtlichen Strömung einschließlich des periodischen Anteils, nicht nach dem
Umfangsmittel — die Differenz ist gerade die vom Verfahren berechnete Wirkung der
endlichen Schaufelzahl. Trotzdem ein Punkt für die Auswertung: die
Vorderkantenumströmung an der Nabe sollte auf Ablösung und Druckminimum geprüft
werden, dort ist die Spanne am größten.

**Minderumlenkung.** Das Verfahren erzwingt schaufelkongruente Strömung und
rechnet die Wirkung der endlichen Schaufelzahl über den periodischen Anteil
explizit aus. Eine empirische Zugabe ist dort weder nötig noch zulässig. Ob das
für eine reale Maschine ausreicht, ist genau die Frage, die diese CFD
beantwortet.
