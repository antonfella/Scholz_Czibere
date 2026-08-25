# D2400 — Auslegung und Übergabe

Stand **16.08.2026**. Neuentwurf für einen vom Anwender vorgegebenen Betriebspunkt,
gerechnet mit `app/kern.py` auf feinem Gitter (101 × 33).

---

## 1. Betriebspunkt und Hauptabmessungen

| Größe | Wert | Herkunft |
|---|---|---|
| Außendurchmesser D_a | 2,400 m | Vorgabe |
| **Nabenverhältnis ν** | **0,60** | **Ergebnis dieser Auslegung**, siehe Abschnitt 2 |
| Drehzahl n | 160 min⁻¹ | Vorgabe (Laufraddrehzahl) |
| Fallhöhe H | 14,0 m | Vorgabe — **Oberwasser–Unterwasser, also brutto**, siehe Abschnitt 5 |
| Volumenstrom Q | 17,0 m³/s | Vorgabe |
| Schaufelzahl B | 7 | Vorgabe |
| η_h (**Annahme**) | 0,92 | wie MHN-1680, unbestätigt |
| n_q | 91,1 | abgeleitet |
| Leistung | 2147,1 kW | Ergebnis |
| Drehmoment | 128 147 Nm | Ergebnis |

## 2. Warum ν = 0,60 und nicht 0,45

Der Anwender hatte ν = 0,45 vorgegeben. **Dieser Wert ist mit dem Verfahren nicht
darstellbar**, und zwar aus einem physikalischen Grund, nicht aus einem numerischen:

Bei ν = 0,45 ist der Nabenradius 0,54 m. Der Freiwirbel — zwingende Folge aus konstanter
Arbeit bei drallfreiem Austritt — verlangt dort c_θ = 13,96 m/s bei einer
Umfangsgeschwindigkeit von nur u = 9,05 m/s. Das Verhältnis **c_θ/u = 1,54** bedeutet:
die Absolutströmung eilt der Schaufel voraus, die Relativströmung muss durch die
Achsrichtung hindurch umgelenkt werden (109° Umlenkung), und der dafür nötige
Auftriebsbeiwert beträgt **2,8 bis 3,3** — mit keinem Gitter darstellbar.

Der Entwurfsraum wurde bei festem Betriebspunkt abgetastet. Die Schwelle liegt scharf
bei c_θ/u ≈ 1,0, also ν ≈ 0,53:

| ν | c_θ/u | Ergebnis |
|---|---|---|
| 0,50 | 1,25 | nicht darstellbar |
| 0,55 | 1,03 | darstellbar, Momentabweichung 0,54…0,60 % |
| **0,60** | **0,87** | **gewählt** — beste Abstimmung |
| 0,65 | 0,74 | darstellbar |
| 0,70 | 0,64 | darstellbar, ab B = 7 |

Die vorgegebene Schaufelzahl 7 ist im ganzen Bereich ab ν = 0,55 verwendbar und wurde
nicht angetastet.

**Unabhängige Bestätigung:** Nechlebas Tafel (1957, S. 342) gibt für n_s = 319 ein
Nabenverhältnis von 0,60…0,70 — siehe `Literatur/Kaplan_Auslegung/README.md`. Literatur
und Rechnung kommen auf verschiedenen Wegen zum selben Bereich.

## 3. Belastungsverteilung — begründet, nicht angepasst

| | N_C | N_D | SLOPE |
|---|---|---|---|
| Nabe | 0,10 | 0,45 | 0,10 |
| Mitte | 0,20 | 0,55 | 0,30 |
| Kranz | 0,35 | 0,62 | 0,50 |

Die Nabe ist **vorderlastig** ausgelegt. Grund ist die Anströmung: bei hinterlastiger
Nabe steht die Schaufel an der Vorderkante praktisch meridional, während die Strömung
mit 15,2° ankommt — ein Anstellwinkel von rund 15°, der sicher ablöst. Vorderlastig
ergibt dagegen einen Anstellwinkel von **−1,1°**, also nahezu stoßfreie Anströmung.

Das deckt sich mit dem Befund aus der Rückrechnung der gebauten MHN-Schaufel
(`PROJEKTSTAND.md`, Abschnitt 5): reale Maschinen sind an der Nabe deutlich
vorderlastig, Belastungsmaximum bei m̂ ≈ 0,12.

Der Preis ist ein um 9 % höheres Δp (106,9 gegen 97,9 kPa) und eine um 0,02 niedrigere
Versperrung. Das wurde bewusst in Kauf genommen — Ablösung an der Nabenvorderkante
wiegt schwerer als 9 % Druckdifferenz.

## 4. Ergebnisse

| Größe | Wert | Bewertung |
|---|---|---|
| Leistung | 2147,1 kW | trifft die Vorgabe |
| Moment (Drallbilanz) | 128 147 Nm | |
| Moment (Druckintegral) | 128 133 Nm | |
| **Abweichung beider Wege** | **0,01 %** | MHN-1680 liegt bei 0,37 % |
| Versperrung min | 0,753 | unkritisch |
| max \|Δp\| | 106,9 kPa | |
| Austrittsdrall | 7,1e-15 m²/s | exakt null über den ganzen Radius |
| Konvergenz | 19 Durchläufe, keine Begrenzer | |

Schaufelwinkel gegen Meridian und Umschlingung:

| Station | r [m] | β bei m̂ = 0,05 | β bei m̂ = 0,95 | Umschlingung HK |
|---|---|---|---|---|
| Nabe | 0,720 | 16,3° | 62,5° | −78,7° |
| Mitte | 0,960 | 41,2° | 69,1° | −70,9° |
| Kranz | 1,200 | 60,3° | 72,9° | −64,6° |

## 5. Offene Punkte — vor der Fertigung zu klären

### 5.1 Blockierend: der Vorderkantenwinkel an der Nabe ist nicht gitterkonvergent

| Gitter | Moment | Abw. | Versperrung | **β bei m̂ = 0,05** | Umschlingung HK |
|---|---|---|---|---|---|
| grob | 128 147 | 0,02 % | 0,7531 | **3,3°** | −79,6° |
| mittel | 128 147 | 0,36 % | 0,7555 | **5,3°** | −78,3° |
| fein | 128 147 | 0,01 % | 0,7534 | **16,3°** | −78,7° |

Die integralen Größen und die Umschlingung sind stabil (±0,7°). Der **Winkel an der
Nabenvorderkante streut dagegen um 13°** und ist damit keine belastbare Geometrieangabe.
Zum Vergleich: bei MHN-1680 streut derselbe Wert nur um 2,6° (10,2 / 9,7 / 7,6).

**Damit steht auch die Aussage „stoßfreie Anströmung" aus Abschnitt 3 unter Vorbehalt** —
sie gilt für das feine Gitter; auf grobem Gitter wäre der Anstellwinkel 11,9°.

Ursache vermutlich die Vorderkantenrundung (t ~ m̂^0,43), die auf verschiedenen Gittern
unterschiedlich getroffen wird. **Vor einer Fertigung ist zu klären**, ob der Wert bei
weiterer Verfeinerung konvergiert oder ob die Auswertung dort grundsätzlich unbrauchbar
ist. Die CFD sollte die Nabenvorderkante gezielt auf Ablösung ansehen.

### 5.2 Die Fallhöhe ist brutto

H = 14 m ist die Differenz Oberwasser–Unterwasser. Gerechnet wurde damit wie mit einer
Nettofallhöhe. Bei 2–5 % Rechen- und Einlaufverlust läge die Nettofallhöhe bei
13,3…13,7 m, der Eintrittsdrall entsprechend niedriger (c_θ/u fiele von 0,87 auf 0,83).
**Der Einfluss auf die Auslegung ist gering, die Zahl sollte aber richtig stehen.**

### 5.3 Geerbte Größen

Dickenverteilung und Sehnenlänge stammen weiterhin aus der Vorlageschaufel
`vorlage_MHN1550.rtzt`, geometrisch auf D_a = 2,4 m skaliert. Für eine Maschine mit
n_q = 91 gegen n_q = 201 der Vorlage ist das **nicht begründet**, sondern übernommen.
Beides gehört überprüft — insbesondere, ob die Sehnenlänge zur höheren Umlenkung passt.

### 5.4 η_h = 0,92 ist eine Annahme

Unverändert von MHN-1680 übernommen und dort ebenfalls unbestätigt.

## 6. Dateien

| Datei | Inhalt |
|---|---|
| `D2400.rtzt` | Schaufel, 20 Schnitte × 120 Punkte, Konvention der Vorlagedatei |
| `D2400_kanal.csv` | Naben- und Kranzkontur |
| `D2400_eintritt.csv` | Eintrittsrandbedingung, Freiwirbel r·c_θ = 7,538 m²/s |
| `D2400_vorhersage.csv` | Sollverteilung hinter der Hinterkante — **der eigentliche Prüfstein** |
| `D2400_belastung.csv` | vorgegebener Drall- und Druckverlauf über der Sehne |

Auszuwerten ist **r·c_θ über den Radius, umfangsgemittelt, dicht hinter der Hinterkante**
gegen `D2400_vorhersage.csv` — nicht Wirkungsgrad und Fallhöhe. Die stimmen bei fast
jedem vernünftigen Laufrad ungefähr und können das Verfahren nicht widerlegen.
