# AGARD-Abnahme — Stand und Bauplan

Stand 14.08.2026. Zweck: unabhängige Prüfung des Verfahrens gegen die Gittertheorie, und
**Schiedsspruch in der offenen Faktor-B-Frage** (`ORAKELABGLEICH.md`, Ergebnis 6).

> **Wieder scharfgestellt am 29.08.2026.** Der im Herabstufungsvermerk unten genannte
> Fall („kleinere Schaufelzahl oder deutlich höhere Belastung") ist eingetreten: die
> Vorauslegung H = 15 m / Q = 21 m³/s / n = 180 min⁻¹ (B = 5, dreifache MHN-Belastung)
> zeigt eine **konvergierte** Drehmomentbilanz-Abweichung von 4,0 % mit der
> publizierten Skalierung gegen 1,15 % mit der Referenzskalierung
> (`Referenz/_vorauslegung/BEFUNDE.md`, Befund 4; Flag `referenz_normierung` in
> `app/kern.py::Rechenoptionen`). Das Bilanz-Indiz ist damit stark — aber weiterhin
> nur ein Indiz; das t/l-Verhalten (unten) zeigt in die Gegenrichtung.
>
> **Materialfrage geklärt, 29.08.2026: alles liegt im Haus.** Die unter „Was noch
> fehlt" genannten Stücke sind in den vorhandenen Scans lokalisiert und lesbar:
>
> | Stück | Fundstelle (PDF-Seite = Scan in `ALT/_phase3_agard_scans/`) |
> |---|---|
> | Gl. (4.72)–(4.75) voll | S227 (gedruckt 193) — Gl. (4.75) vollständig |
> | Gl. (4.76) | S228 (Faksimile auch in `_agard/AGARD_S228.png`) |
> | **Tafel 4.6**, A-Spalten | S230 (gedruckt 196), quergesetzt |
> | **Tafel 4.6**, B-Spalten + rechte Seiten | S231 (gedruckt 197), **180° gedreht gesetzt** — vor dem Abtippen drehen (bekannter Satzfehler, wie Tafel I) |
> | Tafel 4.7 + 4.8 (Beispiel-Eingaben, Abwindfunktionen t/l = 0,75, λ = 30°) | S234 (gedruckt 200) |
> | **Tafel 4.9** — Zahlenmatrix des Beispiels **mit Lösungen** | S235 (gedruckt 201) |
> | Sollwerte des Beispiels (c_A-Gerade, α*∞ = 5,4°, c*_A = 0,793, α₀ = −9,3°) | S233 (gedruckt 199) |
>
> Tafel 4.9 verbessert den Prüfplan: die eigene Implementierung lässt sich auf
> **drei Ebenen** verifizieren — (a) Koeffizientenmatrix gegen Tafel 4.9, (b)
> Lösungsvektoren A_n0/B_n0 und A_nα/B_nα gegen Tafel 4.9, (c) Endgrößen gegen
> S. 233. Es ist nichts zu beschaffen; offen ist allein der Arbeitsblock
> (Transkription + Implementierung + Verifikation + Schiedsspruch, Schritte 1–4
> unten).

> **Priorität herabgesetzt, 14.08.2026 — nicht mehr blockierend.**
> Die Faktor-B-Frage ist inzwischen *vermessen* statt entschieden: auf den Entwurf
> MHN-1680 (6 Schaufeln) unterscheiden sich die beiden Skalierungen um **0,96°
> Effektivwert, maximal 2,09°** im Umschlingungswinkel — an der Hinterkante 0,35° an
> der Nabe, 0,05° in der Mitte, 0,55° am Kranz. Das liegt unter der
> Minderumlenkungs-Zugabe einer real gebauten Schaufel und unter dem, was eine CFD
> für diese Maschine auflösen würde.
>
> Die Abnahme bleibt fachlich richtig und wünschenswert, rechtfertigt aber die
> Beschaffung von Tafel 4.6 und Gl. (4.75) derzeit nicht. **Sie wird wieder scharf**,
> sobald mit kleinerer Schaufelzahl oder deutlich höherer Belastung entworfen wird —
> der Unterschied wächst mit dem Gewicht des periodischen Anteils.
>
> Ausgeliefert wird die **publizierte** Skalierung (`reference_normalisation=False`).

Warum das die entscheidende Abnahme ist: der periodische Anteil *ist* die Wirkung der endlichen
Schaufelzahl. Die Schlichting-Methode rechnet dieselbe Wirkung auf völlig anderem Weg — Glauert-
Reihe für die Wirbelbelegung, Kollokation an drei Aufpunkten, tabellierte Abwindfunktionen. Sie
teilt mit unserem Verfahren keine Zwischengröße.

---

## Warum die eigene Vorprüfung die Frage nicht entscheiden konnte

Zwei Anläufe im 2D-Grenzfall, beide dokumentiert in `_agard/`:

**Erster Anlauf (`grenzfall_2d.py`) — untauglich.** Bei symmetrischer Belastung und f = 0 ist die
periodische Tangentialgeschwindigkeit **punktsymmetrisch zur Sehnenmitte** (+2,98·10⁻² an der
Vorderkante, exakt null in der Mitte, −2,98·10⁻² an der Hinterkante; Integral 1,3·10⁻¹³). Da f
durch Integration entlang der Charakteristik entsteht, hebt sich die Wirkung vollständig auf: f an
der Hinterkante ist in allen Skalierungen **identisch auf neun Stellen**.

→ Nebenbefund: das erklärt plausibel, warum der Faktor in der Referenzimplementierung unentdeckt
bleiben konnte. Bei dicht beschaufelten, gutmütig belasteten Francis-Fällen wirkt er kaum.

**Zweiter Anlauf (`wirkung_periodisch.py`) — brauchbar, aber nicht entscheidend.** Mit
asymmetrischer Belastung und voller Iteration:

| t/l | B | Zuwachs mit 1/B | Zuwachs ohne 1/B |
|---|---|---|---|
| 0,50 | 105 | +0,00 % | +0,17 % |
| 0,75 | 70 | +0,01 % | +0,47 % |
| 1,01 | 52 | +0,01 % | +0,91 % |
| 1,50 | 35 | +0,04 % | +1,89 % |
| 2,01 | 26 | +0,09 % | +2,94 % |

Über die Zahl der Harmonischen konvergiert es (bei t/l = 1,5: 1,89 → 2,64 → 2,99 → 3,17 % für
N = 1…4).

**Qualitatives Argument für die veröffentlichte Fassung:** die Abweichung vom Aktuatorkanal wächst
monoton mit der Teilung — je weiter die Schaufeln stehen, desto schlechter führen sie die
Strömung. Bei t/l = 2 stehen sie doppelt so weit auseinander wie ihre Sehne lang ist; eine
Korrektur von 0,09 % ist dort nicht glaubwürdig.

**Gegenargument bleibt:** die Drallbilanz des Drehmoments fällt umgekehrt aus (−0,8 % gegen
−4,8 %). Beide Indizien sind qualitativ, keines schließt das andere aus. Deshalb die Abnahme.

---

## Der Gleichungssatz der Schlichting-Methode — erschlossen

Aus AGARD-AG-220, Abschnitt 4.1.6.1 (S. 225–232). Faksimiles unter `_agard/AGARD_S228.png`,
`AGARD_S229.png`.

**Ansatz.** Wirbelbelegung als Glauert-Reihe, Gl. (4.66):

```
γ / w∞  =  A₀ cot(ϑ/2) + A₁ sin ϑ + A₂ sin 2ϑ
```

Quellbelegung nach Gl. (4.67) mit den Koeffizienten B₀, B₂, B₃ (B₁ tritt nicht auf).

**Bestimmungsgleichungen.** Tangentialbedingung an **drei Aufpunkten** je für Skelettlinie
(Gl. 4.75) und Dickenverteilung (Gl. 4.76) → **zwei 6×6-Systeme** mit den Unbekannten
A₀, A₁, A₂, B₀, B₂, B₃. Die Koeffizientenmatrix steht in **Tafel 4.6**.

Die Anstellwinkelabhängigkeit ist linear abspaltbar, Gl. (4.77):

```
A_n = A_n0 + A_nα · tan α∞          B_n = B_n0 + B_nα · tan α∞
```

System 1 hat die rechten Seiten dy_f/dx und dy_d/dx (α∞ = 0), System 2 die rechten Seiten −1
und 0 (entspricht α∞ = 45°).

**Ausgabegrößen** — verifiziert, siehe unten:

| Gleichung | Ausdruck |
|---|---|
| (4.78) | c_A = 2π[(A₀₀/2 + ½·A₁₀/2)·cos α∞ + (A₀α/2 + ½·A₁α/2)·sin α∞] |
| (4.80) | dc_A/dα∞\|₀ = 2π(A₀α/2 + ½·A₁α/2) = 2π k_α |
| (4.82) | cot β₁, cot β₂ — Ein- und Austrittswinkel |
| (4.83) | tan α*∞ = − A₀₀ / A₀α — stoßfreier Eintritt |
| (4.85) | c*_A = π(A₁₀/2 − (A₀₀/A₀α)·A₁α/2) |
| (4.86) | tan α₀ = − (A₀₀ + A₁₀/2) / (A₀α + A₁α/2) — Nullauftrieb |
| (4.79) | k = c_A / c_A,Einzelprofil — **Gitterfaktor**, direkt die gesuchte Größe |

### Gegenprobe der Ausgabeformeln

Das Rechenbeispiel gibt c_A = 2π(0,0798 cos α∞ + 0,4917 sin α∞), also
A₀₀/2 + ½·A₁₀/2 = 0,0798 und A₀α/2 + ½·A₁α/2 = 0,4917. Damit:

| Größe | aus den Formeln | publiziert |
|---|---|---|
| Nullauftriebsinzidenz α₀, Gl. (4.86) | **−9,22°** | −9,3° |
| c_A bei α* = 5,4°, Gl. (4.78) | **0,790** | 0,793 |
| c_A bei α₀ | 0,0 (exakt) | — |

Die Restabweichung erklärt sich aus der Rundung der publizierten Koeffizienten auf vier Stellen.
**Damit ist die Lesart von Gl. (4.78), (4.83), (4.85) und (4.86) gesichert.**

---

## Was noch fehlt

| Fehlt | Fundstelle | Aufwand |
|---|---|---|
| **Gl. (4.75)** — Tangentialbedingung der Skelettlinie | S. 227/228 oben | eine Faksimileseite lesen |
| **Tafel 4.6** — Koeffizientenmatrix der 6×6-Systeme | S. 228 erwähnt | Tafel lokalisieren und abtippen |
| **Abwindfunktionen** für unseren Fall | Anhang Tafel I, S. 552–560 | für **t/l = 0,75, λ = 30°** bereits ausgewertet in **Tafel 4.8** vorhanden; für andere t/l ist Tafel I zu digitalisieren |
| Implementierung + Verifikation | — | ein Arbeitsblock in der Größe einer Schicht |

**Günstiger Umstand:** die Abwindfunktionen hängen nur von t/l, λ und der Aufpunktlage ab, **nicht
vom Profil**. Tafel 4.8 liefert sie fertig für t/l = 0,75 und λ = 30°. Legt man unsere Schaufel im
2D-Grenzfall mit genau diesen Werten aus, ist die Abnahme ohne Digitalisierung von Tafel I
durchführbar — Tafel I wird erst für die Variation über t/l gebraucht.

## Vorgehen

1. Gl. (4.75) und Tafel 4.6 aus dem Faksimile erschließen.
2. Schlichting-Analyse implementieren (zwei 6×6-Systeme, Gl. 4.78 ff.).
3. **Verifizieren** gegen das Rechenbeispiel: NACA 8410, t/l = 0,75, β_s = 60° → c_A(α∞),
   α* = 5,4°, α₀ = −9,3°, c*_A = 0,793. Eingangsdaten vollständig in Tafel 4.7 und 4.8.
4. Erst dann: unsere Schaufel im 2D-Grenzfall bei t/l = 0,75 und λ = 30° auslegen, mit der
   Schlichting-Methode analysieren und prüfen, welche Skalierung die vorgegebene Umlenkung
   zurückliefert. **Das ist der Schiedsspruch.**

Schritt 3 ist nicht verhandelbar: eine Analysemethode, die ihr eigenes Rechenbeispiel nicht
trifft, kann nichts entscheiden.

---

## Schritte 1–3: ERLEDIGT (29.08.2026)

Implementierung: [`_agard/schlichting.py`](_agard/schlichting.py) — Matrixaufbau direkt aus
Gl. (4.75)/(4.76) mit exakter Trigonometrie, Kennzahlen nach Gl. (4.78)–(4.86).
Dauertests: `tests/test_schlichting.py` (Suite: 157 grün).

**Transkription doppelt erfasst:** zwei unabhängige Zweitlesungen (getrennte Agenten ohne
gemeinsamen Kontext) für die Zahlentafeln 4.7–4.9 und die Formeltafel 4.6 samt
Gl. (4.75)/(4.76); Diff gegen die Erstlesung ohne inhaltliche Abweichung in den Gleichungen.

**Verifikation dreistufig bestanden:**

| Ebene | Ergebnis |
|---|---|
| (a) eigene Matrix gegen Tafel 4.9 | max. Abweichung 8,5·10⁻⁴ (Tafelrundung) |
| (b) Tafel-4.9-Matrix gelöst gegen ihre eigenen Lösungszeilen | 1,3·10⁻⁴ |
| (c) Endgrößen | α*∞ = 5,43° [5,4], c*_A = 0,792 [0,793], α₀ = −9,19° [−9,3], c_A-Koeffizienten 0,0794/0,4905 [0,0798/0,4917] |
| Grenzfall ebene Platte (Einzelprofil) | c_A = 2π·sin α exakt (10⁻¹²) |

**Nebenertrag — Errata der Quelle gefunden** (vollständig dokumentiert im Modulkopf von
`schlichting.py`): ein Zahlendruckfehler in Tafel 4.9 (Eintrag Dicke-2/B₀: −0,1003 statt
−1,1003; belegt dadurch, dass die Tafelmatrix nur mit der Korrektur ihre eigenen Lösungen
reproduziert), ein mutmaßlich verlorenes Minus in Tafel 4.8 (w*_qx3 am Aufpunkt 3), vier
Satzfehler in Tafel 4.6 sowie die bekannte 180°-Drehung der Tafelseite S231.

**Offen ist allein Schritt 4** — der Schiedsspruch: unsere Schaufel im 2D-Grenzfall bei
t/l = 0,75, λ = 30° (asymmetrische Belastung! Der symmetrische Fall hebt die Wirkung auf,
siehe `_agard/grenzfall_2d.py`), je einmal mit publizierter und Referenz-Skalierung
entwerfen, beide mit `schlichting.analysiere` nachrechnen. Dafür wird zusätzlich Gl. (4.82)
(cot β₁/β₂) gebraucht — Fundstelle S229, im Bestand.

---

## Schritt 4: ERLEDIGT — SCHIEDSSPRUCH GEFALLEN (29.08.2026)

**Die publizierte Skalierung ist richtig. Die 1/B-Skalierung der
Referenzimplementierung ist falsch.**

Aufbau: [`_agard/schiedsspruch.py`](_agard/schiedsspruch.py) — ruhendes Quasi-2D-Gitter
(Ring r ≈ 4,9 m, Restspannweite 4 %, Dicke null, B = 60), asymmetrische Belastung
(N_C = 0,18, N_D = 0,62, SLOPE = 0,9), je Variante per Newton-Einstellung exakt auf
β_S = 60,00° und t/l = 0,7500 gebracht (die Konfiguration der Tafel-4.8-Abwindfunktionen,
Gl. 4.81: β_S = 90° − λ). Metrik nach Gl. (4.82): Sollumlenkung Δcot β aus der
Drallvorgabe gegen die Schlichting-Analyse der entstandenen Skelettlinie (dy_f/dx an den
drei Aufpunkten).

| Variante | Residuum der Umlenkung (Analyse − Soll)/Soll |
|---|---|
| **publizierte Skalierung** | **+0,36 %** (161er-Gitter: +0,36 % — gitterkonvergent) |
| **Referenzskalierung 1/B** | **−20,8 %** |

Einordnung: −21 % ist die klassische Minderumlenkung einer Aktuator-Wölbung bei
Solidity 1,33 — die 1/B-Fassung unterdrückt die Finite-Teilungs-Korrektur um den Faktor B
und lässt sie praktisch verschwinden. Unabhängiger Anker aus derselben (verifizierten)
Analyse: der Gitterfaktor der ebenen Platte beträgt hier k_α = 0,535 — ein Gitter dieser
Konfiguration liefert nur gut die Hälfte der Einzelprofilwirkung; eine Schaufel ohne
Finite-Teilungs-Korrektur *muss* in dieser Größenordnung minderumlenken. Der
+0,36-%-Treffer der publizierten Fassung ist zugleich der Beleg, dass Konventionen und
Extraktionskette stimmen (ein Faktor- oder Vorzeichenfehler hätte beide Varianten
verschoben).

**Vorbehalte, ehrlich ausgewiesen:**

1. Mit 2 Harmonischen wandert das publizierte Residuum auf +8,3 %. Die zweite Harmonische
   legt kurzwellige Anteile in die Skelettlinie, die eine 3-Punkt-Kollokation mit drei
   Glauert-Termen nicht bewerten kann — Grenze des Messgeräts, nicht des Urteils: auch
   +8,3 % liegt eine Größenordnung näher am Soll als −21 %.
2. Die ursprünglich angedachte Bias-Kalibrierung über den symmetrischen Fall trägt nicht:
   bei **voller Iteration** unterscheiden sich die Normierungen auch dort (die
   9-Stellen-Identität aus `grenzfall_2d.py` gilt nur für die Einmalauswertung bei f = 0).
   Sie wird nicht gebraucht — das Signal (21 Prozentpunkte) ist ~60-mal größer als die
   Streuung der Kette (±1–3 %).

Dauertest: `tests/test_schlichting.py::test_schiedsspruch_faktor_b_diskriminiert`
(verkleinerter Festpunkt-Fall, diskriminiert +2 % gegen −20 %).

**Konsequenzen:** `reference_normalisation=False` bleibt Auslieferungszustand — jetzt nicht
mehr als Mehrheitsbeschluss der Quellen, sondern **entschieden**. Das
Drehmomentbilanz-Indiz (das die 1/B-Fassung besser aussehen ließ, zuletzt 4,0 % gegen
1,15 % am hochbelasteten Fall) ist damit als **irreführend** erwiesen; warum das
Druckintegral bei starkem periodischem Anteil gegen die Drallbilanz auseinanderläuft, ist
ein eigener offener Punkt (`Referenz/_vorauslegung/BEFUNDE.md`, Befund 4, umgedeutet).
Der CFD-Versuch mit `reference_normalisation=True` (ONBOARDING §9, Punkt 1) ist
gegenstandslos.
