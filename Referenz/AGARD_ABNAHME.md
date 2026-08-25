# AGARD-Abnahme — Stand und Bauplan

Stand 14.08.2026. Zweck: unabhängige Prüfung des Verfahrens gegen die Gittertheorie, und
**Schiedsspruch in der offenen Faktor-B-Frage** (`ORAKELABGLEICH.md`, Ergebnis 6).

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
