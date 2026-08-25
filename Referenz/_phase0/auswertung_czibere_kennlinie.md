# Czibere 1964, Abschnitt 5 — Kennlinienauswertung und Inzidenzverhalten

**Quelle:** Czibere, T.: *Über die Berechnung der Schaufelprofile und der Strömung um die
Schaufeln von Strömungsmaschinen.* Ingenieur-Archiv **33** (1964) 215–230.
(Eingegangen am 1. August 1963. Anschrift: Dr. techn. Tibor Czibere, Budapest.)
Datei: `Literatur/00_Czibere_1964_Berechnung-der-Schaufelprofile-und-Stroemung_Ing-Arch-33_215-230.pdf`

Abschnitt 5 („Die Lösung der zweiten Hauptaufgabe") beginnt auf **S. 226** (PDF-Seite 12) und
endet auf **S. 230** (PDF-Seite 16). Gleichungen 5.19–5.23 stehen sämtlich auf **S. 230**.

---

## 0. Wie dieser Auszug entstanden ist — und wie belastbar er ist

**Das PDF hat eine Textebene, aber sie ist OCR aus einem Scan von 1964.** Jede der 16 Seiten
besteht aus genau einem eingebetteten Bild; der Text ist nachträglich erkannt. Für Fließtext ist
er brauchbar (Umlaute und ß teilweise zerstört: „LSsung", „stogfrei", „Ann/iherung"), **für
Formeln ist er unbrauchbar** — Zeilenreihenfolge zerrissen, Indizes verloren, griechische
Buchstaben falsch. Beispiel Gl. (5.19) im OCR:

```
A
1
0,
(5.19)
Ao= Aoo 4- Ao~* 4-
o~(v,=
```

**Konsequenz und gewähltes Vorgehen:** Die Seiten wurden mit PyMuPDF bei 300 dpi rasterisiert
(halbseitig, mit Überlappung) und **visuell aus dem Faksimile abgelesen**. Alle unten
wiedergegebenen Gleichungen stammen aus dem gerenderten Originalsatz, **nicht** aus dem
OCR-Text. Der Satz ist scharf und ohne Zweifelsfälle lesbar.

Der OCR-Rohtext liegt unter `Referenz/_phase0/_czibere1964_text.txt` — **nur als Suchindex
verwenden, niemals als Formelquelle.**

**Zusätzliche Absicherung — algebraische Selbstprüfung.** Die Gleichungen (5.20), (5.21) und
(5.23) sind keine unabhängigen Aussagen, sondern folgen aus (5.15)–(5.19). Ich habe sie
nachgerechnet; alle drei kommen **zeichen- und termgenau** so heraus, wie sie im Aufsatz
gedruckt sind (Herleitung in Abschnitt 6 dieses Dokuments). Damit ist die Ablesung nicht nur
optisch, sondern rechnerisch bestätigt. **Verbleibende Unsicherheit für 5.17–5.23: praktisch
null.**

Als **unsicher markiert** ist im Folgenden nur, was der Aufsatz *nicht* sagt — insbesondere die
Ausführung des „Parallelschaltens" (Abschnitt 3.4) und die Bedeutung von `R` bei mehreren
Teilkanälen (Abschnitt 2, Fußnote zu `R`).

---

## 1. Die Gleichungen 5.17 bis 5.23 im Wortlaut

Vorangestellt (5.17)/(5.18), weil (5.22)/(5.23) ohne sie nicht lesbar sind.

### (5.17) — dimensionslose Meridiangeschwindigkeiten vor/hinter dem Gitter, S. 230

```
c_1ξ / c_m = b_R / b_1 ,        c_2ξ / c_m = b_R / b_2
```

Aus der Kontinuität im Teilkanal: die Meridiankomponente ändert sich über das Gitter allein
durch die veränderliche Teilkanalbreite.

### (5.18) — Umfangskomponenten vor/hinter dem Gitter, S. 230

```
c_1η / c_m = (b_R/b_1) · ctg α₁

c_2η / c_m = (1 − G_ϰ)/(1 + G_ϰ) · (b_R/b_1) · ctg α₁ − 2/(1 + G_ϰ) · ( G_0 + G_φ/φ̄ )
```

Aus dem Geschwindigkeitsdreieck (Abb. 2, S. 217) unter Verwendung der Ablenkung nach (5.15).

### (5.19) — Bedingung der stoßfreien Zuströmung, S. 230

```
A_0  =  A_00  +  A_0ϰ · ϰ*  +  A_0φ · (1/φ̄*)  =  0
```

> „Im Falle stoßfreier Zuströmung verschwindet der Koeffizient A₀ des ersten Gliedes der
> trigonometrischen Reihe von γ*, da in diesem Falle keine Saugspitze im Nasenpunkt des Profils
> auftritt, die sonst beim Stoß immer hervorspringt." (S. 230)

Größen mit Stern gehören zum stoßfreien Zustand. Die Gleichung ist die Spezialisierung von
(5.11a) für μ = 0.

**Physikalische Lesart (aus 4.6/5.1 erschlossen, im Text nicht so ausgeschrieben):** Nach (4.6)
ist `2ξ/(l cos λ) = −cos Θ`, also Θ = 0 an der **Vorderkante** und Θ = π an der **Hinterkante**.
In der Reihe (5.1) ist `A₀ ctg(Θ/2)` damit genau der an der Vorderkante singuläre Term
(ctg(Θ/2) → ∞ für Θ → 0). `A₀ = 0` heißt: keine Vorderkantensingularität, keine Saugspitze.
An der Hinterkante verschwinden ctg(Θ/2) und alle sin μΘ ohnehin — die **Kutta-Bedingung ist
im Ansatz (5.1) bereits eingebaut** und keine Zusatzgleichung.

### (5.20) — stoßfreie Lieferzahl als Funktion der Zuströmrichtung, S. 230

```
                A_0φ (G_ϰ + 1)  −  A_0ϰ G_φ
  φ̄*  =  ────────────────────────────────────────────────
          A_0ϰ ( G_0 − (b_R/b_1) ctg α₁ )  −  A_00 (G_ϰ + 1)
```

Entsteht durch Einsetzen von (5.16) in (5.19).

### (5.21) — Lieferzahl bei drallfreier Abströmung, S. 230

```
                        2 G_φ
  φ̄_d  =  ──────────────────────────────────
           (1 − G_ϰ) (b_R/b_1) ctg α₁  −  2 G_0
```

> „Bei Turbinen ist der Fall der drallfreien Abströmung ein ausgezeichneter Strömungszustand,
> bei dem der absolute Austrittswinkel α₂ eben 90°, bzw. ctg α₂ Null beträgt." (S. 230)

Entsteht durch Nullsetzen von `c_2η` in (5.18).

### (5.22) — theoretische Druckzahl aus der Eulerschen Turbinengleichung, S. 230

```
              2 g H_th          ⎛ c_1η     c_2η ⎞
  ψ̄_th  =  ───────────  =  2 sign ω ⎜ ──── − ──── ⎟ φ̄
              R² ω²             ⎝ c_m      c_m  ⎠
```

### (5.23) — theoretische Kennlinie des Teilkanals, S. 230

```
              4 sign ω  ⎡          ⎛              b_R          ⎞    ⎤
  ψ̄_th  =  ──────────  ⎢ G_φ  +  ⎜ G_0  +  G_ϰ ─── ctg α₁ ⎟ φ̄ ⎥
              1 + G_ϰ   ⎣          ⎝              b_1          ⎠    ⎦
```

> „wobei der absolute Zuströmwinkel α₁ als Parameter auftritt." (S. 230)

Das ist **eine Gerade in φ̄** mit

- Achsenabschnitt `4 sign ω · G_φ / (1 + G_ϰ)`
- Steigung `4 sign ω · ( G_0 + G_ϰ (b_R/b_1) ctg α₁ ) / (1 + G_ϰ)`

---

## 2. Symbolverzeichnis — vollständig, mit Fundstelle

Czibere gibt in Abschnitt 2 („Bezeichnungen", **S. 215–216**) ein eigenes Verzeichnis; die
folgende Tabelle führt es mit den Definitionen aus Abschnitt 3 und 4 zusammen.

### 2.1 Koordinaten und Geometrie

| Symbol | Bedeutung | Definition / Fundstelle | Dimension |
|---|---|---|---|
| `r, φ, z` | Zylinderkoordinaten | S. 215 | m, rad, m |
| `σ, φ` | krummlinige orthogonale Koordinaten **auf der Stromfläche**; σ ist die Meridianbogenlänge | S. 215, Abb. 1 S. 217 | m, rad |
| `ξ, η` | rechtwinklige Koordinaten **in der Bildebene** (ξ ≈ Meridian-, η ≈ Umfangsrichtung) | S. 215; Abbildung (3.3) S. 217 | m |
| `ζ = ξ + iη` | komplexe Koordinate der Bildebene | S. 216 | m |
| `(F)` | mittlere Stromfläche des Teilkanals (Rotationsfläche) | S. 216 | — |
| `b` | **veränderliche Breite des Teilkanals** (Abstand benachbarter Rotations-Stromflächen, normal zur Stromfläche) | S. 215, Abb. 1 S. 217 | m |
| `b_R` | Teilkanalbreite beim nominellen Halbmesser `R` | S. 221 | m |
| `b_1, b_2` | Teilkanalbreite an Ein- bzw. Austritt (Index 1/2 = Ein-/Austritt, S. 216) | (5.17) S. 230 | m |
| `b_ν` | Teilkanalbreite am ν-ten Aufpunkt | (5.10)/(5.12) S. 228/229 | m |
| `R` | **nomineller Halbmesser des Schaufelrades** | S. 221 | m |
| `r_ν` | Radius am ν-ten Aufpunkt | (5.14) S. 229 | m |
| `N` | Schaufelzahl des Schaufelrades | S. 216 | — |
| `l` | Sehnenlänge des Profils in der Bildebene | S. 216, Abb. 2 S. 217 | m |
| `λ` | **Staffelungswinkel** des geraden Schaufelgitters in der Bildebene | S. 216; `cos λ = a/√(a²+φ_L²)`, S. 217 | rad |
| `t` | Schaufelteilung in der Bildebene: `t = (2π/N)·(l cos λ)/a` | (3.4) S. 217 | m |
| `a` | `a = ∫_{σ=0}^{σ_L} dσ/r` — Abbildungskonstante des Teilkanals | S. 217 | — (dimensionslos) |
| `φ_L` | Zentriwinkel des Schaufelschnittes in der Stromfläche (Umschlingungswinkel) | S. 217 | rad |
| `η_S(ξ)` | Funktion der **Skelettlinie** in der Bildebene | S. 216 | m |
| `f(ξ)` | Funktion der **singularitätentragenden Kurve** (Trägerkurve) | S. 216 | m |
| `δ_K` | Profilkoordinate in der Bildebene: Abstand der Kontur **senkrecht zur Skelettlinie** | S. 216; Bestimmungsgl. (4.33)/(4.34a) S. 225 | m |
| `d_RP` | Dicke des Schaufelprofils in der Stromfläche | S. 216 | m |
| `Θ` | Winkelkoordinate längs der Sehne: `2ξ/(l cos λ) = −cos Θ`; Θ=0 Vorderkante, Θ=π Hinterkante | (4.6) S. 222 | rad |
| `ξ^(ν)` | Abszisse des ν-ten Aufpunktes: `ξ^(ν) = ((4ν−1)/(4n))·l cos λ`, ν = 1…n | S. 228 | m |
| `χ_S` | Neigungswinkel der Tangente der Skelettlinie (S) | S. 224 | rad |

### 2.2 Strömungsgrößen

| Symbol | Bedeutung | Definition / Fundstelle | Dimension |
|---|---|---|---|
| `c` | absolute Geschwindigkeit | S. 215 | m/s |
| `w` | relative Geschwindigkeit | S. 216 | m/s |
| `U` | Umlaufgeschwindigkeit; **nominell in der Bildebene:** `U = a/(l cos λ) · R²·|ω|` | S. 216; (4.1) S. 221 | m/s |
| `ω` | Winkelgeschwindigkeit; `sign ω`: Turbine ω>0, Pumpe ω<0 | S. 216; Vorzeichentafel S. 217 | 1/s |
| `c_Rm` | Meridiangeschwindigkeit beim nominellen Halbmesser R | S. 221 | m/s |
| `c_m` | **nominelle Meridiangeschwindigkeit in der Bildebene:** `c_m = a/(l cos λ) · R · c_Rm` — die durchgehende Bezugsgeschwindigkeit für alle dimensionslosen Geschwindigkeiten | (4.1) S. 221 | m/s |
| `c̄_∞` | konjugiert komplexe Geschwindigkeit; **arithmetischer Mittelwert von c̄₁ und c̄₂** weit vor und weit hinter dem Gitter (klassische Vektormittelgeschwindigkeit des ebenen Gitters) | S. 218 zu (3.10) | m/s |
| `c_∞ξ, c_∞η` | deren Komponenten in der Bildebene | S. 218 | m/s |
| `c_E` | durch die Singularitäten der **Einzelschaufel** induzierte Geschwindigkeit (Indizes Eq, Eγ) | (4.7)/(4.8) S. 222 | m/s |
| `c_G` | „**Gitterwirkung**" — durch das Restgitter induzierte Geschwindigkeit | (4.10)/(4.11) S. 222 | m/s |
| `c_B` | durch die **Breitenveränderung** des Teilkanals induzierte Geschwindigkeit | (3.12) S. 219; 1. Näherung (4.14) S. 223 / (5.7) S. 227 | m/s |
| `c_D` | Durchschnittsgeschwindigkeit (Integralmittel zwischen zwei Schaufeln) | (4.2)/(4.3) S. 221 | m/s |
| `w_St` | zur Skelettlinie tangentiale Relativgeschwindigkeit | (4.30) S. 224 | m/s |
| `α` | Winkel des **absoluten** Geschwindigkeitsvektors **gegen die Gitterrichtung** (η-Achse); daher `ctg α₁ = c_1η/c_1ξ` | S. 216, Abb. 2 S. 217 | rad |
| `β` | Winkel des **relativen** Geschwindigkeitsvektors gegen die Gitterrichtung | S. 216 | rad |
| `H_th` | theoretische Förder-/Fallhöhe (Euler) | (5.22) S. 230 | m |
| `g` | Erdbeschleunigung | (5.22) S. 230 | m/s² |

### 2.3 Singularitäten und Reihenkoeffizienten

| Symbol | Bedeutung | Definition / Fundstelle | Dimension |
|---|---|---|---|
| `q` | Quell-Senkenverteilung (erzeugt die **Dicke**) | S. 216 | m/s |
| `γ` | Wirbelverteilung (erzeugt die **Belastung**), positiv im Uhrzeigersinn | S. 216 | m/s |
| `q*, γ*` | auf die Trägerkurve umgerechnete Verteilungen, `q* = q(s)·√(1+(df/dξ)²)` usw. | (4.27)/(4.28) S. 224 | m/s |
| `Γ` | Schaufelzirkulation, `c_2η − c_1η = −Γ/t` | S. 216; (3.11b) S. 219 | m²/s |
| `A_μ` | Koeffizienten der **Wirbelreihe** (5.1): `γ* = 2c_m ( A₀ ctg(Θ/2) + Σ_{μ=1}^{n−1} A_μ sin μΘ )` | (5.1) S. 226 | — |
| `B_μ` | Koeffizienten der **Quellreihe** (5.2): `q* = 2c_m Σ_{μ=1}^{n} B_μ ( k_μ ctg(Θ/2) − sin μΘ )` | (5.2) S. 226 | — |
| `k_μ` | `k_μ = ∫₀^π (b/b_R) sin μΘ sin Θ dΘ  /  ∫₀^π (b/b_R)(1 + cos Θ) dΘ` — erzwingt geschlossene Profilkontur und Kontinuität | S. 226 | — |
| `n` | Zahl der Aufpunkte / Reihenglieder | S. 228 | — |
| `α_μν, β_μν, ᾱ_μν, β̄_μν` | „durch die gegebene Gittergeometrie bestimmte Koeffizienten des Gleichungssystems" (5.10) | S. 228 | — |
| `m_0, m̄_0, m_μ, m̄_μ` | Abkürzungen aus den Einflussfunktionen `R(F)`, `I(F)`: z. B. `m_μ = (1/t)∫_{ξ₁}^{ξ₂} R(F) sin μΘ' dξ'` | S. 227 | — |
| `m*_μ` | Abkürzung für den Breitenänderungs-Einfluss, enthält `l cos λ/t` und `b/b_R` | S. 227 | — |
| `R(F), I(F)` | komplexe Einflussfunktionen des Gitters (cth-Kern) | (4.12)/(4.13) S. 222 | — |

### 2.4 Die vier Kernkonstanten der Kennlinienauswertung

| Symbol | Bedeutung | Fundstelle | Dimension |
|---|---|---|---|
| `A_00, A_0ϰ, A_0φ` | Zerlegung des Vorderkanten-Koeffizienten `A₀` nach dem Betriebszustand: `A_μ = A_μ0 + A_μϰ·ϰ + A_μφ·(1/φ̄)` | **(5.11a) S. 228** | — |
| `B_μ0, B_μϰ, B_μφ` | dieselbe Zerlegung für die Quellkoeffizienten | **(5.11b) S. 228** | — |
| `G_0, G_ϰ, G_φ` | Ablenkungskonstanten des Gitters, aus den μ=0- und μ=1-Anteilen: siehe unten | **S. 229** | — |

**Definition von G₀, G_ϰ, G_φ (S. 229, unnummeriert, unmittelbar vor (5.15)):**

```
  2 G_0  =  π (l/t) cos λ · ( A_00 + A_10/2 )
  2 G_ϰ  =  π (l/t) cos λ · ( A_0ϰ + A_1ϰ/2 )
  2 G_φ  =  π (l/t) cos λ · ( A_0φ + A_1φ/2 )
```

Damit lautet die **Ablenkung** (5.15), S. 229:

```
  Δc_η/c_m  =  (1/t) ∫_{ξ₁}^{ξ₂} (γ*/c_m) dξ  =  2 ( G_0 + G_ϰ·ϰ + G_φ·(1/φ̄) )
```

### 2.5 Die drei Betriebsparameter

| Symbol | Definition | Fundstelle | Dimension |
|---|---|---|---|
| `ϰ` (kappa) | `ϰ = c_∞η / c_m` — dimensionslose Umfangskomponente der **Vektormittelgeschwindigkeit** | ausdrücklich auf **S. 228** unter (5.10) | — |
| `φ̄` | **Lieferzahl** `φ̄ = c_m/U`. Mit (4.1) folgt `φ̄ = c_Rm/(R·\|ω\|)` — die klassische Maschinen-Lieferzahl, unabhängig von der Abbildung | **S. 227** (unter (5.7)); S. 216 | — |
| `ψ̄_th` | **theoretische Druckzahl** `ψ̄_th = 2 g H_th /(R² ω²)` | **(5.22) S. 230** | — |
| `ctg α₁` | Zuströmrichtung, ersetzt ϰ als Parameter | S. 229 | — |

**Umrechnung (5.16), S. 229:**

```
  ϰ  =  1/(G_ϰ + 1) · ( (b_R/b_1) ctg α₁  −  G_0  −  G_φ·(1/φ̄) )
```

Das ist nichts anderes als `c_∞η = c_1η − ½·Δc_η` — der Vektormittelwert des ebenen Gitters,
in die Konstanten G eingesetzt. (Nachgerechnet, stimmt exakt.)

---

## 3. Voraussetzungen und Gültigkeitsgrenzen

### 3.1 Modellannahmen des ganzen Verfahrens

| Annahme | Fundstelle |
|---|---|
| **Reibungsfreie, inkompressible Flüssigkeit** | S. 215 (Einleitung), S. 230 (Zusammenfassung) |
| **Die Stromflächen im Schaufelraum sind koaxiale Rotationsflächen**; der Schaufelraum lässt sich mit ihnen in „Teilkanäle" zerlegen | S. 215 |
| Das 3D-Problem wird auf ein **ebenes Problem** zurückgeführt: Geschwindigkeitsfeld auf der mittleren Stromfläche jedes Teilkanals wird konform auf eine ebene Gitterströmung transformiert | S. 215 |
| Absolutströmung **wirbelfrei** (Potentialströmung), relative Strömung wirbelbehaftet | S. 216 zu (3.1)/(3.2) |
| Die auf der Stromfläche auftretenden `c_σ`, `c_φ` sind **Mittelwerte über die Kanalbreite** (senkrecht zur Fläche) | S. 216 |
| Gilt **auch für stark gewölbte Profile** — weil die Singularitäten auf der iterativ bestimmten Skelettlinie liegen, nicht auf der Sehne. Ausdrückliche Abgrenzung gegen die linearen Verfahren, die „nur auf schwach gewölbte Profile angewandt werden können" | **S. 221** |
| Enthält **axiale und radiale Beschaufelung als Spezialfall**; Zielklasse sind halbaxial (diagonal) durchströmte Maschinen mit veränderlicher Breite | S. 230 |

### 3.2 Zusätzliche Einschränkungen speziell der 2. Hauptaufgabe (Abschnitt 5)

1. **Kollokation statt exakter Lösung.** Die exakte Lösung führt auf ein Integralgleichungs­system,
   dessen „Lösung hinsichtlich der praktischen … Durchführung derzeit noch auf Schwierigkeiten
   stößt" (S. 226). Czibere erfüllt die kinematischen Bedingungen (5.8) und (5.9) stattdessen nur
   in **n diskreten Aufpunkten** der Symmetrielinie. → 2n Gleichungen, 2n Unbekannte.
2. **Skelettlinie durch Symmetrielinie ersetzt.** Bei vorgegebenem Rad ist die Skelettlinie
   unbekannt; man rechnet `dη_S/dξ` „aus der Symmetrielinie des Profils …, welche die Skelettlinie
   gut annähert" (S. 228). Czibere weist auf S. 225 selbst darauf hin, dass Skelett- und
   Symmetrielinie **nicht** zusammenfallen (die Saugseitenkontur liegt der Skelettlinie näher).
   Das ist die größte systematische Näherung von Abschnitt 5.
3. **Breitenänderung nur in erster Näherung.** Für `c_B` wird nur die 1. Näherung (5.7) verwendet;
   `c_Bη ≡ 0`. Begründung (S. 227): weitere Näherungen verändern die Profilgestalt „nur kaum" und
   „diese Veränderung [ist] kleiner als die Abweichung der Skelettlinie von der Symmetrielinie".
   → **Eine quantitative Grenze für db/dσ nennt der Aufsatz nicht.** Für stark divergierende oder
   konvergierende Teilkanäle ist das eine unbelegte Extrapolation. *(als Unsicherheit markiert)*
4. **Keine Verluste, keine Ablösung.** ψ̄_th ist die Euler-Druckzahl. Das Verfahren kennt weder
   Reibung noch Ablösung; die Geradengleichung (5.23) gilt daher **nur im Bereich anliegender
   Strömung**, also in einem Inzidenzband um φ̄* herum. Der Aufsatz nennt dieses Band **nicht**.
5. Für ein **stehendes Leitrad** entfällt das dritte Gleichungssystem (ω = 0); bei **„unendlich
   dünnen"**, nicht profilierten Schaufeln verschwinden alle `B_μ`, die Systeme schrumpfen auf je
   n Unbekannte (S. 229).

### 3.3 Was „die Teilkanal-Kennlinien sind Geraden" genau heißt

Wörtlich, S. 230:

> „Die theoretischen Kennlinien bezüglich eines Teilkanals sind also Geraden, deren Neigung von
> der Zuströmrichtung abhängt. Dies bedeutet, daß je eine Kennlinie zu jeder Stellung der
> Leitvorrichtung vor dem Gitter gehört."

Der Mechanismus dahinter, Schritt für Schritt:

- Auf den rechten Seiten des Gleichungssystems (5.10) stehen **nur zwei freie Parameter**: `ϰ`
  und `1/φ̄`, und beide **linear** (S. 228).
- Weil die Systemmatrix rein geometrisch ist, sind die Unbekannten `A_μ`, `B_μ` **affine
  Funktionen** von `ϰ` und `1/φ̄` — genau das ist der Ansatz (5.11a/b).
- Die Ablenkung (5.15) erbt diese Linearität: `Δc_η/c_m = 2(G₀ + G_ϰϰ + G_φ/φ̄)`.
- Eliminiert man `ϰ` über (5.16) zugunsten von `ctg α₁`, bleibt in (5.23) ein Ausdruck, der in
  `φ̄` **exakt linear** ist. Bei **festem ctg α₁** ist ψ̄_th(φ̄) also eine Gerade.

Das ist die klassische Euler-Gerade, aber mit *berechneten* statt geschätzten Konstanten: in
`G₀, G_ϰ, G_φ` steckt die volle Gitterwirkung inklusive endlicher Schaufelzahl, Staffelung,
Teilungsverhältnis und Breitenänderung. **`G₀, G_ϰ, G_φ` ersetzen einen empirischen
Minderleistungs-/Abwindfaktor.** Das ist der eigentliche Gewinn gegenüber der reinen
Euler-Rechnung.

Wichtige Einschränkung: Die Linearität ist eine Folge der Potentialtheorie bei **fester
Geometrie** — sie enthält keinerlei Information über Ablösung. Eine reale Kennlinie krümmt sich
weg, sobald die Vorderkantensaugspitze zur Ablösung führt. Der stoßfreie Punkt φ̄* aus (5.20)
markiert die Mitte des Gültigkeitsbands.

### 3.4 „Parallelschaltung" der Teilkanäle zur Maschinenkennlinie

Wörtlich, S. 230 — und das ist **der gesamte Text zu diesem Punkt**:

> „Die Kennlinien des ganzen Laufrades können mit Hilfe der Kennlinien der Teilkanäle bestimmt
> werden, indem die Teilkanäle als zueinander parallel geschaltete Maschinen betrachtet werden."

**Mehr sagt der Aufsatz nicht. Es gibt keine Summationsformel, kein Zahlenbeispiel, keine
gezeichnete Kennlinie** — der Aufsatz enthält insgesamt nur 5 Abbildungen (Abb. 1–5, alle
geometrisch/Einflussfunktionen), keinen Rechenfall. **Das ist eine echte Lücke.**

Die naheliegende und in der Turbomaschinerie übliche Ausführung — **ausdrücklich meine
Interpretation, nicht Cziberes Text**:

- `ψ̄_th = 2gH_th/(R²ω²)` und `φ̄ = c_Rm/(R|ω|)` beziehen sich auf **einen gemeinsamen
  Bezugsradius R und eine gemeinsame Drehzahl ω** für alle Teilkanäle.
- Parallel geschaltete Maschinen ⇒ **gleiche Druckzahl**, **addierte Durchflüsse**.
- Also: ψ̄_th vorgeben → für jeden Teilkanal i aus dessen Geraden (5.23) das zugehörige φ̄_i
  ablesen → Teildurchfluss `Q_i = c_Rm,i · A_i` bilden → `Q = Σ Q_i` → Punkt der
  Maschinenkennlinie ψ̄_th(φ̄_gesamt).

**Die physikalische Aussage dieser Konstruktion ist stark und muss benannt werden:** sie ersetzt
das radiale Gleichgewicht. Zwischen den Teilkanälen gibt es im Modell **keine Kopplung** — kein
radialer Impulsaustausch, keine Verschiebung der Stromflächen bei Teillast. Die
Teilkanalgeometrie `b(σ)`, `r(σ)` ist die des Auslegungspunkts und bleibt über die ganze
Kennlinie eingefroren. Für ein axiales Laufrad mit starker spannweitiger Belastungsänderung ist
das im Teillastbereich eine spürbare Idealisierung.

---

## 4. Rechenweg: was muss bekannt sein, um A₀₀, A₀ϰ, A₀φ zu bilden?

### 4.1 Die Kette

**Schritt 1 — Teilkanalgeometrie (aus der Meridianströmung).**
Für jeden Teilkanal: die mittlere Stromfläche als `r(σ)` und die Breite `b(σ)`.
Daraus: `a = ∫₀^{σ_L} dσ/r`.

**Schritt 2 — Abbildung in die Bildebene**, (3.3)/(3.4), S. 217:

```
  ξ = l cos λ ( −1/2 + (1/a)∫₀^σ dσ/r ) ,      η = l cos λ · φ/a
  cos λ = a / √(a² + φ_L²)                     t = (2π/N)·(l cos λ)/a
```

Braucht: `φ_L` (Zentriwinkel/Umschlingungswinkel des Schaufelschnitts) und `N`.

**Schritt 3 — Profilgeometrie in der Bildebene.**
`η_S(ξ)` (Skelettlinie, in der 2. Hauptaufgabe durch die Symmetrielinie ersetzt) und `δ_K(ξ)`
(Dickenkoordinate senkrecht zur Skelettlinie). Aufpunkte `ξ^(ν) = ((4ν−1)/4n)·l cos λ`.

**Schritt 4 — geometrische Koeffizienten.**
`k_μ` aus `b/b_R` (S. 226); `m_0, m̄_0, m_μ, m̄_μ` aus den Einflussfunktionen `R(F)`, `I(F)`
(4.12/4.13) über die Trägerkurve `f(ξ)` und `t`; `m*_μ` aus `b/b_R`, `k_μ`, `l cos λ/t` (S. 227).
Daraus die Systemkoeffizienten (S. 228):

```
  α_0ν = m_0ν − m̄_0ν (dη_S/dξ)_ν + 1
  α_μν = m_μν − m̄_μν (dη_S/dξ)_ν − cos μΘ_ν
  ᾱ_μν = − m̄_μν − m_μν (dη_S/dξ)_ν
  β_μν = − k_μ ᾱ_0ν + ᾱ_μν + m*_μν (dη_S/dξ)_ν
  β̄_μν = k_μ α_0ν − α_μν + m*_μν
          − √(1+(dη_S/dξ)²_ν) · (l cos λ)/(2 δ_Kν) · (b_R/b_ν) · ∫₀^{Θν}(b/b_R)(k_μ ctg(Θ'/2) − sin μΘ') sin Θ' dΘ'
```

→ **Beachte: `δ_Kν` steht in `β̄_μν` im Nenner. Die Dickenverteilung geht direkt in die
Systemmatrix ein.**

**Schritt 5 — drei lineare Gleichungssysteme (5.12), (5.13), (5.14), S. 229**, je 2n Unbekannte,
**mit identischer Systemmatrix** und drei verschiedenen rechten Seiten:

| System | rechte Seiten | liefert |
|---|---|---|
| (5.12) | `−(b_R/b_ν)(dη_S/dξ)_ν` und `−(b_R/b_ν)` | `A_μ0, B_μ0` |
| (5.13) | `1` und `−(dη_S/dξ)_ν` | `A_μϰ, B_μϰ` |
| (5.14) | `−(r_ν/R)² sign ω` und `+(r_ν/R)²(dη_S/dξ)_ν sign ω` | `A_μφ, B_μφ` |

→ eine LU-Zerlegung, drei Rücksubstitutionen. Rechnerisch billig.

**Schritt 6 — Extraktion.** `A₀₀, A₀ϰ, A₀φ` sind schlicht die μ = 0-Komponenten dieser drei
Lösungsvektoren. Für `G₀, G_ϰ, G_φ` braucht man zusätzlich `A₁₀, A₁ϰ, A₁φ` (μ = 1) und
`π(l/t)cos λ`.

**Schritt 7 — Auswertung.** Betriebspunkt über `ctg α₁` und `φ̄`:
(5.16) → ϰ; (5.23) → ψ̄_th(φ̄); (5.20) → φ̄*; (5.21) → φ̄_d.

### 4.2 Die Eingangsliste — verdichtet

Um `A₀₀, A₀ϰ, A₀φ` zu bilden, wird gebraucht:

| Nr. | Größe | Herkunft |
|---|---|---|
| 1 | `r(σ)` der mittleren Stromfläche je Teilkanal | Meridianströmung / Durchflussrechnung |
| 2 | `b(σ)` — Teilkanalbreite | Abstand benachbarter Stromflächen |
| 3 | Bezugsgrößen `R`, `b_R`; `b_1`, `b_2`, `b_ν` | daraus |
| 4 | Schaufelzahl `N` | Vorgabe |
| 5 | Zentriwinkel `φ_L` des Schaufelschnitts | Schaufelgeometrie |
| 6 | **Skelettlinie `η_S(ξ)`** (bzw. deren Ableitung) | Schaufelmittelfläche, abgebildet |
| 7 | **Dickenverteilung `δ_K(ξ)`** normal zur Skelettlinie | Dickenverteilung, abgebildet |
| 8 | Trägerkurve `f(ξ)`, Sehne `l`, Staffelung `λ` | aus 6 |
| 9 | `sign ω` | Betriebsart |

**Von der Auslegungsströmung selbst wird nichts gebraucht.** Das ist der entscheidende Befund:
die drei Gleichungssysteme (5.12)–(5.14) sind **rein geometrisch**. Betriebspunkt und
Zuströmwinkel kommen erst nachgelagert über ϰ und φ̄ hinein. Genau deshalb ist die
Kennlinienauswertung eine reine Nachbereitung.

### 4.3 Ankopplung an ein 3D-Inversverfahren — ausdrückliche Beurteilung

**Befund: Ja, ankoppelbar. Die Ausgabe eines Zangeneh-artigen Inversverfahrens — Mittelfläche
plus Dickenverteilung — ist genau und vollständig das, was Czibere Abschnitt 5 als Eingang
braucht.** Punkt-für-Punkt:

| Czibere braucht | Liefert das Inversverfahren? |
|---|---|
| Skelettlinie η_S | **Ja, direkt.** Die Mittelfläche ist die Skelettfläche. Sogar *besser* als bei Czibere: er muss in der 2. Hauptaufgabe auf die Symmetrielinie ausweichen (S. 228), weil ihm bei einem vorgegebenen Rad die Skelettlinie fehlt. Beim Inversverfahren ist sie exakt bekannt — **die größte Näherung von Abschnitt 5 entfällt.** |
| Dickenverteilung δ_K normal zur Skelettlinie | **Ja, direkt.** Zangeneh/Borges gibt `t_n` normal zur Mittelfläche vor — dieselbe Definition wie Cziberes δ_K (S. 216: „Abstand der Kontur senkrecht zur Skelettlinie"). |
| Stromflächen r(σ) und Breite b(σ) | **Ja, aber mit Zwischenschritt.** Aus dem konvergierten umfangsgemittelten Feld: Stromflächen als Isolinien der Stromfunktion, b als deren Normalabstand. Kein zusätzliches Modell nötig, aber ein Nachbereitungsmodul. |
| Schaufelzahl N, Umschlingungswinkel φ_L | **Ja.** N ist Eingabe, φ_L folgt aus der Mittelfläche. |

**Notwendiger Zwischenbaustein:** ein Modul „Mittelfläche + Dicke + Stromflächen → ebenes
Gitter in der Bildebene" — also die Abbildung (3.3) rückwärts angewandt auf das Ergebnis des
Inversverfahrens. Das ist Standardgeometrie, keine Forschung.

**Was die Kopplung *nicht* leisten kann — drei harte Grenzen:**

1. **Keine radiale Kopplung.** Czibere friert die Teilkanalgeometrie des Auslegungspunkts ein.
   Das Inversverfahren löst das radiale Gleichgewicht — aber nur im Auslegungspunkt. Für
   Teillast wird diese Information verworfen. Für ein axiales Laufrad mit stark veränderlicher
   Belastung über die Spannweite (genau unser Zielfall, siehe FAHRPLAN Phase 8) ist das die
   ernsteste Einschränkung.
2. **Kein Verlust.** ψ̄_th ist die Euler-Druckzahl. Das η-Kennfeld aus Phase 6 braucht zusätzlich
   das Verlustmodell (Scholz/AGARD, Denton). Czibere liefert die *ideale* Kennlinie, gegen die
   die Verluste abgezogen werden.
3. **Kein Ablösekriterium.** Die Gerade extrapoliert unbegrenzt. Der Nutzbereich muss von außen
   gesetzt werden.

**Wo die Kopplung echten Mehrwert bringt — und das ist der stärkere Punkt:** In FAHRPLAN
Abschnitt „Ergebnisse aus Phase 0", Punkt 7 steht, dass die Schaufeldruckverteilung des
Inversverfahrens nur näherungsweise stimmt (unendlich dünne Schaufeln, kein Staupunkt) und σ
deshalb aus der CFD kommen muss. **Czibere hat diese Schwäche nicht:** er rechnet mit endlicher
Dicke (Quellbelegung q*, δ_K nach (4.33)/(4.34)) und gibt mit (4.36), S. 226 eine
**Konturgeschwindigkeit** an — inklusive der Aussage, dass sie im Nasenpunkt bei stoßfreier
Zuströmung Null ist. Damit ist im 2D-Schnitt eine Saugspitzen- und Kavitationsbewertung möglich,
die das Inversverfahren allein nicht hergibt. **Das ist ein Argument, die Ankopplung nicht nur
für die Kennlinie, sondern auch für Thema C3 (σ-Bewertung) zu nutzen** — als billiges Vorfilter
vor der CFD, nicht als deren Ersatz.

### 4.4 Nutzung für die Nachprüfung des Inzidenzverhaltens (Risikotabelle FAHRPLAN)

Der Risikoeintrag „Vorderkantensingularität, Inzidenzverhalten → Nachprüfung über Czibere
Gl. 5.19/5.20" lässt sich präzisieren:

- Das Inversverfahren legt die Vorderkante über verschwindende Belastung stoßfrei aus.
  **Czibere (5.19)/(5.20) ist die unabhängige Gegenprobe:** man rechnet aus der *fertigen*
  Geometrie die drei Konstanten und prüft, ob φ̄* (5.20) den Auslegungspunkt trifft.
- Trifft es nicht, ist die Vorderkantenbehandlung des Inversverfahrens fehlerhaft — und zwar
  **ohne CFD** feststellbar. Das ist ein billiger Test mit hoher Aussagekraft.
- Zusätzlich liefert (5.20) φ̄*(ctg α₁): den **stoßfreien Betriebspunkt über den ganzen
  Leitschaufelbereich**. Genau das, was FAHRPLAN Phase 6 als „stoßfreier Betriebspunkt über den
  Bereich" fordert.
- (5.21) φ̄_d ist der zweite ausgezeichnete Punkt: drallfreie Abströmung, also
  bestwirkungsgradnahe Betriebslage einer Turbine. **Der Abstand φ̄* ↔ φ̄_d ist eine
  Auslegungsgüte-Kennzahl:** liegen beide zusammen, ist der Schnitt konsistent ausgelegt.
  Fallen sie auseinander, verliert man entweder am Eintritt (Stoß) oder am Austritt (Restdrall).
  *(Diese Interpretation ist meine, nicht Cziberes — er stellt beide Größen nebeneinander, ohne
  sie zu vergleichen.)*

---

## 5. Teilkanäle, Breite b, und der Vergleich zum Zangeneh-Weg

### 5.1 Definition der Teilkanäle

> „Dabei wird idealisierend angenommen, daß die Stromflächen der Strömung im Schaufelraum
> koaxiale Rotationsflächen sind und der Schaufelraum mit diesen Flächen in sog. Teilkanäle
> zerlegt werden kann." (S. 215)

> „…indem die Strömung im Schaufelraum durch Rotationsflächen in Teilkanäle zerlegt und das in
> den mittleren Stromflächen der Teilkanäle auftretende Geschwindigkeitsfeld auf eine ebene
> Gitterströmung transformiert wird." (S. 215)

Ein Teilkanal ist also die Schicht zwischen zwei benachbarten Rotations-Stromflächen. `b` ist
seine lokale, **längs σ veränderliche** Dicke (Abb. 1, S. 217: „Lage und Koordinaten des
Teilkanals"). Gerechnet wird auf der **mittleren** Stromfläche (F); `c_σ`, `c_φ` sind
Durchschnittswerte in der zur Fläche senkrechten Richtung (S. 216).

### 5.2 Wie b in die ebene Gitterströmung eingeht

Das ist der methodische Kern. Aus Kontinuität und Wirbelfreiheit ergeben sich auf der
Stromfläche (3.1)/(3.2), S. 216:

```
  ∂c_σ/∂σ + (1/r)∂c_φ/∂φ + ( (1/r)dr/dσ + (1/b)db/dσ ) c_σ = 0
  ∂c_φ/∂σ − (1/r)∂c_σ/∂φ + (1/r)(dr/dσ) c_φ = 0
```

Nach der konformen Abbildung (3.3) und Einführung des Potentials Φ bleibt in der Bildebene die
**Poisson-Gleichung** (3.6), S. 217:

```
  ∂²Φ/∂ξ²  +  ∂²Φ/∂η²  =  − (1/b)(db/dξ) · c_ξ
```

> „Aus der Differentialgleichung (3.6) ist ersichtlich, daß der Einfluß der veränderlichen Breite
> b des Teilkanals auf die ebene Gitterströmung in einer Flächen-Quellbelegung zum Ausdruck
> kommt." (S. 218)

**Das ist die zentrale Idealisierung:** die gesamte 3D-Information des Teilkanals — Radiusverlauf
*und* Breitenverlauf — wird in (a) die konforme Abbildung und (b) eine **verteilte Quellbelegung
in der Ebene** gepackt. Die Randbedingungen (3.7a/b) sind die Geschwindigkeitskomponenten weit
vor und weit hinter dem Gitter.

Die von dieser Flächenquelle induzierte Geschwindigkeit ist `c_B` (3.12), S. 219 — für die
2. Hauptaufgabe nur in erster Näherung (5.7), S. 227:

```
  c_Bξ^(1)/c_m + c_∞ξ/c_m  =  b_R/b  +  Σ_{μ=1}^{n} B_μ m*_μ
```

### 5.3 Vergleich Czibere ↔ Zangeneh/Hawthorne-Tan

**Wo die beiden Idealisierungen übereinstimmen:**

| Punkt | beide |
|---|---|
| Grundmodell | reibungsfreie Potentialströmung, Schaufel durch **Singularitätenbelegungen auf der Mittelfläche** ersetzt |
| Zerlegung der Belegung | **Wirbelbelegung** trägt die Belastung/Zirkulation, **Quellbelegung** trägt die Dicke — bei Czibere γ und q (S. 218), bei Hawthorne/Tan gebundene+freie Wirbel und Blockage |
| Endliche Schaufelzahl explizit | ja, beide — Czibere über den cth-Gitterkern (3.10)/(4.12)/(4.13), Zangeneh über die Fourier-Reihe des periodischen Anteils |
| Hinterkante | Kutta — bei Czibere im Reihenansatz (5.1) eingebaut (γ*→0 bei Θ=π) |
| Vorderkante | stoßfreie Zuströmung als Auslegungsbedingung; bei Czibere ausdrücklich `A₀ = 0` (5.19) bzw. γ an der VK Null (S. 222) |
| Stromflächen | achsensymmetrisch |
| Dicke | wird **vorgegeben**, nicht hergeleitet |

**Wo sie auseinanderlaufen — und das ist der wesentliche Unterschied:**

| Punkt | Czibere 1964 | Zangeneh-Typ |
|---|---|---|
| **Kopplung über die Spannweite** | **Keine.** Jeder Teilkanal wird für sich in einer eigenen Bildebene gelöst. Die Teilkanalgeometrie `r(σ)`, `b(σ)` ist **Vorgabe**, kein Ergebnis. | **Kern des Verfahrens.** Der umfangsgemittelte Anteil ist eine echte 2D-Meridianrechnung mit Schaufelkraft; die Stromflächenlage ist **Teil der Lösung**. Radiales Gleichgewicht wird gelöst, nicht angenommen. |
| **Struktur der Zerlegung** | geometrisch: 3D → Stapel unabhängiger ebener Gitter, verbunden nur über die vorgegebene Breite b | strömungsmechanisch: Feld = umfangsgemittelter Anteil + periodischer Anteil (Fourier) — beide **im selben 3D-Raum** |
| **b bzw. Kanalaufweitung** | **Quellterm** in der ebenen Poisson-Gleichung (3.6); nur 1. Näherung genutzt | im umfangsgemittelten Feld exakt enthalten (Meridiankanalgeometrie) |
| **Richtung der Aufgabe** | **beide**: 1. Hauptaufgabe = Entwurf (Abschnitt 4), 2. Hauptaufgabe = Nachrechnung (Abschnitt 5). Für uns zählt die zweite. | nur invers |
| **Vorgabegröße beim Entwurf** | Geschwindigkeitsdreiecke an Ein-/Austritt + Singularitätenverteilung längs der Trägerkurve, **je Stromfläche in der Bildebene** | `∂(r·c̄_θ)/∂m` über Meridian **und Spannweite**, dreidimensional |
| **Iteriert wird** | die **Trägerkurve** (s_i) gegen die Skelettlinie (S_i) — bis Träger- und induzierte Stromlinie zusammenfallen (S. 221) | die **Mittelfläche** gegen die Tangentialitätsbedingung |
| **Dicke im Modell** | **endlich**, mit Konturbestimmung (4.33)/(4.34) und Konturgeschwindigkeit (4.36) inkl. Staupunktaussage | in der Leguizamón-Fassung **unendlich dünn**, Dicke nur als Blockage; Druckverteilung deshalb nur genähert |
| **Kompressibilität** | inkompressibel | Zangeneh 1991 kompressibel |
| **Starke Wölbung** | ausdrücklich zugelassen, weil Singularitäten auf der iterierten Skelettlinie sitzen (S. 221) | ebenfalls (große Ablenkung ist der Titel von Hawthorne et al. 1984) |

**Zusammengefasst:** Beide Verfahren stehen auf derselben Idee (Schaufel = Singularitätenbelegung
auf der Mittelfläche, endliche Schaufelzahl explizit). Sie unterscheiden sich darin, **wie das
3D-Problem faktorisiert wird**. Czibere faktorisiert **geometrisch** — Stapel ebener Gitter,
Kopplung nur über die vorgegebene Breite; die Meridianströmung muss von außen kommen und bleibt
starr. Zangeneh faktorisiert **strömungsmechanisch** — umfangsgemittelt plus periodisch, beide im
Ringraum; die Meridianströmung ist Teil der Lösung.

**Praktische Folgerung für unser Projekt:** Die beiden Verfahren sind nicht Konkurrenten, sondern
passen zusammen wie Rechner und Prüfer. Das Inversverfahren löst genau das, was Czibere
voraussetzt (Stromflächenlage, Breitenverteilung, Mittelfläche). Czibere löst genau das, was das
Inversverfahren nicht hergibt (Kennlinie außerhalb des Auslegungspunkts, stoßfreier Punkt,
Konturgeschwindigkeit mit endlicher Dicke). **Die Ankopplung ist eine Einbahnstraße
Inversverfahren → Czibere, und in dieser Richtung ist sie sauber.**

---

## 6. Algebraische Selbstprüfung der Gleichungen 5.20, 5.21, 5.23

Dies ist die Bestätigung, dass die visuelle Ablesung stimmt. Abkürzungen:
`X ≡ (b_R/b_1)·ctg α₁`, `S ≡ G₀ + G_φ/φ̄`.

**(a) Konsistenz von (5.16) mit (5.15) und (5.18).**
Aus (5.16): `ϰ(G_ϰ+1) = X − G₀ − G_φ/φ̄` ⇒ `ϰ = X − (G₀ + G_ϰϰ + G_φ/φ̄) = c_1η/c_m − ½·Δc_η/c_m`.
Das ist genau `c_∞η = c_1η − ½Δc_η`, also die Vektormittelgeschwindigkeit. ✔
Bestätigt zugleich `ϰ = c_∞η/c_m` (S. 228) und `ctg α₁ = c_1η/c_1ξ`.

**(b) Herleitung von (5.18)₂ aus (5.15)–(5.17).**
`c_2η/c_m = X − 2S − 2G_ϰ(X−S)/(1+G_ϰ) = [X(1−G_ϰ) − 2S]/(1+G_ϰ)`
`= (1−G_ϰ)/(1+G_ϰ)·X − 2/(1+G_ϰ)·(G₀ + G_φ/φ̄)`. **Identisch mit dem Druck.** ✔

**(c) Herleitung von (5.20) aus (5.19)+(5.16).**
`A₀₀ + A₀ϰ(X−G₀−G_φ/φ̄*)/(1+G_ϰ) + A₀φ/φ̄* = 0`, mit `(1+G_ϰ)φ̄*` durchmultipliziert:
`φ̄*[A₀₀(1+G_ϰ) + A₀ϰ(X−G₀)] = A₀ϰG_φ − A₀φ(1+G_ϰ)`
`φ̄* = [A₀φ(G_ϰ+1) − A₀ϰG_φ] / [A₀ϰ(G₀ − X) − A₀₀(G_ϰ+1)]`. **Identisch mit dem Druck.** ✔

**(d) Herleitung von (5.21) aus (5.18)₂ = 0.**
`(1−G_ϰ)X = 2G₀ + 2G_φ/φ̄_d` ⇒ `φ̄_d = 2G_φ/[(1−G_ϰ)X − 2G₀]`. **Identisch.** ✔

**(e) Herleitung von (5.23) aus (5.22)+(5.15)+(5.16).**
`ψ̄_th = 2 sign ω · (Δc_η/c_m) · φ̄ = 4 sign ω · φ̄ · (G₀ + G_ϰϰ + G_φ/φ̄)`,
und `G₀ + G_ϰϰ + G_φ/φ̄ = [S + G_ϰX]/(1+G_ϰ)`, also
`ψ̄_th = (4 sign ω/(1+G_ϰ))·[G_φ + (G₀ + G_ϰX)·φ̄]`. **Identisch mit dem Druck.** ✔

Fünf unabhängige Konsistenzprüfungen, alle exakt. Damit ist die Ablesung von (5.15)–(5.23)
rechnerisch abgesichert.

---

## 7. Fazit

**Liegen 5.19–5.23 belastbar vor? Ja, vollständig und rechnerisch bestätigt.** Alle fünf
Gleichungen sind aus dem Faksimile eindeutig lesbar; drei davon (5.20, 5.21, 5.23) wurden aus den
übrigen unabhängig hergeleitet und stimmen termgenau. Sämtliche Symbole (A₀₀, A₀ϰ, A₀φ, G₀, G_ϰ,
G_φ, ϰ, φ̄, φ̄*, φ̄_d, ψ̄_th, b, b_R, b₁, b₂, R, c_m, U, l, t, λ, δ_K, η_S, Θ, α₁) sind mit
Definitionsgleichung, Gleichungsnummer und Seite belegt. **Ein erneuter Griff zum Original ist
für die Implementierung nicht erforderlich** — mit einer Ausnahme (siehe unten).

**Was aus dem Aufsatz *nicht* zu holen ist — ausdrücklich markiert:**

1. **Die Parallelschaltung der Teilkanäle wird in einem einzigen Satz genannt, ohne Formel** (S.
   230). Der Aufsatz enthält **kein Zahlenbeispiel und keine gezeichnete Kennlinie** — nur 5
   geometrische Abbildungen. Der Summationsalgorithmus muss selbst festgelegt werden; mein
   Vorschlag steht in Abschnitt 3.4 und ist als Interpretation gekennzeichnet.
2. **Gültigkeitsband der Geraden** (Inzidenzbereich bis zur Ablösung): nicht angegeben.
3. **Grenze für die Breitenänderung db/dσ**, bis zu der die 1. Näherung von c_B trägt: nur
   qualitativ begründet (S. 227), nicht quantifiziert.
4. **Bezugsradius R bei mehreren Teilkanälen:** der Text sagt „nomineller Halbmesser des
   Schaufelrades" (S. 221) — maschinenweit, ein Wert. `b_R` und `c_Rm` sind dagegen
   teilkanalbezogen. Für die Parallelschaltung muss R für alle Teilkanäle gleich gewählt werden,
   sonst sind ψ̄ und φ̄ nicht addierbar. *(leichte Restunsicherheit in der Lesart)*
5. **Wenn die Systemkoeffizienten selbst implementiert werden sollen** (α_μν, β_μν, ᾱ_μν, β̄_μν,
   m_μ, m*_μ, k_μ), sind die zugehörigen Integrale auf S. 226–228 zwar vollständig lesbar, aber
   lang. Für diesen Fall lohnt ein zweiter Blick ins Faksimile — für die Kennlinienauswertung
   selbst (Abschnitt 1 dieses Dokuments) nicht.

**Ankopplung an ein 3D-Inversverfahren: möglich und sinnvoll.** Die Eingangsliste von Abschnitt 5
ist rein geometrisch (Mittelfläche, Dickenverteilung, Stromflächen, Schaufelzahl) — also genau
die Ausgabe des Inversverfahrens. Die größte Näherung von Abschnitt 5 (Skelettlinie ≈
Symmetrielinie) **entfällt bei dieser Kopplung sogar**, weil die Mittelfläche exakt bekannt ist.
Zu bauen ist ein Abbildungsmodul (Mittelfläche + Stromflächen → ebenes Gitter nach (3.3)) und ein
Löser für drei 2n×2n-Systeme mit gemeinsamer Matrix. Die drei harten Grenzen — keine radiale
Kopplung bei Teillast, keine Verluste, kein Ablösekriterium — sind zu dokumentieren, nicht zu
umgehen.

---

### Anhang: Arbeitsdateien

| Datei | Inhalt |
|---|---|
| `Referenz/_phase0/_czibere1964_text.txt` | OCR-Rohtext, 16 Seiten. **Nur Suchindex — Formeln unbrauchbar.** |
| Faksimile-Renderings (300 dpi, Scratchpad, nicht versioniert) | Grundlage aller hier zitierten Gleichungen |

Reproduktion der Renderings:

```powershell
$env:PYTHONIOENCODING='utf-8'
python -c "import fitz; d=fitz.open(r'PFAD.pdf'); p=d[15]; p.get_pixmap(dpi=300).save(r'S230.png')"
```
(Index 15 = PDF-Seite 16 = Journalseite 230, dort stehen 5.17–5.23.)
