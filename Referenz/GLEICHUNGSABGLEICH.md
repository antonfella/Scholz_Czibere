# Gleichungsabgleich Borges ↔ Zangeneh ↔ Leguizamón

Stand 13.08.2026. Anlass: Leguizamón & Avellan berichten „mathematical inconsistencies between
the articles of Borges [3] and Zangeneh [5], specifically in the final form of the equations in
the curvilinear coordinate system which hinder independent implementations of the method",
**ohne sie zu benennen**. Da unsere Implementierung im Clean-Room aus diesen Quellen geschrieben
wird, muss der Widerspruch aufgelöst und nicht nur zur Kenntnis genommen werden.

Quellen (alle im Bestand):

| Kürzel | Werk |
|---|---|
| **B90** | Borges, J. E.: A Three-Dimensional Inverse Method for Turbomachinery, Teil I — Theory. J. Turbomach. 112(3) 346–354 (`Literatur/62_…`) |
| **Z91** | Zangeneh, M.: A compressible three-dimensional design method… IJNMF 13(5) 599–624 (`Literatur/63_…`) |
| **HT84** | Hawthorne u. a. / Tan u. a. 1984, Teile I und II (`Literatur/60_…`, `61_…`) |
| **Y91** | Yang, Y.-L.: MIT-Dissertation 1991 (`Literatur/59_…`) |
| **LA20** | Leguizamón & Avellan, Energies 13 (2020) 2020 (`Literatur/13_…`) |
| **Code** | GPL-Referenzimplementierung — **nur als Orakel**, siehe D4 |

Arbeitsdateien: `_abgleich/`. Die eingebetteten Textebenen der Scans geben die Prosa wieder, sind
aber **bei Vorzeichen und Indizes unzuverlässig**; alle unten wiedergegebenen Gleichungen sind aus
den gerenderten Faksimiles abgelesen, nicht aus der OCR.

---

## Ergebnis 1 — Die Vorzeichenkonvention des periodischen Anteils ist aufgelöst

**Das war der gefährlichste offene Punkt** (Fallstrick 4.2 in
`PHASE0_Referenzimplementierung.md`): LA20 schreibt die Gleichung für den periodischen Anteil
komplex, und die Aufspaltung in Kosinus- und Sinusreihe ist daraus nicht eindeutig. Wer sie falsch
rät, bekommt eine spiegelverkehrte Tangentialgeschwindigkeit und eine Mittelfläche, die in die
falsche Richtung läuft — **ohne dass die Iteration divergiert**.

### B90 gibt die Gleichungen reell an — damit ist nichts zu raten

B90, S. 348, Gl. (10a), k-te **Kosinus**-Harmonische:

```
∂²Φᶜₖ/∂r² + (1/r)∂Φᶜₖ/∂r + ∂²Φᶜₖ/∂z² − (k²B²/r²)·Φᶜₖ
      =  − [∇²rV̄_θ]·2sin(kBf)/(kB)  +  [∇α·∇rV̄_θ]·2cos(kBf)
```

B90, Gl. (11a), k-te **Sinus**-Harmonische:

```
∂²Φˢₖ/∂r² + (1/r)∂Φˢₖ/∂r + ∂²Φˢₖ/∂z² − (k²B²/r²)·Φˢₖ
      =  + [∇²rV̄_θ]·2cos(kBf)/(kB)  +  [∇α·∇rV̄_θ]·2sin(kBf)
```

Mit α = θ − f(r,z) und rV̄_θ achsensymmetrisch gilt in der Meridianebene **∇α·∇rV̄_θ = −∇f·∇rV̄_θ**
(die θ-Komponente von ∇α trifft auf ∂rV̄_θ/∂θ = 0). Eingesetzt:

```
Kosinus:  RHS = − 2sin(kBf)/(kB)·∇²rV̄_θ  −  2cos(kBf)·(∇f·∇rV̄_θ)
Sinus:    RHS = + 2cos(kBf)/(kB)·∇²rV̄_θ  −  2sin(kBf)·(∇f·∇rV̄_θ)
```

### Vergleich mit LA20

LA20 Gl. (11) bzw. (30): RHS = e^(−inBf)/(inB)·∇²rC̄θ − e^(−inBf)·ζ, mit ζ = ∇f·∇rC̄θ.
Zerlegt:

- Realteil = −sin(nBf)/(nB)·∇²rC̄θ − cos(nBf)·ζ
- Imaginärteil = −cos(nBf)/(nB)·∇²rC̄θ + sin(nBf)·ζ

**Kosinusreihe:** B90 = 2 × Realteil von LA20. **Übereinstimmung**, Faktor 2 ist die
Zusammenfassung der ±n-Harmonischen (LA20 Gl. (9)/(10) summieren von −∞ bis ∞, B90 Gl. (3)
schreibt δ_p(α) = 1 + Σ_{k≥1} 2cos(kBα)).

**Sinusreihe:** B90 = **−2 ×** Imaginärteil von LA20.

### Auflösung

Das ist **kein Widerspruch, sondern eine Konventionsfrage** — LA20s komplexe Schreibweise setzt
implizit Φₙ = Φᶜₙ − iΦˢₙ voraus. Entscheidend ist, welche Konvention mit den nachgelagerten
Gleichungen (36)–(38) zusammenpasst, insbesondere

```
c_θ,bl = Σ (nB/r)·[ Φˢₙ cos(nBf) − Φᶜₙ sin(nBf) ]        LA20 Gl. (38)
```

Die Gegenprobe am Orakel entscheidet die Frage: die Referenzimplementierung baut ihre rechten
Seiten als

```
Kosinus:  (1/B)·[ −2sin(nBf)/(nB)·∇²rC̄θ  −  2cos(nBf)·ζ ]
Sinus:    (1/B)·[ +2cos(nBf)/(nB)·∇²rC̄θ  −  2sin(nBf)·ζ ]
```

— also **exakt B90**, nicht den naiven Imaginärteil von LA20 Gl. (30).

> **Festlegung für unsere Implementierung: die reellen Gleichungen B90 (10a)/(11a) sind maßgeblich.**
> Sie sind eindeutig, benötigen keine Konventionsannahme und stimmen mit der validierten
> Referenzimplementierung überein. LA20 Gl. (30) wird nur für die krummlinige Operatorform
> herangezogen, nicht für die Vorzeichen der rechten Seite.

Damit ist Fallstrick 4.2 nicht mehr offen, sondern entschieden.

---

## Ergebnis 2 — Die mittlere Strömung wird bei B90 und LA20 grundsätzlich verschieden behandelt

Das ist **kein** Vorzeichenproblem, sondern ein Formulierungsunterschied, und es erklärt, warum ein
direkter Gleichungsvergleich zwischen den Quellen in die Irre führt.

| | B90 | LA20 (nach Z91) |
|---|---|---|
| Gesuchte Größe | **Geschwindigkeitspotential Φ₀(r,z)** | **Stokes'sche Stromfunktion Ψ(r,z)** |
| Gleichung | Poisson, B90 Gl. (9a) | elliptisch mit Konvektionstermen, LA20 Gl. (3)/(22) |
| Operator | gewöhnlicher Laplace: ∂²/∂r² + (1/r)∂/∂r + ∂²/∂z² | Stokes: ∂²/∂r² − (1/r)∂/∂r + ∂²/∂z² |
| Dicke / Blockage | **nicht enthalten** — Schaufeln als unendlich dünn | Blockagefaktor B_f in ln(1/B_f)-Termen |

B90 Gl. (9a) lautet

```
∂²Φ₀/∂r² + (1/r)∂Φ₀/∂r + ∂²Φ₀/∂z²  =  (1/r)·∂/∂r[ r²V̄_θ ∂f/∂r ]  +  ∂/∂z[ rV̄_θ ∂f/∂z ]
```

**Praktische Folge — und das ist der Kern des berichteten „Widerspruchs":** das Vorzeichen des
1/r-Terms unterscheidet sich zwischen den beiden Formulierungen **notwendigerweise**, weil der
eine Operator der Stokes'sche Stromfunktionsoperator ist und der andere der gewöhnliche
Laplace-Operator. Wer B90s mittlere Gleichung mit Z91/LA20s mittlerer Gleichung Term für Term
vergleicht, findet einen Vorzeichenkonflikt, der keiner ist — es sind verschiedene abhängige
Variablen.

Genau dieser Effekt taucht innerhalb von LA20 noch einmal auf: µ (Gl. 23, mittlere Strömung,
Stokes) trägt **−**(1/r)∂ξ/∂r, µ̃ (Gl. 32, periodischer Anteil, Laplace) trägt **+**(1/r)∂ξ/∂r.
Das ist Fallstrick 4.1 — jetzt mit Begründung statt nur als Beobachtung.

> **Festlegung: wir folgen der Ψ-Formulierung (Z91/LA20).** Sie enthält die Blockage, die B90 nicht
> hat, und die Dicke ist für Wasserturbinen nicht vernachlässigbar. B90 dient als unabhängige
> Kontrolle des periodischen Anteils, nicht der mittleren Strömung.

---

## Ergebnis 3 — Die Konstantarbeits-Annahme stammt von Borges, nicht von Leguizamón

Wörtlich, B90 S. 348, linke Spalte:

> „our attention will be focused only on designs that **impose constant work along the span**,
> because this presents some advantages, as will be discussed later on. For these conditions and
> according to Kelvin's theorem, the flow is everywhere irrotational."

Die Begründung ist **nicht** Bequemlichkeit, sondern der Kelvin'sche Satz: nur bei konstanter
Arbeit über die Spannweite bleibt die Strömung überall wirbelfrei, und nur dann ist die gesamte
Wirbelstärke an die Schaufeloberflächen gebunden (B90 Gl. (2): Ω = [∇rV̄_θ × ∇α]·δ_p(α)).

**Das ist für unser Vorhaben die wichtigste Einzelaussage dieses Abgleichs.** Die im Fahrplan als
Entwicklungsanteil benannte Aufhebung der Konstantarbeit (Thema 5.1) ist damit **kein
Implementierungsdetail, sondern ein Eingriff in die Modellgrundlage**: sobald die Arbeit über die
Spannweite variiert, entsteht freie Wirbelstärke im Feld, die Ω-Darstellung nach Gl. (2) trägt
nicht mehr, und die Clebsch-Zerlegung muss um den freien Anteil erweitert werden.

→ Zu klären ist, ob HT84 Teil II (Ringgitter) oder Z91 diesen Fall bereits behandeln — beide sind
im Bestand, aber in diesem Abgleich noch nicht ausgewertet. Falls nicht, ist Watanabe & Harada 1999
(`Literatur/77_…`) die einzige Spur.

> **GEKLÄRT 16.08.2026 — nein, keine der beiden behandelt ihn.** Beide schließen ihn ausdrücklich
> aus, und zwar in den Grundannahmen, nicht nebenbei:
>
> - **HT84-II** (Volltext, Abschn. 2): „We shall assume that the flow is irrotational throughout so
>   that the only vorticity is the bound vorticity in the blade surfaces and **there is no trailing
>   vorticity due to spanwise variation of circulation about each blade**." Und weiter: „The
>   dependence of the vorticity on the axial distance only and not on the radius prescribes a
>   constant circulation or *free vortex* type of blading with no trailing vorticity." Die
>   Ansatzfunktion ist rV_θ = rV_θ(z) — **ohne Radiusabhängigkeit**. Andere Belastungsverteilungen
>   wurden probiert (γ ∝ sinβ − sin2β), aber allesamt über *z*, nie über die Spannweite.
> - **Z91**: Annahme (b) „There is no trailing shed vorticity", Praxis (iii) gleiche rV_θ an der
>   Hinterkante über die Spannweite.
>
> **Zweiter Fundort der Annahme — wichtiger als der erste.** Z91 nutzt die Abwesenheit der
> Wirbelschleppe nicht nur in der Ω-Darstellung, sondern ein zweites Mal in der **Randbedingung
> stromab**: „In the absence of shed vorticity the velocity far downstream will be uniform […]
> This condition can be implemented by imposing Φ = 0" (Gl. 24b). Genau so steht es in unserem
> Löser: `src/inverse_design/periodic.py:196`, `xi_max = BoundaryCondition("dirichlet", 0.0)`.
>
> Damit sitzt die Konstantarbeits-Annahme an **zwei** Stellen im Code, nicht an einer. Eine
> Modellerweiterung müsste beide anfassen: den freien Wirbelterm in Ω *und* die Auslaufbedingung,
> die bei abgehender Wirbelstärke kein homogenes Dirichlet mehr sein darf.
>
> Praktisch beobachtet: Gibt man r·c_θ spannweitig veränderlich vor (App-Schalter `Drall`), läuft
> die Rechnung zwar, aber die Drehmomentbilanz auf beiden Wegen reißt — 0,37 % bei Freiwirbel
> gegen 6,5 % bei r·c_θ ~ r und 11 % bei r^1,5. Das ist das Messbarwerden des fehlenden
> Wirbelanteils, kein numerischer Fehler.

**Der Fahrplan ist an dieser Stelle zu schärfen:** Punkt 5.1 ist derzeit als „Randbedingung
aufbohren" formuliert. Richtig ist „Wirbelmodell erweitern".

---

## Ergebnis 4 — Die Wandbedingung ist allgemeiner als bisher notiert

Fallstrick 4.11 stand bisher als „∂(rC̄_θ)/∂n = ∂f/∂n = 0 an Nabe und Kranz", nach Yang 2019.
**Das ist der Sonderfall, nicht die Bedingung.** HT84 Teil II leitet sie in Abschnitt 2.2
(„A Kinematic Condition for the Blade Camber Line at the Boundary Walls") her.

Ausgangspunkt ist die Wandbedingung n·(V⁺ − V⁻) = 0 zusammen mit Ω = ∇rV̄_θ × ∇α. Daraus folgt

```
n · [ (∇α·∇rV̄_θ)·∇α  −  (∇α·∇α)·∇rV̄_θ ]  =  0            HT84-II Gl. (21)
```

und mit n = e_r an Nabe und Kranz die auswertbare Form **HT84-II Gl. (22)**, eine Beziehung
zwischen ∂f/∂r und ∂f/∂z an der Wand, in der ∂rV̄_θ/∂r und ∂rV̄_θ/∂z auftreten.

Die entscheidenden Sätze, wörtlich:

> „As rV_θ is specified, (22) leads to a relationship between ∂f/∂r and ∂f/∂z at the wall.
> If, as in the present example, ∂rV_θ/∂r is zero at the wall (and indeed everywhere), then
> **∂f/∂r must be zero there**. […] **When ∂rV_θ/∂r is not zero at the wall it appears to be
> possible to obtain other values for ∂f/∂r.**"

> „Condition (22) can be shown to be equivalent to the condition that **the component of bound
> vorticity tangential to the wall must vanish at the wall**. Such a condition is required to
> avoid the infinitely large induced velocities associated with discrete vortices near the walls."

Und zur Rolle im Verfahren:

> „(22) is merely a consequence of applying the wall boundary condition V_r = 0 […]. It is a
> consequence which would be eventually arrived at in a convergent computing process. **We use it
> to shorten computing time and prevent divergence.**"

### Was daraus folgt

1. **∂f/∂n = 0 gilt nur bei spannweitig konstantem rV̄_θ an der Wand.** Genau das ist der
   Freiwirbelfall, den HT84 und die Referenzimplementierung rechnen. Für unseren Zielfall —
   spannweitig veränderliche Belastung — ist ∂rV̄_θ/∂r an der Wand **nicht** null, und dann ist
   die allgemeine Form Gl. (22) zu verwenden. Yang 2019 wörtlich zu übernehmen wäre eine
   unnötige und falsche Einschränkung.
2. **Die Bedingung ist keine zusätzliche Forderung, sondern eine Folge.** Sie stellt sich in einer
   konvergenten Rechnung von selbst ein; explizit erzwungen wird sie, um Rechenzeit zu sparen und
   Divergenz zu verhindern. Das ändert die Einordnung: sie gehört als **Stabilisierung** in den
   Löser, nicht als Assertion in die Eingabeprüfung von Phase 5.
3. Physikalische Deutung: die wandtangentiale Komponente der gebundenen Wirbelstärke muss
   verschwinden, sonst entstehen unendliche induzierte Geschwindigkeiten. Z91 beschreibt dieselbe
   Endwand-Singularität und verweist auf Gitter mit Pfeilung und mit „varying spanwise
   circulation".

> **Korrektur an `PHASE0_Referenzimplementierung.md`, Punkt 4.11 und an Phase 5 des Fahrplans:**
> nicht „∂f/∂n = 0 als Assertion", sondern **HT84-II Gl. (22) als Wandbedingung im Löser**, mit
> ∂f/∂n = 0 als Spezialfall für konstantes rV̄_θ.

---

## Ergebnis 5 — Konstante Arbeit ist gemeinsame Modellgrundlage aller vier Quellen

Ergebnis 3 hat gezeigt, dass B90 die Annahme trifft. Die Gegenprobe bei den übrigen Quellen fällt
eindeutig aus — **keine** behandelt spannweitig veränderliche Arbeit:

| Quelle | Wortlaut |
|---|---|
| **HT84-II** | „the only vorticity is the bound vorticity in the blade surfaces and **there is no trailing vorticity due to spanwise variation of circulation** about each blade. In the example to be presented, constant circulation (free vortex) blading will be assumed" |
| **B90** | „designs that **impose constant work along the span** […] according to Kelvin's theorem, the flow is everywhere irrotational" |
| **Z91** | Annahme (b): „**There is no trailing shed vorticity.**" Entwurfspraxis (iii): „To eliminate the trailing vortex sheets and thereby reduce the exit kinetic energy loss, **the same values of rV_θ at the trailing edge were used across the span**" |
| **LA20** | „the extracted work is constant along the blade span" — als Einschränkung benannt |

### Die Unterscheidung, auf die es ankommt

Zu trennen sind zwei Dinge, die leicht verwechselt werden:

- **Spannweitig veränderliche Belastungs*verteilung*** — rV̄_θ(r,z) darf über die Spannweite
  verschieden verlaufen. Das ist erlaubt und wird von der Referenzimplementierung auch genutzt
  (verschiedene Kurven an Nabe und Kranz).
- **Spannweitig veränderliche *Arbeit*** — verschiedene Werte von rV̄_θ **an der Hinterkante**
  über die Spannweite. Das ist in allen vier Quellen ausgeschlossen, weil dann freie
  Wirbelstärke ins Feld abgeht.

Der Referenzcode erzwingt beides zusammen, weil er jede Randkurve einzeln auf Integral eins
normiert (Fallstrick 4.3/4.4). Das ist strenger als nötig: die Modellannahme verlangt nur gleiche
**Endwerte**, nicht gleiche Verläufe.

### Folge für den Entwicklungsanteil

Die Aufhebung ist **kein Randbedingungsumbau, sondern eine Modellerweiterung.** Konkret fehlt:

1. ein Term für die **freie (abgehende) Wirbelstärke** in Ω — die Darstellung
   Ω = (∇rV̄_θ × ∇α)·δ_p(α) trägt nur gebundene Wirbelstärke;
2. die entsprechende Erweiterung der **Clebsch-Zerlegung** und damit neue rechte Seiten in den
   Gleichungen für Φ;
3. die **Wandbedingung in der allgemeinen Form** aus Ergebnis 4, weil ∂rV̄_θ/∂r dann nicht mehr
   verschwindet;
4. eine Aussage über den **Austrittsverlust**: Z91 nennt die Vermeidung der Wirbelschleppen
   ausdrücklich als Mittel, „to reduce the exit kinetic energy loss". Eine veränderliche
   Arbeitsverteilung kostet also Wirkungsgrad, sofern sie nicht anderweitig gewonnen wird —
   der Zielkonflikt gehört in Phase 9, nicht als freie Designvariable in Phase 5.

Watanabe & Harada 1999 (`Literatur/77_…`) bleibt die einzige Spur im Bestand, die gesteuerte
Austrittszirkulation behandelt — dort allerdings am **stehenden** Leitgitter.

---

## Ergebnis 6 — Der krummlinige Widerspruch ist lokalisiert

Z91 gibt die krummlinige Endform in **Anhang I** an (S. 621–622). Für die mittlere Strömung,
**Z91 Gl. (46)**, abgelesen aus dem Faksimile (`_abgleich/Z91_S621_AnhangI_Teil1.png`):

```
α Ψ_ξξ − 2β Ψ_ξη + γ Ψ_ηη
  + Ψ_ξ · { τ + z_η J / r + α[(ln ρ_i/ρ̄)_ξ + (ln 1/B_f)_ξ] − β[(ln ρ_i/ρ̄)_η + (ln 1/B_f)_η] }
  + Ψ_η · { σ + z_ξ J / r + γ[(ln ρ_i/ρ̄)_η + (ln 1/B_f)_η] − β[(ln ρ_i/ρ̄)_ξ + (ln 1/B_f)_ξ] }
  = − r J (ρ̄/ρ_i) · [ f_ξ (rV̄_θ)_η − f_η (rV̄_θ)_ξ ]
```

und **Z91 Gl. (47)**, die Transformationsparameter:

```
J = z_ξ r_η − z_η r_ξ                 α = z_η² + r_η²
β = z_ξ z_η + r r_η                   γ = z_ξ² + r_ξ²
τ = (z_η·DR − r_η·DZ)/J               σ = (r_ξ·DZ − z_ξ·DR)/J
DZ = α z_ξξ − 2β z_ξη + γ z_ηη        DR = α r_ξξ − 2β r_ξη + γ r_ηη
```

Zum Vergleich **LA20 Gl. (22)** mit den Definitionen (16)–(21):

```
α Ψ_ξξ + 2β Ψ_ξη + γ Ψ_ηη + µ Ψ_ξ + ν Ψ_η  =  − r B_f J [ (rC̄θ)_ξ f_η − (rC̄θ)_η f_ξ ]
α = (∂ξ/∂r)² + (∂ξ/∂z)²   β = (∂ξ/∂r)(∂η/∂r) + (∂ξ/∂z)(∂η/∂z)   γ = (∂η/∂r)² + (∂η/∂z)²
```

### 6.1 Die Metriken sind verschieden definiert — nicht falsch, aber unvermischbar

**Z91 verwendet die direkte Metrik** (Ableitungen der physikalischen nach den rechnerischen
Koordinaten: z_ξ, r_η, …), **LA20 die inverse** (∂ξ/∂r, ∂η/∂z, …). In zwei Dimensionen gilt
∂ξ/∂r = z_η/J, ∂ξ/∂z = −r_η/J, ∂η/∂r = −z_ξ/J, ∂η/∂z = r_ξ/J. Daraus folgt unmittelbar:

```
α_LA20 = α_Z91 / J²          γ_LA20 = γ_Z91 / J²
β_LA20 = − (z_ξ z_η + r_ξ r_η) / J²
```

**Damit erklärt sich das auffälligste Merkmal — Z91 schreibt −2β Ψ_ξη, LA20 schreibt +2β Ψ_ξη.**
Das ist kein Fehler, sondern die Folge der entgegengesetzten Vorzeichenkonvention in der
β-Definition. Wer die Gleichungen der einen Quelle mit den Metrikdefinitionen der anderen
kombiniert, bekommt einen Vorzeichenfehler im Mischterm — **und genau das ist die Art von Falle,
die „hinders independent implementations of the method".**

> **Festlegung: durchgängig die inverse Metrik nach LA20 (16)–(21) verwenden**, also auch die
> Vorzeichen von LA20 Gl. (22). Z91 darf nur als Ganzes herangezogen werden, nie termweise.

### 6.2 Ein Satzfehler in Z91 Gl. (47)

Z91 gibt an: **β = z_ξ z_η + r r_η**.

Das kann nicht stimmen. α = z_η² + r_η² und γ = z_ξ² + r_ξ² sind quadratisch in den Ableitungen;
β muss als gemischtes Glied dieselbe Struktur haben, also **β = z_ξ z_η + r_ξ r_η**. Der
abgedruckte Term `r r_η` ist zudem **dimensional unverträglich** mit `z_ξ z_η`: er trägt eine Länge
zu viel und eine Ableitung nach ξ zu wenig.

*Einordnung:* Dies ist eine Folgerung aus Struktur und Dimension, nicht aus einer Fehlerliste des
Verlags — aber sie ist zwingend. Die inverse Metrik oben bestätigt sie unabhängig: dort erscheint
konsistent `r_ξ r_η`.

→ **Wer β aus Z91 abschreibt, erhält Unsinn.** Das ist ein sehr plausibler Kandidat für die von
LA20 gemeldete, aber nicht bezifferte Inkonsistenz.

### 6.3 Eine offene sachliche Differenz: Blockage auf der rechten Seite

Die rechten Seiten unterscheiden sich in zwei Punkten:

| | Z91 Gl. (46) | LA20 Gl. (22) |
|---|---|---|
| Klammer | `f_ξ (rV̄_θ)_η − f_η (rV̄_θ)_ξ` | `(rC̄θ)_ξ f_η − (rC̄θ)_η f_ξ` — **das ist das Negative davon** |
| Vorfaktor | `− r J (ρ̄/ρ_i)` | `− r B_f J` |

Das Vorzeichen der Klammer hebt sich gegen die β-Konvention aus 6.1 auf und ist damit erklärt.

**Nicht erklärt ist der Blockagefaktor.** Z91 trägt B_f in den Koeffizienten von Ψ_ξ und Ψ_η
(über die ln(1/B_f)-Terme), aber **nicht** auf der rechten Seite; dort steht nur das
Dichteverhältnis ρ̄/ρ_i, das für uns wegen ρ = const auf eins geht. LA20 trägt B_f **auf** der
rechten Seite und kein Dichteverhältnis.

Für uns ist das keine Kleinigkeit: B_f liegt im Schaufelbereich typisch bei 0,8–0,95, der
Quellterm unterscheidet sich also um 5–20 %. **Das ist die erste echte sachliche Diskrepanz
dieses Abgleichs, nicht bloß eine Konvention.**

> **ENTSCHIEDEN am 14.08.2026 durch den Orakelabgleich: B_f steht auf der rechten Seite.**
> Die Referenzimplementierung speichert ihren Quellterm; der Vergleich ist eindeutig — mit B_f
> **exakt null** Abweichung, ohne B_f 1,58·10⁻¹. Der Unterschied beträgt im Schaufelgebiet bis zu
> 15,8 %. Einzelheiten: `ORAKELABGLEICH.md`, Ergebnis 2.
>
> Das spricht dafür, dass Z91 Gl. (46) an dieser Stelle unvollständig gesetzt ist — dieselbe Art
> Mangel wie der Satzfehler in β (Ergebnis 6.2). Bewiesen ist es nicht, aber die Beweislast hat
> sich verschoben.

### 6.4 Was Z91 sonst noch beisteuert

- Z91 verwendet **dieselbe Stokes'sche Stromfunktion** wie LA20 (Nomenklatur: „Stokes
  streamfunction (equation (12))") und **denselben Blockagefaktor** (Gl. 9). Ergebnis 2 gilt
  also präzise: der Bruch verläuft zwischen **B90** (Potential, Laplace) einerseits und
  **Z91/LA20** (Stromfunktion, Stokes) andererseits — nicht zwischen Z91 und LA20.
- τ und σ sind bei Z91 über DZ und DR **explizit ausgeschrieben** (Gl. 47). Das ist eine
  brauchbare unabhängige Kontrolle für LA20 Gl. (20)/(21), die dort nur als Operatorausdrücke
  stehen.
- Die Kompressibilitätsterme sind sauber separiert: alles mit ρ_i/ρ̄ entfällt bei ρ = const.
  Z91 ist damit für unseren inkompressiblen Fall ohne Umbau lesbar.

---

## Ergebnis 7 — Periodischer Anteil und Mittelfläche stimmen vollständig überein

Z91 Anhang I, S. 622, gibt auch den periodischen Anteil und die Mittelflächengleichung krummlinig
an (`_abgleich/Z91_S622_AnhangI_Teil2.png`). **Z91 Gl. (49)**, inkompressibel gelesen (alle
ln(ρ̄/ρ_i)-Terme und R_n entfallen bei ρ = const):

```
α Φ_nξξ − 2β Φ_nξη + γ Φ_nηη + Φ_nξ(τ − z_η J/r) + Φ_nη(σ + z_ξ J/r) − (J² n² B²/r²) Φ_n
  = [e^(−inBf)/(inB)]·∇²(rV̄_θ)
    − e^(−inBf)·{ f_ξ[α(rV̄_θ)_ξ − β(rV̄_θ)_η] + f_η[γ(rV̄_θ)_η − β(rV̄_θ)_ξ] }
```

**Z91 Gl. (50)**, Mittelfläche:

```
(V̄_ξ + v_ξbl) f_ξ + (V̄_η + v_ηbl) f_η  =  J² ( rV̄_θ/r² + v_θbl/r − ω )
```

### 7.1 Die Umrechnung geht exakt auf

Neben der Metrikkonvention aus 6.1 gibt es eine zweite, bisher unbemerkte Festlegung:
**Z91 definiert J = z_ξ r_η − z_η r_ξ, also das Negative der üblichen Jacobi-Determinante**
det = r_ξ z_η − r_η z_ξ. Damit ist ∂ξ/∂r = −z_η/J_Z91 und ∂η/∂r = +z_ξ/J_Z91.

Mit den Umrechnungen α_Z91 = J²α_LA20, γ_Z91 = J²γ_LA20, **β_Z91 = −J²β_LA20** und der obigen
J-Konvention ergibt Term für Term:

| Z91-Term | wird zu | LA20-Term |
|---|---|---|
| α Φ_ξξ, γ Φ_ηη | ×J² | α Φ_ξξ, γ Φ_ηη |
| **−2β** Φ_ξη | Vorzeichen aus β-Konvention | **+2β** Φ_ξη |
| τ − z_η J/r | = J²·[(1/r)∂ξ/∂r + τ] | **µ̃** (LA20 Gl. 32) |
| σ + z_ξ J/r | = J²·[(1/r)∂η/∂r + σ] | **ν̃** (LA20 Gl. 33) |
| −(J²n²B²/r²) Φ | ×J² | −(n²B²/r²) Φ |
| f_ξ[α(rV̄θ)_ξ − β(rV̄θ)_η] + f_η[γ(rV̄θ)_η − β(rV̄θ)_ξ] | ×J², β-Vorzeichen | **ζ** (LA20 Gl. 34) |

**Ergebnis: Z91 Gl. (49) = J² × LA20 Gl. (30).** Die Gleichungen sind identisch.

Besonders bemerkenswert ist die Zeile mit µ̃: das **+**(1/r)∂ξ/∂r aus LA20 Gl. (32) erscheint bei
Z91 als **−** z_η J/r — und beide sind dasselbe, weil Z91s J das umgekehrte Vorzeichen trägt. Wer
das nicht bemerkt, baut sich genau den Vorzeichenfehler ein, vor dem Fallstrick 4.1 warnt.

### 7.2 Auch die Mittelflächengleichung stimmt

Der scheinbare J²-Faktor auf der rechten Seite von Z91 Gl. (50) ist kein Widerspruch zu LA20
Gl. (35): Z91s kontravariante Geschwindigkeiten sind ebenfalls J²-skaliert. Aus Z91

```
v_ξbl = Re Σ (α Φ_nξ − β Φ_nη) e^(iknf)
```

folgt mit den Umrechnungen v_ξbl,Z91 = J² · c_ξ,bl,LA20 (LA20 Gl. 36). Division der ganzen
Gleichung durch J² liefert LA20 Gl. (35). **Identisch.**

### 7.3 Was damit feststeht

> **Der von LA20 gemeldete Widerspruch betrifft nicht die Substanz der Gleichungen.** Für den
> periodischen Anteil und die Mittelfläche sind Z91 und LA20 nach Umrechnung der Konventionen
> exakt gleich. Der Unterschied liegt in drei Festlegungen, die keine der beiden Arbeiten
> nebeneinanderstellt:
> 1. direkte gegen inverse Metrik — Faktor J² durchgehend,
> 2. Z91s J als **negative** Jacobi-Determinante,
> 3. daraus folgend das umgekehrte Vorzeichen von β.
>
> Wer Terme aus beiden Quellen mischt, erhält Vorzeichenfehler in Mischterm und Konvektionsterm.
> Das ist die praktische Bedeutung des Satzes „which hinder independent implementations".

Damit verbleiben als **echte** Abweichungen nur zwei Punkte:

- der **Satzfehler in β** (Ergebnis 6.2) — `r r_η` statt `r_ξ r_η`;
- der **Blockagefaktor auf der rechten Seite der Ψ-Gleichung** (Ergebnis 6.3) — die einzige
  offene Sachfrage, in Phase 2 am Orakel zu entscheiden.

---

## Ergebnis 8 — Die Endwand-Singularität, und was sie für die Modellerweiterung bedeutet

Z91 Abschnitt 2.6 („Numerical difficulties", S. 608–609) behandelt den Punkt ausführlich. Er ist
für uns doppelt wichtig: er nennt unseren Zielfall ausdrücklich, und er korrigiert die Einordnung
aus Ergebnis 5.

### 8.1 Der Mechanismus

Die feste Berandung wird durch **Spiegelung des Wirbelbelags** modelliert. Trifft die Schaufel
nicht rechtwinklig auf die Wand, bilden Belag und Spiegelbild einen **geknickten Wirbel**, in
dessen Knickpunkt die induzierte Geschwindigkeit unendlich wird. Zuerst beschrieben von Küchemann
für den Übergang gepfeilter Flügel. Z91 wörtlich:

> „This singularity has been found in the investigation of the flow in cascades of swept and also
> in the analysis of flow through cascades of unswept blades with **varying spanwise circulation**."

Gleichwertige Deutung: die **wandtangentiale Komponente der gebundenen Wirbelstärke** verschwindet
nicht. Das ist derselbe Sachverhalt wie HT84-II Gl. (22) aus Ergebnis 4.

### 8.2 Warum Z91 schärfer vorgeht als HT84

Nach HT84-II Gl. (22) genügt es im Freiwirbelfall, ∂f/∂n = 0 zu setzen. Z91 hält das für nicht
tragfähig:

> „in the present problem there are strong indications that **∂f/∂n is discontinuous**. For
> example, the values of ∂f/∂n obtained from the code by Tan et al. […] exhibited a clear
> **Gibbs' phenomenon** near the endwalls. Furthermore, the values of ∂²f/∂n² seemed to show a
> **delta function behaviour** near the endwalls."

Konsequenz bei Z91:

> „it is possible to remove this singularity by putting **both ∂rV_θ/∂n and ∂f/∂n to zero** at the
> endwalls. As a result the endwall boundary condition […] for the potential function of the
> periodic flow is reduced to ∂Φ_n/∂n = 0."

Damit ist auch belegt, woher LA20s Randbedingung ∂Φⁿ/∂n̂ = 0 stammt — sie ist **Folge** dieser
Setzung, nicht unabhängig gewählt.

### 8.3 Korrektur an Ergebnis 5 — die Einschränkung ist kleiner als dort angenommen

In Ergebnis 5 hatte ich die Bedingung ∂rV̄_θ/∂n = 0 als Teil des Konstantarbeits-Problems geführt.
**Das ist zu trennen:**

- **∂rV̄_θ/∂n = 0 an der Wand** ist eine Bedingung an die **Steigung des Spannweitenprofils an
  Nabe und Kranz** — nicht an dessen Verlauf dazwischen. Ein über die Spannweite veränderliches
  rV̄_θ, das an beiden Wänden waagrecht ausläuft, erfüllt sie. **Spannweitig veränderliche Arbeit
  ist damit vereinbar.**
- **Freie Wirbelstärke** dagegen entsteht, sobald rV̄_θ an der Hinterkante über die Spannweite
  variiert, unabhängig von den Wandsteigungen. Das ist die eigentliche Modellgrenze aus
  Ergebnis 5.

> **Folge für den Entwicklungsanteil:** die Endwand-Bedingung ist **kein** Hindernis für
> spannweitig veränderliche Arbeit — sie schreibt nur vor, dass die Verteilung an Nabe und Kranz
> mit Nullsteigung ausläuft. Das ist eine milde Formvorgabe an die Parametrisierung in Phase 5,
> kein Ausschluss. Zu lösen bleibt allein die freie Wirbelstärke.

Das verkleinert den Entwicklungsanteil gegenüber der Einschätzung in Ergebnis 5 spürbar.

### 8.4 Praktische Mitnahme

1. **∂rV̄_θ/∂n = 0 und ∂f/∂n = 0 an beiden Wänden setzen** — Z91s Vorgehen, nicht nur der
   Sonderfall aus HT84. Grund ist die Unstetigkeit von ∂f/∂n, nicht die Modellphysik.
2. **Das Gibbs-Phänomen ist ein bekannter Fallstrick** dieser Verfahrensfamilie, wenn f über die
   Spannweite in einer Reihe entwickelt wird. Es begründet unabhängig, warum die polynomiale
   f-Glättung der Referenzimplementierung (Fallstrick 4.6) durch ein formerhaltendes Verfahren zu
   ersetzen ist — und warum spannweitige Reihenentwicklungen für f zu vermeiden sind.
3. Z91 verweist für Einzelheiten auf Referenz 16 (Zangenehs Cambridge-Dissertation, 1989) — die
   ist gesperrt und für uns nicht nutzbar (siehe `Literatur/README.md`). Falls die
   Singularitätsbehandlung im spannweitig veränderlichen Fall Probleme macht, ist das die Lücke.

---

## Offen — noch nicht abgeglichen

Dieser Abgleich ist **nicht abgeschlossen**. Erledigt sind die Punkte, die die
Vorzeichenkonventionen des periodischen Anteils und die Formulierung der mittleren Strömung
betreffen. Nicht bearbeitet:

1. ~~Z91 in krummlinigen Koordinaten~~ — **erledigt.** Mittlere Strömung (Ergebnis 6),
   periodischer Anteil und Mittelfläche (Ergebnis 7). Der Gleichungssatz ist abgeglichen.
2. ~~Blockage auf der rechten Seite~~ — **entschieden am 14.08.2026**, siehe 6.3 und
   `ORAKELABGLEICH.md`. B_f wird mitgeführt.
3. **Y91 Kapitel 3** als dritte unabhängige Darstellung — bisher nur als vorhanden vermerkt.
   Nach Ergebnis 6/7 nachrangig: der Gleichungssatz ist bereits zweifach abgesichert.
4. ~~Z91 zur Endwand-Singularität~~ — **erledigt, Ergebnis 8.**
5. **Kompressibilität.** Z91 ist kompressibel formuliert, wir rechnen inkompressibel. Beim
   Übernehmen von Z91-Gleichungen ist jeweils zu prüfen, welche Terme mit ρ = const entfallen.

Aufwandsschätzung für den Rest: die Gleichungen müssen überwiegend aus Faksimiles gelesen werden,
weil die OCR bei Vorzeichen und Indizes versagt. Das ist mehrere Stunden konzentrierte Arbeit über
etwa 60 Seiten Formelsatz, nicht ein Durchlauf.

---

## Zwischenstand für die Implementierung

Was jetzt schon festliegt und in Phase 2/3 einfließt:

| Punkt | Festlegung |
|---|---|
| Periodischer Anteil, rechte Seite | reelle Form nach **B90 Gl. (10a)/(11a)** |
| Mittlere Strömung | **Ψ-Formulierung** nach Z91/LA20, mit Blockage |
| 1/r-Vorzeichen | folgt aus der Wahl der abhängigen Variablen — Stokes bei Ψ, Laplace bei Φⁿ; getrennt herleiten, nie ineinander umrechnen |
| Faktor 2 in den Harmonischen | Folge der ±n-Zusammenfassung; B90 Gl. (3) ist die maßgebliche Definition |
| Konstantarbeit | Modellannahme aus dem Kelvin'schen Satz, kein Implementierungsdetail |
| Metrik | durchgängig **invers** nach LA20 Gl. (16)–(21); Z91 nie termweise mischen (Ergebnis 6.1) |
| β aus Z91 Gl. (47) | **enthält einen Satzfehler** — `r r_η` muss `r_ξ r_η` heißen (Ergebnis 6.2) |
| Wandbedingung | allgemeine Form HT84-II Gl. (22), als Stabilisierung im Löser (Ergebnis 4) |
| **Prüfpunkt Phase 2** | **B_f auf der rechten Seite der Ψ-Gleichung** — LA20 ja, Z91 nein. Vorläufig LA20 folgen, am Orakel über Massen- und Drallbilanz entscheiden (Ergebnis 6.3) |
