# Audit der verbleibenden Module der Referenzimplementierung

Gegenstand: `Referenz/Leguizamon2020_MATLAB/` (GPL-3.0). Gleichungsnummern (n) beziehen sich auf
Leguizamón & Avellan, *Energies* **13** (2020) 2020, Textauszug `Referenz/_leguizamon2020_text.txt`
(CC BY). Stand 13.08.2026.

**Zweck und Grenze dieses Dokuments.** Beschreibung von Verfahren, Konventionen und Fallstricken.
Kein Code, kein Pseudocode, keine Portiervorlage. Zeilenangaben sind Belegstellen für Aussagen.
Punkte, die nur aus dem Code hervorgehen und im Aufsatz keine Stütze haben, sind mit
**[nur im Code belegt]** markiert und müssen in der Clean-Room-Implementierung unabhängig aus
Borges 1990 Teil I bzw. Zangeneh 1991 hergeleitet werden.

Vorbemerkung zur Notation der Gitterablage. Die Metrikgrößen liegen in `nodes(ξ,η,k)`
(`buildMesh.m:91-92`): k = 1 r, 2 z, 3 ξ, 4 η, 5 α, 6 β, 7 γ, 8 J, 9 τ, 10 σ, 11–14 ∂r/∂ξ,
∂r/∂η, ∂z/∂ξ, ∂z/∂η, 15–18 ∂ξ/∂r, ∂ξ/∂z, ∂η/∂r, ∂η/∂z. Die Feldgrößen liegen in `vars(ξ,η,k)`
(`Design_Turbine_Francis.m:108-109`).

---

## 1. `calcVarGrad.m` und `calcVarLaplacian.m` — die Differentialoperatoren

### 1.1 Namensschlüssel und Aufrufordnung

`calcVarGrad.m:6-21` ist eine reine Umsetzungstabelle von Klartextnamen auf Spaltenindizes in
`vars`:

| Schlüssel | Variable | Index | ∂/∂ξ | ∂/∂η |
|---|---|---|---|---|
| `'Psi'` | Stromfunktion Ψ | 1 | 2 | 3 |
| `'rCu'` | r·C̄_θ | 4 | 5 | 6 |
| `'f'` | Umschlingungswinkel f | 7 | 8 | 9 |
| `'ln(1/Bf)'` | ln(1/B_f) | 13 | 14 | 15 |
| `'Phi'` | Φ_n (Harmonische n) | 29+n | — | — |
| `'this'` | das übergebene 2-D-Feld | 1 | — | — |

Bei `'Phi'` und `'this'` (Kennung −1) werden die Ableitungen **nicht** in `vars` abgelegt, sondern
als eigene nξ×nη×2-Matrix zurückgegeben (`calcVarGrad.m:24-26, 58-71`). Der Fall `'this'`
funktioniert nur, weil dann ein **zweidimensionales** Feld übergeben wird, dessen "Index 1" die
Werte selbst sind (Aufrufe `outputResults.m:73-76`). Der `otherwise`-Zweig setzt den Index auf 0
und führt damit in MATLAB zu einem harten Indexfehler — Schreibfehler im Schlüssel fallen also
laut auf, sind aber keine kontrollierte Prüfung.

`calcVarLaplacian.m:6-11` kennt **ausschließlich** `'rCu'`. Der Operator wird im gesamten
Programm nur einmal angewendet, in `initFields.m:90`, unmittelbar nach `calcVarGrad(...,'rCu')`.
Es besteht eine harte Reihenfolgeabhängigkeit: der Laplace-Operator liest nicht r·C̄_θ, sondern
die **bereits gespeicherten ersten Ableitungen** (Indizes 5 und 6). r·C̄_θ ist über die
Außeniteration konstant, daher genügt der einmalige Aufruf.

### 1.2 Differenzenformeln, Ordnung, nichtäquidistante Schritte

Innen (2 < i < n) wird die **Zweipunkt**-Zentraldifferenz über die ganze Spanne verwendet:
∂v/∂ξ ≈ (v_{i+1} − v_{i−1})/(ξ_{i+1} − ξ_{i−1}) (`calcVarGrad.m:31`, `:45`). Der Dateikopf und
der Aufsatz nennen das „second-order accurate". **Das gilt nur auf äquidistantem Gitter.** Auf
nichtäquidistantem Gitter ist die korrekte dreipunktige Formel zweiter Ordnung

  v′(x_i) ≈ −h₊/(h₋(h₋+h₊))·v_{i−1} + (h₊−h₋)/(h₋h₊)·v_i + h₋/(h₊(h₋+h₊))·v_{i+1},
  h₋ = x_i − x_{i−1}, h₊ = x_{i+1} − x_i,

und der Code lässt den v_i-Term weg. Der führende Fehler ist ½(h₊ − h₋)·v″, also **erste
Ordnung**, sobald h₊ ≠ h₋.

Am Rand (i = 1 bzw. i = n) wird eine einseitige Dreipunktformel benutzt
(`calcVarGrad.m:38-41, 52-55`). Diese ist algebraisch **exakt** die Ableitung der Lagrange-Parabel
durch die drei Knoten und damit auf beliebig ungleichmäßigem Gitter genuin zweiter Ordnung
(nachgeprüft: mit a = ξ_{i2} − ξ_i, b = ξ_{i3} − ξ_i ergibt sich −(a+b)/(ab)·v_i + b/(a(b−a))·v_{i2}
− a/(b(b−a))·v_{i3}; für a = h, b = 2h reduziert sich das auf (−3v_1 + 4v_2 − v_3)/(2h)). Am
Ausgang wird derselbe Ausdruck mit negativen a, b verwendet, was zulässig ist.

**Der Rand ist also genauer behandelt als das Innere.** Das ist die Umkehrung der Erwartung und
der zentrale Fallstrick dieses Moduls.

Ist das Gitter überhaupt ungleichmäßig? Getrennt zu beantworten:

- **η ist exakt äquidistant.** `buildMesh.m:63, 70` verteilt die Knoten jeder iso-ξ-Linie
  bogenlängengleich; `buildMesh.m:82-89` setzt Δη_j = mittlere physikalische Spannweitenschrittweite,
  die damit von j unabhängig ist. Alle η-Operatoren sind daher tatsächlich zweiter Ordnung.
- **ξ ist stückweise äquidistant mit Sprüngen genau an Vorder- und Hinterkante.**
  `francisMeridionalChannel.m` verteilt die Knoten in drei Zonen mit unterschiedlicher
  Sollschrittweite: Einlaufkanal mit 1,25·dx, Schaufelbereich mit dx, Auslaufkanal mit 1,40·dx
  (die drei `nVols…`-Blöcke). Zusätzlich läuft ein Greedy-Sampler über die feine Rohdiskretisierung,
  wodurch jede Schrittweite bis zu einen Rohschritt schwankt. `buildMesh.m:74-81` setzt
  Δξ_i = Mittelwert über die Spannweite der physikalischen Schrittweite, überträgt diese
  Ungleichmäßigkeit also direkt in ξ.

Folge: die innere ξ-Ableitung fällt auf erste Ordnung ab — und zwar bevorzugt an den Knoten der
Vorder- und Hinterkante, also genau dort, wo die Belastung ihre Knicke hat.

Einheiten: ξ und η tragen die **Einheit Meter** (kumulierte spannweiten- bzw.
stromabwärtsgemittelte physikalische Bogenlänge, `buildMesh.m:80, 88`). Es sind also
dimensionsbehaftete, bogenlängenartige Koordinaten, keine auf [0,1] normierten Rechenkoordinaten.
Erfreulicherweise ist der Operator aus Gl. (31) **skaleninvariant**: unter ξ → ξ/L gilt α → α/L²,
τ → τ/L, (1/r)∂ξ/∂r → (1/r)(∂ξ/∂r)/L und ∂/∂ξ → L·∂/∂ξ, sodass α ∂²/∂ξ² und µ̃ ∂/∂ξ unverändert
bleiben. Eine [0,1]-Normierung von ξ/η ist damit **zulässig**, solange α, β, γ, τ, σ konsistent
mit umgerechnet werden. Das ist ein brauchbarer Verifikationstest. Wo die Meterwahl dagegen sehr
wohl durchschlägt, ist die Belastungsvorgabe — siehe 3.2.

### 1.3 Der Laplace-Operator gegen Gleichung (31): Übereinstimmung

Der Aufsatz definiert (Textauszug Zeilen 633-651):

  ∇²(rC_θ) = α ∂²/∂ξ²(rC_θ) + 2β ∂²/∂ξ∂η(rC_θ) + γ ∂²/∂η²(rC_θ) + µ̃ ∂/∂ξ(rC_θ) + ν̃ ∂/∂η(rC_θ)  (31)
  µ̃ = (1/r)·∂ξ/∂r + τ   (32)
  ν̃ = (1/r)·∂η/∂r + σ   (33)

`calcVarLaplacian.m:58-60` setzt

  vars(23) = α·(∂²/∂ξ²) + 2β·(∂²/∂ξ∂η) + γ·(∂²/∂η²) + (τ + (∂ξ/∂r)/r)·(∂/∂ξ) + (σ + (∂η/∂r)/r)·(∂/∂η)

mit `nodes(5)=α`, `nodes(6)=β`, `nodes(7)=γ`, `nodes(9)=τ`, `nodes(10)=σ`, `nodes(15)=∂ξ/∂r`,
`nodes(17)=∂η/∂r`, `nodes(1)=r`.

**Ergebnis: strukturell und in den Vorzeichen identisch mit Gl. (31) samt (32)/(33).** Insbesondere
steht der 1/r-Term mit **positivem** Vorzeichen, wie in Gl. (32)/(33) gefordert.

Der Vorzeichenkontrast zur mittleren Strömung ist im Code ebenfalls sauber gehalten. Gl. (23)/(24)
(Textauszug Zeilen 530-551) lauten µ = α ∂ξ ln(1/B_f) + β ∂η ln(1/B_f) − (1/r)∂ξ/∂r + τ bzw.
ν = γ ∂η ln(1/B_f) + β ∂ξ ln(1/B_f) − (1/r)∂η/∂r + σ; `initIntegParams.m:33` und `:36` setzen genau
das, mit **Minuszeichen** vor dem 1/r-Term. Die periodischen Größen liegen getrennt in
`initFields.m:95-96` mit **Pluszeichen**. Die beiden Paare sind also **nicht** dieselben Größen,
sondern (mit den Bezeichnungen des Codes) µ = mu, ν = nu für den Stokes-Operator der mittleren
Strömung (`vars` 17/18) und µ̃ = mu′, ν̃ = nu′ für den gewöhnlichen Laplace-Operator der periodischen
Strömung (`vars` 21/22). Der Test der Aufgabenstellung ist damit **bestätigt, nicht widerlegt**.

Eine Redundanz mit Konsistenzrisiko: µ̃, ν̃ werden an **zwei** Stellen unabhängig gebildet, in
`initFields.m:95-96` (Ablage in `vars` 21/22, benutzt in `solvePeriodicFlowSys.m:85-103`) und
inline in `calcVarLaplacian.m:59-60`. Grund ist die Aufrufordnung — `calcVarLaplacian` läuft in
`initFields.m:90`, also **vor** Zeile 95. Wer nur eine Stelle ändert, erzeugt einen stillen
Widerspruch.

### 1.4 Wie die zweiten Ableitungen tatsächlich gebildet werden — der eigentliche Fallstrick

`calcVarLaplacian.m` bildet die zweiten Ableitungen **nicht** mit einem kompakten
Dreipunktstencil auf r·C̄_θ, sondern durch nochmalige Anwendung des Erstableitungsoperators auf
das schon gespeicherte Gradientenfeld:

- ∂²/∂ξ² = D_ξ(vars 5), also D_ξ(D_ξ rC̄_θ) (`:17`, `:24-27`)
- ∂²/∂η² = D_η(vars 6) (`:31`, `:38-41`)
- ∂²/∂ξ∂η = D_ξ(vars 6) (`:45`, `:52-55`)

Daraus folgt dreierlei:

1. **Der effektive Stencil ist doppelt so weit.** Auf äquidistantem Gitter ergibt die zweifach
   angewandte Zweipunkt-Zentraldifferenz (v_{i+2} − 2v_i + v_{i−2})/(2h)², nicht
   (v_{i+1} − 2v_i + v_{i−1})/h². Der Abschneidefehler ist viermal so groß, das Verfahren ist
   deutlich glättender, und der Kern des Operators enthält die gitterwechselnde Mode: gerade und
   ungerade Knotenfamilien sind entkoppelt. Krümmungen von r·C̄_θ auf der Skala eines Gitterschritts
   — genau die, die eine Dreisegmentbelastung an ihren Knicken erzeugt — werden systematisch
   unterschätzt. Es gibt keine explizite Glättung im Code; diese implizite ist die einzige, aber
   sie ist wirksam.
2. **Der Mischterm ist unsymmetrisch.** Es wird nur D_ξ(∂/∂η) gebildet, nicht der Mittelwert mit
   D_η(∂/∂ξ). Auf ungleichmäßigem ξ-Gitter sind die beiden nicht gleich.
3. **Zwischen Gradient und Laplace-Operator wird das Gradientenfeld verstümmelt.**
   `initFields.m:89` setzt nach dem Gradientenaufruf `vars(1:LE,:,5) = 0` und
   `vars(TE:end,:,5) = 0`, also ∂(rC̄_θ)/∂ξ ≡ 0 außerhalb des Schaufelbereichs **und an den Knoten
   der Vorder- und Hinterkante selbst**. Erst danach läuft `calcVarLaplacian` (`:90`) und
   differenziert dieses künstlich abgeschnittene Feld. Die daraus entstehende Spitze in
   ∂²(rC̄_θ)/∂ξ² wird anschließend nur **teilweise** wieder weggeräumt: `initFields.m:91` nullt
   `vars(...,23)` für 1:LE−1 und TE+1:nξ, **nicht** an den Knoten LE und TE. Diese beiden Knoten
   behalten einen einseitig verfälschten Wert, der über die rechte Seite in
   `solvePeriodicFlowSys.m:106-108` in die periodische Lösung eingeht.
   Zusätzlich asymmetrisch: `vars(...,6)` (∂/∂η) wird **nicht** genullt, der 2β-Term ist an der
   Vorder- und Hinterkante also stetig, der α-Term nicht.
4. **Es gibt zwei nicht identische Darstellungen der Belastung.** Analytisch existiert λ als NURBS
   (Punkt 2), physikalisch verwendet werden aber ausschließlich die Finite-Differenzen-Ableitungen
   der aufsummierten Größe r·C̄_θ (`vars` 5/6). Diese sind wegen des bucketweisen Integrals und der
   Zweipunktdifferenz nicht gleich λ. Wer λ analytisch in die Gleichungen einsetzt, erhält ein
   anderes — vermutlich besseres — Ergebnis und reproduziert die Referenz nicht.

Weitere stille Randbedingungen: die Nullung von `vars(...,5)` an den Knoten LE und TE erzwingt
**verschwindende Belastung genau an der Vorderkante und an der Hinterkante** — also stoßfreie
Zuströmung und Kutta-Bedingung, per Zuweisung statt per Randbedingung. **[nur im Code belegt]**
Bei der vorgegebenen NURBS-Belastung ist λ(0) = λ(1) = 0 ohnehin erfüllt, die Nullung ist dort
redundant; sie greift aber sofort, sobald man in Phase 4/5 eine Belastung mit endlichem Wert an
der Vorderkante zulassen will.

---

## 2. `calcNURBS.m` — Kurvenauswertung und Interpretierbarkeit der Kontrollpunkte

### 2.1 Verfahren, Ordnung, Knoten, Gewichte

`calcNURBS.m` ist eine leicht geänderte Fassung eines Datei-Austausch-Skripts (Kopfkommentar
`:1-3`) und wertet eine rationale B-Spline-Kurve über den Cox-de-Boor-Rekursionsformalismus aus:
Nullgrad-Indikatorfunktionen (`:9-18`), Rekursion auf Grad k−1 (`:19-35`), rationale Gewichtung
R_i = w_i N_{i,k} / Σ_j w_j N_{j,k} (`:38-46`), Auswertung als B(u) = Σ_i P_i R_i(u) (`:48-54`).

Beide Aufrufer verwenden identische Struktur (`calcBladeLoading.m:14-18`,
`calcBladeThickness.m:14-18`): fünf Kontrollpunkte (n = 4), Ordnung k = 3 (also **quadratisch**,
Grad 2), geklemmter Knotenvektor t = [0 0 0 0.25 0.75 1 1 1] (Länge n+k+1 = 8, korrekt), Parameter
u = linspace(0, 1, merReso) mit merReso = ceil(√(nξ_Schaufel))·4000.

Gewichte: **w = [1 10 10 10 1]** für die Belastung, **w = [1 1,2 1 1 1]** für die Dicke.
Der Kommentar in beiden Dateien („determines how close to the control point the curve passes")
ist irreführend.

### 2.2 Was die Gewichtung [1 10 10 10 1] wirklich tut

Bei quadratischem Grad und diesem Knotenvektor sind pro Spanne höchstens drei Basisfunktionen von
Null verschieden:

- u ∈ [0; 0,25): N₁, N₂, N₃ — Gewichte 1, 10, 10
- u ∈ [0,25; 0,75): N₂, N₃, N₄ — Gewichte 10, 10, 10
- u ∈ [0,75; 1]: N₃, N₄, N₅ — Gewichte 10, 10, 1

**Auf der mittleren Spanne kürzen sich die Gewichte identisch heraus** (alle drei aktiven
Basisfunktionen tragen 10), R_i = N_i. Dort ist die Kurve ein gewöhnlicher, nichtrationaler
quadratischer B-Spline. Die Gewichtung wirkt ausschließlich in den beiden Randspannen, und dort
nicht als Anziehung eines inneren Kontrollpunkts, sondern als **Entwertung der beiden
Endkontrollpunkte**: die Kurve verlässt P₁ (und erreicht P₅) sehr viel abrupter als im
nichtrationalen Fall.

Numerische Nachrechnung mit den Vorgabewerten aus `Design_Turbine_Francis.m:35-45` (unabhängig
nachgerechnet, nur zur Charakterisierung des Verhaltens):

| Größe | Maximum der Kurve | Maximum der Kontrollpunkte | Verhältnis |
|---|---|---|---|
| Belastung Nabe | 0,736 | 0,750 | 98 % |
| Belastung Kranz | 1,387 | 1,500 | **92 %** |
| Dicke Nabe | 0,0874 | 0,1040 | **84 %** |
| Dicke Kranz | 0,0806 | 0,0960 | **84 %** |

Und der geringste Abstand der Kurve zu den inneren Kontrollpunkten in der (m̂, Wert)-Ebene:
Belastung Kranz zu P₃ (m̂ = 0,55; λ = 1,50) beträgt 0,176 — der vorgegebene Belastungsgipfel wird
weder in der Höhe noch an der vorgesehenen Meridianstelle erreicht. Der Wechsel von w = [1 10 10 10 1]
auf w = [1 1 1 1 1] verschiebt das Maximum von 0,736 auf 0,734 (also gar nichts), verändert aber
den Wert bei m̂ = 0,02 von 0,526 auf 0,340 — die Gewichtung steuert die **Steilheit an der
Vorder- und Hinterkante**, nichts weiter.

**Antwort auf die Frage der Aufgabenstellung: Nein.** Die Kurven gehen **nicht** näherungsweise
durch die inneren Kontrollpunkte, und die Gewichtung [1 10 10 10 1] bewirkt das auch nicht. Bei
einem quadratischen B-Spline liegt der Kurvenpunkt an einem einfachen Innenknoten auf der
Verbindungsstrecke zweier benachbarter Kontrollpunkte, die Kurve bleibt strikt in der konvexen
Hülle des Kontrollpolygons. Für Phase 5 heißt das: **die Kontrollpunktwerte sind keine physikalisch
ablesbaren Belastungs- oder Dickenwerte, sondern Formhebel mit systematischem Offset.**

Empfehlung für die eigene Fassung, damit die Parameter physikalisch interpretierbar bleiben:
entweder auf eine interpolierende Darstellung wechseln (kubischer Spline mit vorgegebenen
Endsteigungen, monotoniegesichert), oder die Kontrollpunkte in einem Vorschritt so lösen, dass die
Kurve die gewünschten (m̂, λ)-Paare **trifft**. Die Dreisegmentparametrisierung mit Steigungen an
Vorder- und Hinterkante aus dem Fahrplan ist dafür der geeignetere Ansatz als ein
Kontrollpunkt-NURBS.

### 2.3 Stille Fehlerquellen in der Auswertung

- Die Nullgrad-Indikatoren verwenden **strikte** Ungleichungen `u > t(j) && u < t(j+1)`
  (`calcNURBS.m:13`). Fällt ein Parameterwert **exakt** auf einen Knoten, sind alle
  Basisfunktionen Null, der rationale Nenner (`:39-42`) wird Null und die Kurve wird NaN.
  Bei u = 0 und u = 1 tritt das immer ein; die Zeilen `:57-58` („to get continous curve")
  überschreiben deshalb den ersten und letzten Punkt mit P₁ bzw. P₅ — sie **reparieren einen
  NaN**, sie fügen nicht bloß Endpunkte hinzu.
  Bei den Innenknoten 0,25 und 0,75 wird es nur deshalb nicht kritisch, weil merReso stets ein
  Vielfaches von 4000 ist und (merReso − 1) mod 4 = 3 gilt, u also nie exakt auf 0,25 oder 0,75
  fällt. Eigene Nachrechnung mit einer Auflösung, bei der (N−1) durch 4 teilbar ist, liefert
  sofort vier NaN-Einträge mitten in der Kurve. **Reiner Zufall der Auflösungsformel** —
  eine geänderte Auflösung sprengt das still.
- Die Kurve ist **parametrisch in beiden Koordinaten**: die Abszisse m̂(u) ist selbst eine
  B-Spline-Funktion. Der Kontrollpunkt (m̂ = 0,55; λ = 1,50) legt also nicht fest, dass λ bei
  m̂ = 0,55 seinen Wert hat. Deshalb resampeln beide Aufrufer anschließend auf ein **gleichmäßiges
  m̂-Gitter** (`calcBladeLoading.m:23-29`, `calcBladeThickness.m:23-29`). Das setzt
  Monotonie von m̂(u) voraus; sie ist für die gelieferten Kontrollpunkte gegeben, aber nirgends
  geprüft. Nichtmonotone m̂-Kontrollpunkte liefern eine Faltung und damit stillen Unsinn oder einen
  `interp1`-Abbruch.
- Der Implementierungsaufwand ist O(n·k·|u|) mit |u| ≈ 24 000 bei reso = 5. Diese groteske
  Auflösung ist kein Zufall, sondern Voraussetzung für die bucketweise Integration in Punkt 3.

---

## 3. `calcBladeThickness.m` (und, zum Vergleich, `calcBladeLoading.m`) — Dicke und Belastung

### 3.1 Parametrisierung

Eingabe ist eine 4×5-Matrix (`Design_Turbine_Francis.m:41-48`): Zeile 1/2 normierte
Meridiankoordinate und relative Dicke an der **Nabe**, Zeile 3/4 dasselbe am **Kranz**. Es gibt
also genau zwei Spannweitenstationen und je fünf Kontrollpunkte. Kein Mittelschnitt-Freiheitsgrad.

`calcBladeThickness.m` unterscheidet sich von `calcBladeLoading.m` in **zwei** Punkten: dem
Gewichtsvektor ([1 1,2 1 1 1] statt [1 10 10 10 1], `:17`) und dem **Fehlen der Normierung**. Die
Belastung wird in `calcBladeLoading.m:35-36` so skaliert, dass ∫₀¹ λ dm̂ = 1 gilt; bei der Dicke
gibt es nichts Entsprechendes. Beide Module legen zusätzlich in Zeile 3 der Ausgabe die
Trapezgewichte Δm̂ ab (`:31-33`), nämlich [h/2, h, …, h, h/2] — also exakt die Trapezregel, deren
Summe 1 ergibt.

### 3.2 Normierung der Dicke — die entscheidende Konvention

Die Kommentare im Hauptprogramm (`Design_Turbine_Francis.m:42, 45`) sagen: „normalized by the mean
meridional projection of the blade chord". Der Code präzisiert das erheblich
(`initFields.m:22-29, 49`):

- `bladeSpanHub` und `bladeSpanShr` (`:22-25`) sind die **physikalischen Bogenlängen** der
  Nabenkontur bzw. Kranzkontur zwischen Vorder- und Hinterkante in der (r,z)-Ebene — also die
  Meridianprojektion der Schaufelsehne an Nabe und Kranz, nicht die räumliche Sehne.
- `meanSpan` (`:26`) ist deren arithmetisches Mittel.
- Auf `merLength` (`:27-28`) folgt eine Skalierung, die sich vollständig heraushebt: da
  `nodes(ξ,η,3)` per Konstruktion **spannweitenunabhängig** ist (`buildMesh.m:80` schreibt
  denselben Skalar in alle η), ist `merLength` ein konstanter Zeilenvektor, `mean(merLength)`
  gleich diesem Wert, und `merLength·scaleFact ≡ meanSpan` für **jede** Spannweitenstation.

Damit gilt exakt: **t_n(m̂, η) = ε(m̂, η) · ½·(L_m,Nabe + L_m,Kranz)** mit einer einzigen skalaren
Bezugslänge für die gesamte Schaufel. Die am Kranz vorgegebene „relative Dicke" bezieht sich also
**nicht** auf die Kranzsehne, sondern auf den Mittelwert beider Sehnen. **[nur im Code belegt]**
Bei einem Francis-Laufrad, dessen Nabensehne über `Ci = Ce·(1 + 0,06/n_q)` (`francisMeridionalChannel.m`)
merklich länger als die Kranzsehne ist, liegen dazwischen mehrere Prozent Dicke.

Zweite Konsequenz derselben Beobachtung: `merInterv` (`initFields.m:19, 29`) ist
(ξ − ξ_VK)/(ξ_HK − ξ_VK), also eine **ξ-normierte** Meridiankoordinate, die für alle
Spannweitenstationen **identisch** ist. Sie ist damit nicht die normierte physikalische Bogenlänge
entlang der jeweiligen Stromlinie. Die an Nabe und Kranz vorgegebenen Verteilungen werden also
gegen eine spannweitengemittelte Abszisse abgetragen — bei stark verschiedenen Nabe- und
Kranzsehnen entsteht so eine spannweitige Schräglage der Belastung, die man nicht vorgegeben hat.
**[nur im Code belegt]**

Verwendung der Dicke danach: `initFields.m:52` legt t_n mit `max(thNrm, 0)` ab (stille
Abschneidung; bei den gelieferten Kontrollpunkten unwirksam, da die konvexe Hülle nichtnegativ
ist). `initIntegParams.m:15` bildet daraus die Tangentialdicke nach Gl. (25),
t_θ = t_n·√(1 + r²(α f_ξ² + γ f_η² + 2β f_ξ f_η)), `:18` den Blockagefaktor
B_f = 1 − t_θ·B/(2πr), und `:19` bricht **hart** ab, wenn B_f irgendwo unter 0,20 fällt
(„Too high a blade blockage!"). Der Grenzwert 0,20 ist eine reine Codekonvention. **[nur im Code belegt]**

### 3.3 Spannweiteninterpolation

`initFields.m:44-45`: **linear** in `spanCoords(η)` zwischen dem Nabenprofil und dem Kranzprofil,
für Belastung und Dicke gleichermaßen. `spanCoords` (`:31-32`) ist der über ξ gemittelte Wert von
η/η_max; da η äquidistant und η_max ξ-unabhängig ist, ergibt das exakt (j−1)/(nη−1), also linear
im Knotenindex. Es gibt keine Glättung, keine Krümmungsvorgabe, keine Mittelschnittstation.

Bei der Belastung wird die **normierte** Kurve interpoliert. Da beide Randprofile das Integral 1
haben, hat auch jede Interpolierte das Integral 1 — und daraus folgt zwingend

  Δ(r·C̄_θ) = r·C̄_θ,Eintritt = E_t/ω = g·H/ω  an **jeder** Spannweitenstation.

Das ist der Ort, an dem die im Fahrplan (Punkt 6) genannten drei Einschränkungen der
Referenzfassung technisch entstehen: `initFields.m:11` setzt r·C̄_θ am Austritt auf null
(drallfrei), `calcBladeLoading.m:36` erzwingt konstante Arbeit über die Spannweite, und die
Nullung von ∂(rC̄_θ)/∂ξ an der Vorderkante erzwingt Stoßfreiheit. **Die absolute Höhe der
Belastungskontrollpunkte ist damit bedeutungslos** — nachgerechnet: das Integral der Rohkurve ist
0,647 an der Nabe und 0,996 am Kranz, die Normierung skaliert sie um 1,546 bzw. 1,004, und aus dem
vorgegebenen Verhältnis der Spitzenwerte 1,50/0,75 = 2,0 wird 1,393/1,138 = 1,22. Nur die **Form**
überlebt.

Für unseren Fahrplan ist das die gute Nachricht in der Sache und die schlechte in der Methode: die
Euler-Konsistenz aus dem Fahrplan (∫ ∂(rc_u)/∂m dm = g·H_th/ω) ist in der Referenz **per
Konstruktion** erfüllt und deshalb nirgends geprüft. Sobald wir spannweitig veränderliche Arbeit
zulassen, fällt diese Garantie weg und die Assertion wird zwingend.

### 3.4 Integration der Belastung zu r·C̄_θ

`initFields.m:46-51`: für jedes Gitterintervall in ξ wird eine **halboffene Maske**
(m̂_{i−1} < m̂ ≤ m̂_i) über die NURBS-Stützstellen gelegt und Σ λ·Δm̂ über die getroffenen
Stützstellen gebildet; r·C̄_θ wird kumulativ von r·C̄_θ,Eintritt abwärts aufgebaut, mit
`max(…, 0)` als stiller Untergrenze.

Bemerkenswert:

- Es ist kein Quadraturverfahren, sondern **Abzählen von Stützstellen**. Daher die extrem hohe
  Auflösung merReso ≈ 24 000: bei rund 30 Schaufelknoten fallen etwa 800 Stützstellen in jede
  Zelle. Die Belegung schwankt um ±1 Stützstelle, was ein Rauschen von etwa 0,1 % auf der
  zellweisen Belastung erzeugt — die Rauschgrenze des Verfahrens. Eine eigene Implementierung
  sollte statt dessen die kumulative Verteilung ∫₀^m̂ λ dm̂ analytisch oder per Spline auswerten.
- Die Stützstelle bei m̂ = 0 wird von **keiner** Maske erfasst (die erste Maske beginnt bei
  m̂ > 0). Ihr Trapezgewicht h/2 fällt also aus dem Integral heraus. Solange λ(0) = 0 ist,
  bleibt Δ(rC̄_θ) exakt gleich r·C̄_θ,Eintritt. Bei einer Belastung mit endlichem Wert an der
  Vorderkante verliert das Integral still λ(0)·h/2 und die Euler-Bilanz stimmt nicht mehr.
- `max(…, 0)` verhindert negativen Drall — und maskiert damit zugleich jeden Überschuss.
  Läuft r·C̄_θ vorzeitig auf Null, bleibt es dort, ohne Meldung.

---

## 4. `initPsi.m` und `nonLinspace.m`

### 4.1 `initPsi.m` — mehr als eine Startlösung

Das Modul setzt Ψ = 0 an der Nabe und Ψ = Q/(2π) am Kranz und dazwischen **linear in η**, für alle
ξ gleich (`initPsi.m:5-10`). Aufgerufen wird es nur in der ersten Außeniteration
(`computeMeanFlowSol.m:7-9`).

Der wichtige Punkt: `solveMeanFlowSys.m` löst nur über η = 2…nη−1 und schreibt das Ergebnis nach
`vars(:, 2:end−1, 1)` (`:19-20`, `:110`). **Die Werte an Nabe und Kranz werden nie wieder
angetastet.** `initPsi.m` setzt also nicht nur einen Startwert, sondern die **permanenten
Dirichlet-Randbedingungen** der mittleren Strömung — und damit den Durchsatz. Ψ_Kranz − Ψ_Nabe =
Q/(2π) folgt aus Ψ = (1/2π)∫ 2πrC_m ds, mit dem üblichen 2π-freien Ψ. Wer dieses Modul als
„Startschätzung, kann man auch anders machen" behandelt, verliert die Massenbilanz.

Der Kommentar „Assuming constant radial velocity at inlet" (`:6`) trifft nur den Endwert Q/(2π),
nicht die lineare Verteilung dazwischen: Ψ linear in der bogenlängenartigen Koordinate η bedeutet
r·B_f·C_m = const, also C_m ∝ 1/r, nicht C_m = const. Für den inneren Bereich ist das
unschädlich (wird überschrieben), es ist aber eine irreführende Beschriftung.

Zwei Nebenbeobachtungen mit praktischer Wirkung:

- Die Einlass- und Auslassbedingung der mittleren Strömung ist nicht Ψ, sondern eine
  Geschwindigkeitsbedingung: uniformes radiales C_m am Eintritt und uniformes axiales C_z am
  Austritt (`solveMeanFlowSys.m:8-9, 22-56`), jeweils mit r·B_f multipliziert. Der Übergang
  zwischen den Dirichlet-Rändern (Nabe/Kranz) und diesen Neumann-artigen Rändern ist der Grund
  für die vielen Sonderfälle in dem Modul.
- Das lineare Gleichungssystem wird mit **höchstens 10** BiCGStab-Schritten gelöst
  (`solveMeanFlowSys.m:109`, ebenso `solvePeriodicFlowSys.m:119`). Es ist also ein bewusst
  ungenauer Löserschritt innerhalb der Außeniteration, kein austoleriertes Lösen. Eine eigene
  Fassung, die exakt löst, hat ein **anderes Konvergenzverhalten** der Außeniteration; die
  Unterrelaxation der Referenz ist auf den ungenauen Schritt abgestimmt. **[nur im Code belegt]**

### 4.2 `nonLinspace.m` — Fremdcode, minimal genutzt

Ein Datei-Austausch-Skript (Kopf `:1-3`) mit vier Verteilungstypen: `exp10` (Verdichtung am
Anfang, Härte über die fest verdrahtete Konstante `exponentialliness = 20`, `:47`), `cos`
(Verdichtung an beiden Enden), `cosVar` (wie `cos`, aber mit abgeschnittenen Enden über
`sc = 6`, `:56-57`), `log10` (Verdichtung am Ende, `loginess = 1.5`, `:63`).

Genutzt wird **nur** `exp10`, und nur an zwei Stellen (`francisMeridionalChannel.m:43-44`) zur
Erzeugung der **hochauflösenden Rohkontur** von Nabe und Kranz, dort noch mit zusätzlichen
Exponenten 1,2 bzw. 1,0 und einer Handkorrektur des zweiten Punktes. Die Rohverteilung wird
anschließend vollständig durch die zonenweise gleichabständige Neuverteilung in
`francisMeridionalChannel.m` ersetzt — `nonLinspace` bestimmt also nur, wo die Rohkontur genau
aufgelöst ist, **nicht** die Rechengitterverteilung. `cos`, `cosVar` und `log10` sind toter Code;
`cosVar` ist gegenüber der Originalquelle hinzugefügt.

Fallstrick: bei einem nicht erkannten `spacetype` fällt die Funktion durch alle Zweige und gibt
eine **nicht zugewiesene** Ausgabevariable zurück (Laufzeitfehler in MATLAB, kein kontrollierter
Abbruch). Und `exponentialliness = 20` sowie die Exponenten 1,2/1,0 sind unbegründete
Abstimmungswerte. **[nur im Code belegt]**

---

## 5. `outputResults.m` ab „Geometry Output" (`:366`) — die Nahtstelle zur `.rtzt`-Kette

### 5.1 Dateiformat

Reiner Text, eine Zeile je Punkt, vier Leerzeichen-getrennte Felder plus Zeilenumbruch
(`outputResults.m:367`, Formatzeichenkette z. B. `:424`):

  `<KurvenID> <PunktID> X Y Z`

X, Y, Z in **Metern** mit `%15.14f`, also 14 Dezimalstellen. Kein Kopfsatz, keine Einheitenangabe,
keine Leerzeile zwischen Kurven. Das ist das Eingabeformat für den Import von 3D-Kurven in ANSYS
DesignModeler (Gruppe/Punkt/X/Y/Z); die Längeneinheit wird dort separat gesetzt. Die Feldbreite 15
bei 14 Dezimalen reicht nur für Werte < 10 — für Laufräder im Meterbereich unkritisch, aber keine
robuste Formatwahl.

Alle Dateien werden im Unterverzeichnis `output` abgelegt (`:380`, `:580`), mit dem Namenspräfix
`Francis_nq_<n_q>_P_<Leistung>[MW|kW]` (`:392-395`).

### 5.2 Geometrische Entitäten

Je Entität werden **zwei** Sorten Dateien geschrieben: eine vollständige `…_<Entität>.txt` und
eine Folge geteilter `…_<Entität>_part<p>.txt` (Erläuterung `:368-378`).

| Entität | Aufbau | Belegstelle |
|---|---|---|
| `blade` | je Spannweitenstation **eine geschlossene Profilkurve**: Druckseite von HK nach VK, dann Saugseite von VK nach HK | `:397-448` |
| `blade_LE` | **eine** Kurve durch die Vorderkantenpunkte aller Spannweitenstationen | `:401, 427` |
| `hub`, `shroud` | je ξ-Station ein θ-Bogen über eine Schaufelteilung | `:450-494` |
| `periodic_1`, `periodic_2` | je ξ-Station eine Spannweitenkurve bei f ∓ halber Teilung | `:496-536` |
| `inlet`, `outlet` | je Spannweitenstation ein θ-Bogen am ersten bzw. letzten ξ-Knoten | `:538-578` |

Die `hub`/`shroud`-Strukturen aus `:233-256` gehen **nicht** in den Export; sie dienen nur der
Darstellung. Der Export verwendet direkt `nodes` und deckt damit den ganzen Kanal einschließlich
Einlauf- und Auslaufstrecke ab.

### 5.3 Vorder- und Hinterkante

**Vorderkante: scharf, ein einziger Punkt.** Die Kurve läuft mit xiId = nξ_Bl … 1 auf der
Druckseite bis zur VK (`:412-413`) und mit xiId = 2 … nξ_Bl auf der Saugseite zurück (`:431`) —
der VK-Knoten wird also genau einmal geschrieben und von beiden Seiten geteilt. Das ist
konsistent damit, dass die Dicke an m̂ = 0 durch den ersten Kontrollpunkt auf 0 gesetzt wird. Es
gibt **keinen Nasenradius**; das ist die im Aufsatz genannte Konsequenz der unendlich dünnen
Schaufel und der Grund, weshalb dort kein Staupunkt auftritt.

**Hinterkante: stumpf, mit Vorverlegung der Druckseite** (`:305-317`). Berechnet wird
dm = t_n(HK)·cos(90° − β(HK−1)) = t_n·sin β, also die Meridianprojektion der Dicke an der
Hinterkante, und dm mit dem physikalischen Abstand Δs der letzten beiden ξ-Stationen verglichen.
Ist dm < Δs überall, wird der druckseitige HK-Knoten um den Bruchteil dm/Δs stromaufwärts
verschoben, durch **lineare Interpolation von r, z und f** zwischen den letzten beiden Stationen
(`:310-313`). Ergebnis: eine annähernd normal stehende, stumpfe Hinterkante mit zwei getrennten
Punkten. Andernfalls **harter Abbruch** mit `error('Trailing edge is thicker than meridional
dXi …')` (`:315`) — und zwar erst am Ende, nach der vollständigen Iteration. Bei dicker Hinterkante,
grobem ξ-Gitter oder großem β kostet das den ganzen Durchlauf. **[nur im Code belegt]**

**Dickenaufbau:** `:319-324` legt die Dicke rein **tangential** auf, symmetrisch um die
Mittelfläche, bei unverändertem (r, z): θ_DS = f − ½·t_θ/r, θ_SS = f + ½·t_θ/r. Das ist die
konsistente Umkehrung von Gl. (25) — t_θ ist gerade die auf reine θ-Richtung umgerechnete
Normaldicke. **Für unsere `.rtzt`-Kette ist das die entscheidende gute Nachricht:** Druck- und
Saugseite liegen auf **demselben (r, z)-Gitter** und unterscheiden sich nur in θ. Genau diese
Struktur hat `.rtzt`. Die natürliche Schnittstelle ist deshalb nicht das exportierte
x,y,z-Punktnetz, sondern das Tripel (Mittelflächen-f, t_θ, Gitter) — also `meanVars(…,7)`,
`meanVars(…,11)` und `nodes(…,1:2)`.

**Überstand an Nabe und Kranz:** an η = 1 und η = nη wird der Schaufelschnitt um **25 % einer
η-Zelle nach außen extrapoliert** (`:414-420, 432-438`), damit der Boolesche Schnitt in
DesignModeler zuverlässig greift. Die exportierte Schaufel ragt also absichtlich aus dem Kanal
heraus und muss getrimmt werden. Extrapoliert wird linear in **x, y, z**, also entlang einer
Sekante — dabei sinkt r geringfügig. Für unsere Kette ist dieser Überstand ein zu entfernender
Fremdkörper. **[nur im Code belegt]**

### 5.4 Ausdünnung `downSamp`

`:383-387`: `downSamp = 2`, falls nη > 33, sonst 1. Mit nη = 2^reso + 1 heißt das: reso = 5 → nη = 33
→ keine Ausdünnung; reso = 6 → nη = 65 → **jeder zweite Knoten in beiden Richtungen** wird
verworfen (der Schaufel-Export ausdünnt sowohl über η, `:404`, als auch über ξ, `:411`). Der
Export gewinnt durch eine Netzverfeinerung über reso = 5 hinaus also **keine** Auflösung. Es gibt
keinen Nutzerschalter dafür.

Nebenwirkung mit Zahnfleisch: bei `downSamp = 2` läuft der Schaufel-ξ-Index über 1, 3, 5, …, und
der Vorderkantenpunkt (xi = nξ_Bl) wird nur getroffen, wenn nξ_Bl **ungerade** ist. Andernfalls
fehlt der VK-Punkt vollständig — die Profilkurve klappt an der Nase auf, und die Datei
`_blade_LE.txt` bleibt für diese Station leer. Es geht nur deshalb gut, weil
`francisMeridionalChannel.m` die Zahl der Schaufelvolumina als 2^(reso−2)·round(…) bildet, also
gerade, womit nξ_Bl = gerade + 1 ungerade ist. Wieder eine Kopplung durch Glück, nicht durch
Prüfung.

### 5.5 Koordinatentransformation beim Export — z-Spiegelung und Verschiebung

`:388-389` und `:398-399`:

  z_Export = − z_intern + z_Shf,  z_Shf = ½·z(ξ=1, η=nη)

z_Shf ist die halbe axiale Koordinate des Kranzpunktes an der Eintrittsstation, also die
Mittelhöhe des Leitapparats (dieselbe Referenz wie `zRef` in der Druckberechnung, `:70`). Intern
wächst z stromabwärts (nach unten), im Export wächst z nach oben, mit z = 0 auf Leitapparat-Mitte.
Die Zuweisung geschieht **in place** in `nodes(:,:,2)` und in `blade.zPre/zSuc`; da der
Geometrieteil das Letzte im Modul ist und MATLAB Werte kopiert, bleibt es lokal — aber eine eigene
Implementierung muss die Spiegelung **genau einmal** anwenden. `:462-529` liest `nodes(…,2)` nach
Zeile 389, also schon im Exportsystem.

**Der Fallstrick:** gespiegelt wird ausschließlich z. θ (und damit x = r cos θ, y = r sin θ) bleibt
unverändert. Die Abbildung (x, y, z) → (x, y, −z + c) hat die Determinante **−1**, ist also eine
Spiegelung, keine Drehung. Die exportierte Schaufel hat damit die **entgegengesetzte Händigkeit**
zur intern berechneten Lösung; das exportierte Laufrad dreht im Verhältnis zur intern verwendeten
Winkelgeschwindigkeit ω in die andere Richtung. Ob das beabsichtigt ist (die interne
f-Konvention ist negativ und stromabwärts fallend, `initFields.m:74, 83`, sodass die Spiegelung
möglicherweise erst das rechtsdrehende Laufrad erzeugt), lässt sich **aus dem Code allein nicht
entscheiden**. Für die `.rtzt`-Kette ist das die kritischste Nahtstelle: das Vorzeichen von ω zur
exportierten Geometrie muss gegen die veröffentlichten Abbildungen geprüft und anschließend fest
dokumentiert werden. **[nur im Code belegt]**

### 5.6 Umfangslage der Nicht-Schaufel-Flächen

`dTh = π/n_B` ist die **halbe** Schaufelteilung (`:381`). Die θ-Lage aller axialsymmetrischen
Entitäten wird nicht auf θ = const gesetzt, sondern folgt dem Umschlingungswinkel:
`deg2rad(outVars(max(LE, min(ξ, HK)), η, 9)) ± dTh` (`:462-464, 486, 508, 529, 549, 570`). Der
Index ist also auf den Schaufelbereich **geklemmt** — stromaufwärts wird der VK-Wert von f
festgehalten, stromabwärts der HK-Wert. Die periodischen Flächen sind damit **keine
θ-Konstantflächen**, sondern folgen im Schaufelbereich der Mittelfläche und setzen davor und
danach mit konstantem θ fort. `periodic_1` liegt bei f − dTh, `periodic_2` bei f + dTh, die beiden
gehen also durch Drehung um genau 2π/n_B ineinander über — die Periodizität ist gewahrt. Die
Schaufel liegt (näherungsweise) mittig zwischen ihnen. **[nur im Code belegt]**

`numThVals = 2·⌈dTh in Grad⌉ − 1` (`:382`) — bei n_B = 13 also 27 Punkte je Bogen, ungefähr einer
je Grad, stets **ungerade**, damit der Mittelpunkt exakt auf θ = f liegt. Ausnahme: auf dem
schlanken Nabenzylinder stromabwärts des Laufrads (Knoten mit r = r_min) wird die θ-Auflösung auf
⌈dTh in Grad⌉ = 14 Punkte reduziert (`:461-465`). Damit stehen in **einer** Datei Kurven mit
**unterschiedlicher Punktzahl** — DesignModeler verkraftet das, weil jede Gruppe eine eigenständige
Kurve ist, ein Leser, der eine rechteckige Tabelle erwartet, nicht. Das ist beim Bau des
`.rtzt`-Konverters zu beachten.

Kleinigkeit: die θ-Werte werden in `outVars(…,9)` als **Grad** abgelegt (`:31`) und beim Export mit
`deg2rad` zurückgewandelt — reine Redundanz, aber eine Konvertierung, bei der man sich vertun kann.

### 5.7 Die 2000-Zeilen-Grenze von DesignModeler

`maxLine = 2000` (`:390`) ist die von DesignModeler beim Kurvenimport zugelassene Zeilenzahl je
Datei. Daraus folgt die Zahl der Kurven je Teildatei:

- Schaufel: ⌊2000 / ⌈(2·nξ_Bl − 1)/downSamp⌉⌋ Spannweitenkurven je Datei (`:400`)
- Nabe, Kranz, Ein-, Austritt: ⌊2000 / numThVals⌋ Bögen je Datei (`:451, 476, 539, 560`), bei
  n_B = 13 also 74
- periodische Flächen: ⌊2000 / ⌈nη/downSamp⌉⌋ Kurven je Datei (`:497, 518`)

Praktische Folgen, die für unsere Kette zählen:

1. Die **vollständige** Datei `…_<Entität>.txt` wird **nicht** geteilt und überschreitet die
   Grenze regelmäßig. Sie ist für DesignModeler unbrauchbar und dient als Referenz bzw. für
   andere Werkzeuge. Unser `.rtzt`-Konverter sollte **nur** diese lesen und die `_part`-Dateien
   ignorieren.
2. Die KurvenID läuft in den Teildateien **global** weiter (`ceil(et/downSamp)` bzw.
   `ceil(xi/downSamp)`), beginnt also in `part2` bei 75 und nicht bei 1. DesignModeler akzeptiert
   beliebige Gruppennummern; ein Konverter darf die ID nicht als 1-basierten Index innerhalb der
   Datei lesen.
3. Die Grenze ist der eigentliche Grund für die Ausdünnung aus 5.4 und dafür, dass die
   θ-Auflösung der axialsymmetrischen Flächen bei etwa einem Punkt je Grad festgenagelt ist.
   Beides sind reine Werkzeugartefakte, keine Verfahrenseigenschaften. Genau das meinen die
   Autoren mit „unnecessarily cumbersome" — und genau das entfällt in unserer Kette vollständig,
   weil `.rtzt` die Mittelfläche plus Dickenverteilung auf einem strukturierten Gitter transportiert
   und die Volumenerzeugung nicht über Booleschen Schnitt importierter Kurven läuft.

**Empfohlene Nahtstelle.** Nicht das Punktnetz übernehmen, sondern das, woraus es entsteht:
`nodes(:,:,1:2)` (Meridiangitter), `meanVars(:,:,7)` (f, Radiant, interne Vorzeichenkonvention),
`meanVars(:,:,11)` (t_θ) und `bladeLims` (VK-/HK-Index). Daraus lässt sich `.rtzt` direkt und
verlustfrei erzeugen — ohne z-Spiegelung, ohne Ausdünnung, ohne 25-%-Überstand und ohne die
Kopplung an eine Fremdwerkzeuggrenze. Die z-Spiegelung ist dann eine bewusste, dokumentierte
Entscheidung und kein Nebeneffekt.

---

## 6. `plotFields.m` — nur überflogen

**Keine Physik.** Das Modul erzeugt Konturbilder von Ψ (`vars` 1), C̄_r (19), C̄_z (20), f (7)
sowie bei hoher Darstellungsstufe von c_ξ,bl (25), c_η,bl (26), c_θ,bl (27) und Δf. Es rechnet
nichts, was nicht schon anderswo berechnet wurde; die einzigen Umrechnungen sind `rad2deg` auf f
und Δf (`:120-121, 141-142`). Das Wiederfinden der Achsen über den Vergleich von
Titelzeichenketten (`:75-95`) ist eine Fragilität der Darstellung, keine Verfahrensfrage. Nicht
nachzubauen.

Eine einzige Randbemerkung zur Konvention: alle Meridianbilder tragen r auf der Abszisse, z auf
der Ordinate, mit `'ydir','reverse'` — z wächst im Bild nach unten. Das passt zur internen
Konvention (z wächst stromabwärts) und macht sichtbar, warum der Export in 5.5 z spiegelt.

---

## (a) Fallstricke

Punkte, an denen eine unabhängige Implementierung plausibel aussehende, aber falsche Ergebnisse
liefern würde.

1. **Die innere Zentraldifferenz ist auf nichtäquidistantem ξ-Gitter nur erster Ordnung.**
   `calcVarGrad.m:31, 45` verwendet die Zweipunktform ohne den v_i-Term. Da ξ zonenweise
   verschiedene Schrittweiten hat (1,25dx / dx / 1,40dx) mit Sprüngen **genau an Vorder- und
   Hinterkante**, ist der Genauigkeitsverlust dort lokalisiert, wo die Belastung ihre Knicke hat.
   Wer korrekt zweiter Ordnung diskretisiert, reproduziert die Referenz nicht — und ist im Recht.
   Umgekehrt: wer die Referenzzahlen nachrechnen will, muss die Zweipunktform nehmen.
2. **Der Rand ist genauer als das Innere.** Die einseitige Dreipunktformel (`:38-41, 52-55`) ist
   die exakte Lagrange-Ableitung und damit auf ungleichmäßigem Gitter genuin zweiter Ordnung.
   Die naheliegende Annahme „Rand ist schlechter" ist hier falsch und führt bei der
   Fehlerlokalisierung in die Irre.
3. **Die zweiten Ableitungen sind zweifach angewandte erste, nicht kompakte Stencils.**
   `calcVarLaplacian.m:17, 31, 45` differenziert die gespeicherten Gradientenfelder. Der effektive
   Stencil spannt ξ_{i−2}…ξ_{i+2}, der Abschneidefehler ist vierfach, und gerade/ungerade
   Knotenfamilien sind entkoppelt. Eine kompakte Diskretisierung liefert ein sichtbar anderes
   ∇²(rC_θ) und damit eine andere periodische Lösung. Der Mischterm ist zudem unsymmetrisch
   (nur D_ξ(∂/∂η)).
4. **∂(rC̄_θ)/∂ξ wird zwischen Gradient und Laplace-Operator genullt.** `initFields.m:89` vor
   `:90`. Dadurch geht ein künstlicher Sprung in ∂²(rC̄_θ)/∂ξ² ein, der anschließend nur teilweise
   weggeräumt wird (`:91` lässt die Knoten VK und HK stehen). Die η-Ableitung wird **nicht**
   genullt — der Operator ist an VK/HK asymmetrisch. Wer die Reihenfolge ändert oder konsequent
   nullt, erhält andere Zahlen.
5. **Es gibt zwei nicht identische Belastungen.** Die analytische NURBS-λ und die
   Finite-Differenzen-Ableitung des bucketweise aufsummierten r·C̄_θ. Nur die zweite geht in die
   Gleichungen ein. Wer λ analytisch einsetzt, weicht ab.
6. **Die NURBS-Kurven gehen nicht durch die inneren Kontrollpunkte.** Nachgerechnet: die
   Dickenkurve erreicht nur **84 %** des vorgegebenen Maximalwerts, die Kranzbelastung 92 %, und
   der Belastungsgipfel liegt an einer anderen Meridianstelle als der Kontrollpunkt. Wer die
   Vorgabewerte als physikalische Werte liest, entwirft eine deutlich dünnere Schaufel als
   beabsichtigt.
7. **Die Gewichtung [1 10 10 10 1] wirkt nicht so, wie ihr Kommentar sagt.** Auf der mittleren
   Knotenspanne kürzen sich alle drei aktiven Gewichte identisch heraus; die Kurve ist dort ein
   gewöhnlicher quadratischer B-Spline. Die Gewichte steuern **nur** die Steilheit an Vorder- und
   Hinterkante. Wer sie zur Interpolation einsetzt, missversteht ihre Wirkung.
8. **Der NURBS-Nenner wird an Knotenwerten Null.** Wegen strikter Ungleichungen in den
   Nullgrad-Indikatoren (`calcNURBS.m:13`) liefert jeder Parameterwert, der exakt auf einen Knoten
   fällt, NaN. u = 0 und u = 1 werden durch das Überschreiben in `:57-58` repariert; die
   Innenknoten 0,25 und 0,75 werden nur deshalb nicht getroffen, weil (merReso − 1) mod 4 = 3
   gilt. Eine geänderte Auflösung erzeugt NaN mitten in der Belastungs- oder Dickenkurve.
9. **Die Belastungsnormierung löscht die spannweitige Arbeitsverteilung.** `calcBladeLoading.m:36`
   skaliert jedes Randprofil auf Integral 1; die absoluten Kontrollpunktwerte sind bedeutungslos.
   Nachgerechnet: aus dem vorgegebenen Nabe-Kranz-Verhältnis 1 : 2 der Spitzenwerte wird
   1 : 1,22. Wer glaubt, über die Höhe der Kontrollpunkte spannweitig verschiedene Arbeit
   vorzugeben, gibt tatsächlich nur eine Form vor.
10. **m̂ ist ξ-normiert und spannweitenunabhängig.** `initFields.m:19, 29` in Verbindung mit
    `buildMesh.m:80`. Die an Nabe und Kranz vorgegebenen Verteilungen werden gegen dieselbe,
    spannweitengemittelte Abszisse abgetragen, nicht gegen die jeweilige physikalische Bogenlänge.
    Bei ungleich langen Nabe- und Kranzsehnen entsteht eine nicht vorgegebene spannweitige
    Schräglage.
11. **Die Dicke ist auf eine einzige skalare Bezugslänge normiert.** t_n = ε·½(L_m,Nabe + L_m,Kranz)
    für **jede** Spannweitenstation (Herleitung in 3.2). Die „relative Dicke am Kranz" bezieht sich
    also nicht auf die Kranzsehne.
12. **`initPsi.m` setzt die permanenten Dirichlet-Ränder, nicht bloß eine Startlösung.**
    `solveMeanFlowSys.m:19-20, 110` fasst Nabe und Kranz nie wieder an. Wer das Modul als
    beliebige Startschätzung ersetzt, verliert Ψ_Kranz − Ψ_Nabe = Q/(2π) und damit die
    Massenbilanz.
13. **Das lineare System wird nur 10 BiCGStab-Schritte weit gelöst.**
    `solveMeanFlowSys.m:109`, `solvePeriodicFlowSys.m:119`. Die Unterrelaxation der Außeniteration
    ist auf diesen ungenauen Schritt abgestimmt; ein exakter Löser ändert das Konvergenzverhalten.
14. **Der Export spiegelt z ohne Gegenspiegelung von θ.** `outputResults.m:389, 398-399`. Die
    Abbildung hat Determinante −1; die exportierte Schaufel hat die entgegengesetzte Händigkeit
    zur intern berechneten. Das Vorzeichen von ω zur exportierten Geometrie ist aus dem Code
    nicht entscheidbar und muss extern verifiziert werden. Bei einer stillen
    Händigkeitsverwechslung liefert die CFD eine plausibel aussehende Maschine mit falschem
    Drehsinn.
15. **`downSamp` halbiert die Exportauflösung ab nη > 33 in beiden Richtungen.**
    `outputResults.m:383-387, 404, 411`. Eine Netzverfeinerung über reso = 5 verbessert die
    exportierte Geometrie nicht. Zusätzlich hängt die Existenz des gemeinsamen
    Vorderkantenpunkts an der Parität von nξ_Bl — sie ist nur durch die Konstruktion
    2^(reso−2)·round(…) zufällig richtig.
16. **Der exportierte Schaufelschnitt ragt an Nabe und Kranz um 25 % einer η-Zelle heraus.**
    `outputResults.m:414-420, 432-438`. Absichtlich, für den Booleschen Schnitt. In einer
    `.rtzt`-Kette ist es ein Geometriefehler und muss entfernt werden.
17. **Kurven unterschiedlicher Punktzahl in einer Datei.** Auf dem schlanken Nabenzylinder
    stromabwärts wird die θ-Auflösung von 27 auf 14 Punkte reduziert
    (`outputResults.m:461-465`). Ein Konverter, der eine rechteckige Tabelle erwartet, bricht
    oder verzerrt still.
18. **Die vollständige Ausgabedatei überschreitet die 2000-Zeilen-Grenze.** Nur die
    `_part`-Dateien halten sie ein, und dort läuft die KurvenID global weiter (beginnt in
    `part2` nicht bei 1).
19. **Stille Begrenzer und harte Abbrüche, die man einzeln kennen muss:**
    `max(rC̄_θ, 0)` und `max(t_n, 0)` (`initFields.m:51-52`); der Rückstauwächter für die mittlere
    Strömung mit dem Sicherheitsfaktor 0,05, der exponentiellen Skalierung und der Absenkung von
    `meanFlRelax` auf 0,955-Schritte mit Untergrenze 0,1 (`calcMeanVelField.m:14-31`); der
    Blockage-Abbruch bei B_f < 0,20 (`initIntegParams.m:19`); der Hinterkanten-Abbruch bei
    t_n·sin β ≥ Δs (`outputResults.m:315`); der Indexfehler bei unbekanntem Variablenschlüssel
    (`calcVarGrad.m:19-20`, `calcVarLaplacian.m:9-10`); die nicht zugewiesene Rückgabe bei
    unbekanntem `spacetype` (`nonLinspace.m`). Keiner davon ist im Aufsatz dokumentiert.
20. **µ̃, ν̃ sind an zwei Stellen unabhängig definiert.** `initFields.m:95-96` und
    `calcVarLaplacian.m:59-60`, wegen der Aufrufordnung. Eine einseitige Änderung erzeugt einen
    stillen Widerspruch.

Gegenprobe, die **nicht** gefährlich ist und als Verifikationstest taugt: der Operator aus Gl. (31)
ist invariant gegen eine Umskalierung von ξ und η (Nachweis in 1.2). Eine eigene Implementierung
darf ξ, η auf [0,1] normieren, muss dann aber α, β, γ, τ, σ konsistent umrechnen; das Ergebnis
muss identisch sein. Das ist ein billiger, scharfer Test des gesamten Metrikapparats.

---

## (b) Nur im Code belegt

Konventionen ohne Rückhalt im Aufsatz, die in der Clean-Room-Fassung unabhängig aus Borges 1990
Teil I bzw. Zangeneh 1991 hergeleitet oder als eigene Entscheidung begründet werden müssen.

1. **Zweipunkt-Zentraldifferenz im Inneren, exakte Lagrange-Dreipunktformel am Rand.** Der
   Aufsatz spricht nur von „second-order accurate finite differences"; welche Formel innen und
   welche am Rand steht — und dass die innere auf nichtäquidistantem Gitter erste Ordnung ist —
   steht nur im Code (`calcVarGrad.m:30-56`).
2. **Zweite Ableitungen als zweifach angewandte erste.** Nirgends im Aufsatz erwähnt; ändert die
   Glättungseigenschaften des Operators substantiell (`calcVarLaplacian.m:17, 31, 45`).
3. **Unsymmetrischer Mischterm** ∂²/∂ξ∂η = D_ξ(∂/∂η) ohne Mittelung mit D_η(∂/∂ξ)
   (`calcVarLaplacian.m:45`).
4. **Nullung von ∂(rC̄_θ)/∂ξ an den Knoten VK und HK** als Realisierung von Stoßfreiheit und
   Kutta-Bedingung, und die asymmetrische, teilweise Rücknahme in ∇²(rC_θ)
   (`initFields.m:89, 91`).
5. **ξ und η als bogenlängenartige, spannweiten- bzw. stromabwärtsgemittelte Koordinaten in
   Metern**, mit zonenweise verschiedenen Schrittweiten 1,25dx / dx / 1,40dx und Sprüngen an VK
   und HK (`buildMesh.m:74-89`, `francisMeridionalChannel.m`). Im Aufsatz erscheinen ξ, η nur
   abstrakt.
6. **Quadratischer geklemmter NURBS mit fünf Kontrollpunkten und Knotenvektor
   [0 0 0 0,25 0,75 1 1 1]** für Belastung **und** Dicke, mit den Gewichtsvektoren
   [1 10 10 10 1] bzw. [1 1,2 1 1 1] (`calcBladeLoading.m:14-18`, `calcBladeThickness.m:14-18`).
   Der Aufsatz nennt nur „NURBS".
7. **Normierung der Belastung auf ∫₀¹ λ dm̂ = 1 je Randprofil**, mit der Folge, dass die entzogene
   Arbeit über die Spannweite konstant und die absoluten Kontrollpunktwerte bedeutungslos sind
   (`calcBladeLoading.m:35-36`). Der Aufsatz nennt die Konstanz der Arbeit als Einschränkung,
   nicht deren Mechanismus.
8. **t_n = ε · ½(L_m,Nabe + L_m,Kranz)** mit einer einzigen skalaren, spannweitenunabhängigen
   Bezugslänge; und **m̂ als ξ-normierte, spannweitenunabhängige Koordinate** statt normierter
   physikalischer Bogenlänge (`initFields.m:19, 26-29, 49`).
9. **Bucketweise Integration der Belastung durch Abzählen von NURBS-Stützstellen** bei
   merReso = ⌈√nξ_Bl⌉·4000, halboffene Maskenintervalle, Auslassung der Stützstelle bei m̂ = 0
   (`initFields.m:37-38, 46-51`).
10. **Lineare Spannweiteninterpolation zwischen genau zwei Stationen** für Belastung und Dicke,
    ohne Mittelschnitt und ohne Glättung (`initFields.m:44-45`).
11. **Ψ_Nabe = 0, Ψ_Kranz = Q/(2π) als permanente Dirichlet-Ränder**, gesetzt im Startmodul und
    nie erneuert (`initPsi.m:5-10`, `solveMeanFlowSys.m:19-20, 110`).
12. **Einlassbedingung uniformes radiales C_m, Auslassbedingung uniformes axiales C_z**, jeweils
    mit r·B_f gewichtet (`solveMeanFlowSys.m:8-9, 22-56`).
13. **Höchstens 10 BiCGStab-Schritte mit ILU-Vorkonditionierung** je Außeniteration
    (`solveMeanFlowSys.m:108-109`, `solvePeriodicFlowSys.m:118-119`) — Teil des Konvergenzverhaltens.
14. **Blockage-Untergrenze B_f ≥ 0,20** als harter Abbruch (`initIntegParams.m:19`).
15. **Rückstauwächter der mittleren Strömung**: Schwelle 0,05·⟨|C_ξ|⟩, exponentielle
    Skalierungsfunktion, Relaxationsanpassung 0,955 / 1,005 mit Grenzen 0,1 und 1,0
    (`calcMeanVelField.m:14-31`).
16. **Stumpfe Hinterkante durch Vorverlegung des druckseitigen Knotens um dm/Δs**, mit
    Interpolation von r, z und f, und harter Abbruch bei dm ≥ Δs
    (`outputResults.m:305-317`).
17. **Reine Tangentialauftragung der Dicke, symmetrisch um die Mittelfläche, bei unverändertem
    (r, z)** (`outputResults.m:319-324`). Die konsistente Umkehrung von Gl. (25), aber im Aufsatz
    nicht als Geometriekonvention ausgesprochen.
18. **z-Spiegelung mit Verschiebung auf Leitapparat-Mitte beim Export**, ohne Gegenspiegelung von
    θ, also mit Händigkeitswechsel (`outputResults.m:388-389, 398-399`).
19. **25-%-Extrapolation des Schaufelschnitts über Nabe und Kranz hinaus**
    (`outputResults.m:414-420, 432-438`).
20. **`downSamp`-Regel (nη > 33 → 2)** und die daraus folgende Kopplung des gemeinsamen
    VK-Punkts an die Parität von nξ_Bl (`outputResults.m:383-387, 404, 411-413`).
21. **Umfangslage der axialsymmetrischen und periodischen Flächen entlang f mit Klemmung auf den
    Schaufelbereich**, halbe Teilung als Versatz, numThVals = 2⌈dTh°⌉ − 1, reduzierte Auflösung
    auf dem Nabenzylinder (`outputResults.m:381-382, 461-465, 486, 508, 529, 549, 570`).
22. **Ausgabeformat `KurvenID PunktID X Y Z` in Metern mit `%15.14f`, ohne Kopfsatz**, doppelte
    Ablage als vollständige und geteilte Dateien, 2000-Zeilen-Grenze, global fortlaufende
    KurvenID (`outputResults.m:366-395` und die Schreibschleifen).
23. **`exponentialliness = 20` sowie die Exponenten 1,2 und 1,0** in der Erzeugung der
    Rohkontur (`nonLinspace.m:47`, `francisMeridionalChannel.m:43-44`); `cos`, `cosVar`,
    `log10` sind toter Code.
24. **Die reelle Zerlegung der periodischen rechten Seite** mit dem Faktor 1/B und dem Faktor 2
    vor beiden Termen (`solvePeriodicFlowSys.m:105-109`) — beim Abgleich mit Gl. (30) und der
    reellen Cosinus-/Sinus-Reihe des Aufsatzes gesondert zu prüfen (Modul selbst nicht Gegenstand
    dieses Audits).
