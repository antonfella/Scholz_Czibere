# Architektur und Datenmodell

Entworfen 13.08.2026, **umgesetzt und bestätigt 14.08.2026**. Grundlage:
`PHASE0_Referenzimplementierung.md` (Modulschnitt, Fallstricke),
`GLEICHUNGSABGLEICH.md` (abgestimmter Gleichungssatz und Konventionen),
`PHASE3_Verifikationsdaten.md` (Abnahme des 2D-Grenzfalls).

> **Umsetzungsstand.** Alle acht Schichten stehen in `src/inverse_design/`
> (14 Module, 94 Tests). Der hier entworfene Schnitt hat sich getragen — er wurde
> beim Bauen **nicht** geändert. Zuordnung Schicht → Modul:
>
> | Schicht | Modul |
> |---|---|
> | 0 Geometrie | `channel.py` |
> | 1 Gitter + Metrik | `mesh.py`, `fd.py` |
> | 2 Felder | `fields.py`, `loading.py` |
> | 3 Operatoren | `operators.py` |
> | 4 Löser | `meanflow.py`, `periodic.py`, `camber.py` |
> | 5 Iteration | `iterate.py` |
> | 6 Bewertung | `loads.py` |
> | 7 Export | `geometry.py`, `rtzt.py` |
>
> Darüber liegt `app/` (Rechenkern und Oberfläche) — bewusst **außerhalb** der
> Bibliothek, damit diese ohne Fensterbezug nutzbar bleibt.
>
> Zwei Entwurfsentscheidungen haben sich im Nachhinein als tragend erwiesen: der
> **gemeinsame Assemblierer bei getrennt hergeleiteten Koeffizientensätzen** (der
> Vorzeichenunterschied zwischen µ und µ̃ hätte sich sonst still fortgepflanzt) und
> die **kompakten Stencils** statt zweifach angewandter erster Ableitungen — nur so
> war die Ordnungsmessung scharf genug, um zwei echte Fehler zu finden.
>
> Aktueller Projektstand: [`../PROJEKTSTAND.md`](../PROJEKTSTAND.md).

**Vorbemerkung zur Arbeitsweise.** Bei einem Inversverfahren äußern sich Fehler nicht als Absturz,
sondern als plausibel aussehende, falsche Geometrie. Die Architektur ist deshalb nicht nach
Bequemlichkeit geschnitten, sondern **entlang der Stellen, an denen sich unabhängig prüfen lässt**.
Jede Schicht hat ein eigenes Abnahmekriterium, das ohne die darüberliegenden auskommt.

---

## 1. Schichten

```
 7  Export            .rtzt, CAD, CFD-Übergabe
 6  Bewertung         Δp, p±, Drehmoment, Ri-Zahlen, Czibere-Kennlinie
 5  Iteration         Außenschleife, Relaxation, Glättung, Konvergenz
 4  Löser             Ψ (mittlere Strömung) · Φⁿ (periodisch) · f (Charakteristiken)
 3  Operatoren        Gradient, Laplace, Assemblierer für den elliptischen Operator
 2  Felder            rC̄θ, ∇rC̄θ, ∇²rC̄θ, f, t_n, t_θ, B_f
 1  Gitter + Metrik   α, β, γ, J, τ, σ und zweite Koordinatenableitungen
 0  Geometrie         Meridiankontur: Nabe, Kranz, Ein- und Austrittskante
```

Abhängigkeiten laufen ausschließlich nach unten. Schicht 3 kennt Schicht 4 nicht; die Löser sind
Anwender der Operatoren, nicht deren Besitzer.

---

## 2. Was jede Schicht ist — und woran sie geprüft wird

### Schicht 0 — Geometrie

**Aufgabe:** Meridiankontur als vier Kurven — Nabe, Kranz, Eintritts- und Austrittskante.

**Quellen, maschinenklassenabhängig:**
- diagonal/Francis: Bovet-Konstruktion aus n_q, Q, ω (`Literatur/50_…`, abzutippen)
- axial: Nabenverhältnis und Thomann-Anhaltswerte, Kranz zylindrisch oder konisch

**Schnittstelle nach oben:** vier parametrisierte Kurven in (r, z) plus die Kennzahlen des
Betriebspunkts. Bewusst **keine** Diskretisierung — die gehört in Schicht 1.

> **Entwurfsentscheidung:** Die Kontur ist eine **Eingabe**, kein Ergebnis. Die
> Referenzimplementierung erzeugt sie intern aus n_q; das ist bequem, aber die Autoren nennen es
> selbst als Verbesserungsbedarf. Wir trennen: ein Konturmodul erzeugt Vorschläge, der Solver
> nimmt beliebige Konturen an.

*Abnahme:* Hauptabmessungen einer Referenzmaschine innerhalb der Streubänder (Phase 1).

### Schicht 1 — Gitter und Metrik

**Aufgabe:** strukturiertes (ξ, η)-Gitter, das Ein- und Austrittskante trifft; daraus die
Metrikgrößen.

**Konvention, verbindlich:** **inverse Metrik nach LA20 Gl. (16)–(21)**, also α = (∂ξ/∂r)² +
(∂ξ/∂z)² usw. Zangenehs direkte Metrik wird nirgends verwendet — siehe `GLEICHUNGSABGLEICH.md`
Ergebnis 6.1. Diese Festlegung steht an **einer** Stelle im Code und wird nicht dupliziert.

**Schnittstelle:** ein unveränderliches Metrik-Objekt je Gitter. α, β, γ, J, τ, σ und die zweiten
Koordinatenableitungen werden **einmal** berechnet und von Schicht 3, 4 und 5 gemeinsam genutzt.

*Abnahme — drei Tests, alle ohne Strömungslöser:*
1. **Skaleninvarianz.** Der Operator ist invariant gegen Umskalierung von ξ und η. Normierung
   beider auf [0,1] muss **identische** Ergebnisse liefern. Billig und scharf.
2. **Analytisches Testgitter** mit bekannter Metrik (etwa Polarkoordinaten auf einem Kreisring):
   α, β, γ, J, τ, σ gegen die geschlossene Lösung.
3. **Ordnungsmessung** der Differenzenoperatoren an einer analytischen Funktion. Zielordnung 2,0.
   Die Referenzimplementierung erreicht innen nur 1. Ordnung, weil sie die Zweipunktform ohne
   v_i-Term verwendet und das ξ-Gitter Sprünge an Vorder- und Hinterkante hat (Fallstrick 4.5).

### Schicht 2 — Felder und Vorgaben

**Aufgabe:** die Entwurfsvorgaben in Feldgrößen überführen.

**Vorgaben:** Belastung λ über Meridian und Spannweite, Dickenverteilung t_n normal zur
Mittelfläche, Stapelbedingung f an der Vorderkante, Schaufelzahl, Betriebspunkt.

**Drei Festlegungen aus Phase 0:**

1. **Belastung wird normiert, nicht geprüft.** Das Integral über m̂ wird auf eins gesetzt, dann mit
   rC̄θ,ein = E/ω skaliert. Der Nutzer gibt die *Form* vor, nie den Betrag (Fallstrick 4.3).
   Die Euler-Assertion wird erst gebraucht, wenn spannweitig veränderliche Arbeit zugelassen wird.
2. **Normiert wird je Spannweitenstation auf eine vorgegebene Arbeit** — korrigiert 13.08.2026.
   *Frühere Fassung: „wir normieren global". Das war unpräzise.* Physikalisch gefordert ist, dass
   Δ(rC̄θ) an **jeder** Station den dort vorgesehenen Wert trifft; nur so verschwindet die freie
   Wirbelstärke. Für konstante Arbeit ist das an allen Stationen derselbe Wert.
   Der Unterschied zur Referenz liegt in der **Reihenfolge**: dort werden Nabe und Kranz einzeln
   normiert und *dann* überblendet, was das vorgegebene Verhältnis der Spitzenwerte umschreibt
   (aus 1:2 wird 1:1,22, Fallstrick 4.4). Wir überblenden zuerst und normieren danach je Station.
   Das Ergebnis ist dieselbe Euler-Konsistenz, aber ohne stille Umdeutung der Formvorgabe.
   Nebeneffekt: die Erweiterung auf spannweitig veränderliche Arbeit braucht keinen Umbau — das
   Ziel ist dann ein Feld statt eines Skalars.

2a. **Die spannweitige Überblendung hat an Nabe und Kranz Nullsteigung.** Die Referenz
   interpoliert linear; damit ist ∂(rC̄θ)/∂n an den Berandungen ungleich null, sobald sich die
   Verläufe an Nabe und Kranz unterscheiden — und genau das erzeugt die Endwand-Singularität
   (`GLEICHUNGSABGLEICH.md`, Ergebnis 8). Voreinstellung ist eine glatte Hermite-Stufe
   3s² − 2s³; linear bleibt für den Orakelvergleich wählbar.
3. **Parametrisierung ist Dreisegment, nicht NURBS.** N_C, N_D, SLOPE, DRVT nach
   Zangeneh/Goto/Harada 1999 (`Literatur/72_…`). Falls doch Splines: Kontrollpunkte vorab auf die
   Zielwerte lösen — bei der Referenz erreicht die Dickenkurve nur 84 % des vorgegebenen Maximums
   (Fallstrick 4.7).

**Randbedingung an die Vorgabe:** ∂rC̄θ/∂n = 0 an Nabe und Kranz — die Spannweitenverteilung läuft
an beiden Wänden mit Nullsteigung aus. Das ist eine Formvorgabe, **kein** Ausschluss veränderlicher
Arbeit (`GLEICHUNGSABGLEICH.md` Ergebnis 8.3).

**Einheitendisziplin — eigener Punkt, weil es die klassische Fehlerquelle ist.** Jede Feldgröße
trägt explizit, ob sie **physikalisch** (m/s, m) oder **rechnerisch** (auf ξ/η bezogen) ist. Die
Verwechslung kontravarianter und physikalischer Geschwindigkeitskomponenten ist in dieser
Verfahrensfamilie der häufigste stille Fehler. Ebenso: t_n ist auf **eine skalare** Bezugslänge
bezogen, und m̂ ist ξ-normiert und spannweitenunabhängig — **nicht** die Bogenlänge der jeweiligen
Stromlinie (Fallstrick 4.8).

*Abnahme:* Integral der normierten Belastung = 1 bis Maschinengenauigkeit; keine negativen Dicken;
Blockage B_f > 0,20 im Schaufelbereich; Nullsteigung an beiden Wänden.

### Schicht 3 — Operatoren

**Aufgabe:** Gradient, Laplace-Operator nach LA20 Gl. (31), und der **gemeinsame Assemblierer**
für den elliptischen Operator.

> **Zentrale Entwurfsentscheidung.** Mittlere und periodische Strömung haben **dieselbe
> Operatorstruktur** — α ∂ξξ + 2β ∂ξη + γ ∂ηη plus Konvektionsterme. Sie unterscheiden sich nur in
> drei Dingen: dem Absolutglied (−(nB/r)² beim periodischen Anteil, keines bei der mittleren),
> den Konvektionskoeffizienten (µ, ν gegen µ̃, ν̃) und den Randbedingungen.
> **Ein Assemblierer, zwei Koeffizientensätze, zwei Randbedingungssätze.** Das spart die Hälfte
> der Arbeit an Phase 2 und 3 und stellt sicher, dass beide Löser dieselbe Diskretisierung sehen.

**Die Vorzeichenfalle wird strukturell entschärft:** µ, ν (Stokes, LA20 Gl. 23/24) und µ̃, ν̃
(Laplace, Gl. 32/33) werden **getrennt hergeleitet und getrennt gespeichert**. Es gibt keine
Funktion, die das eine aus dem anderen berechnet. Der 1/r-Term trägt bei µ ein Minus, bei µ̃ ein
Plus — das ist kein Fehler, sondern folgt aus Stokes- gegen Laplace-Operator (Fallstrick 4.1,
`GLEICHUNGSABGLEICH.md` Ergebnis 2).

**Diskretisierung:** kompakte Stencils zweiter Ordnung, nicht zweifach angewandte erste
Ableitungen. Letzteres entkoppelt gerade und ungerade Knoten und erzeugt einen unsymmetrischen
Mischterm (Fallstrick 4.5).

*Abnahme:* Ordnungsmessung an analytischen Funktionen; Symmetrietest des Mischterms; der
Laplace-Operator angewandt auf eine harmonische Funktion muss numerisch null geben.

### Schicht 4 — Löser

Drei getrennte Löser, gleiche Operatorbasis.

| Löser | Typ | Gleichung | Randbedingungen |
|---|---|---|---|
| **Mittlere Strömung** | elliptisch, Ψ | LA20 Gl. (22) | Ein-/Austritt Neumann (Normalkomponente vorgegeben), Nabe Ψ = 0, Kranz Ψ = Q/2π |
| **Periodischer Anteil** | Helmholtz, Φⁿ je Harmonische | LA20 Gl. (30) | Ein-/Austritt Φⁿ = 0, Nabe und Kranz ∂Φⁿ/∂n̂ = 0 |
| **Mittelfläche** | hyperbolisch, f | LA20 Gl. (35) | Anfangsbedingung: Stapelbedingung an der Vorderkante |

**Zur Eintrittsrandbedingung der mittleren Strömung — maschinenklassenabhängig, aber nicht
grundsätzlich verschieden.** Gefordert ist nur eine vorgegebene Normalkomponente V_∞·n̂: bei
Francis über eine Zylinderfläche konstanten Radius (radial), bei einer Axialmaschine über einen
Kreisring bei konstantem z (axial, V_z(r)). Die Referenzimplementierung ist auf den Francis-Fall
verdrahtet; wir parametrisieren die Randfläche.

**Zahl der Harmonischen:** durch Nyquist an die Gitterauflösung gebunden. Mehr Harmonische als
zulässig erzeugen Aliasing der Quellterme.

**Lineare Algebra:** dünnbesetzte Matrizen, iterativ mit Vorkonditionierung. Für den Prototyp
BiCGSTAB mit ILU, wie in der Referenz — beides in SciPy vorhanden.

*Abnahme je Löser, einzeln:*
- Mittlere Strömung: Massenbilanz geschlossen; Grenzfall rC̄θ = const reproduziert die schaufellose
  Lösung; **Prüfpunkt B_f auf der rechten Seite** (`GLEICHUNGSABGLEICH.md` Ergebnis 6.3) über
  Massen- und Drallbilanz entscheiden.
- Periodischer Anteil: 2D-Grenzfall gegen das durchgerechnete Beispiel in AGARD-AG-220,
  Abschnitt 4.1.6.2 — c_A(α), α* = 5,4°, α₀ = −9,3° und die Saugseitenverteilung aus Bild 4.13
  (`PHASE3_Verifikationsdaten.md`). Zusätzlich Weinig-Faktoren als analytischer Grenzfall.
- Mittelfläche: Konvergenz über mehrere Belastungsvarianten; Roundtrip gegen CFD.

### Schicht 5 — Iteration

Außenschleife, Relaxation, Glättung, Konvergenzkriterium.

**Zwei Festlegungen gegen die Referenzimplementierung:**

1. **Keine spannweitige Reihenentwicklung oder Polynomglättung für f.** Die Referenz ersetzt f in
   jeder Iteration durch ein Polynom 6. Grades über die Spannweite und beschneidet damit den
   Lösungsraum genau dort, wo unser Entwicklungsanteil liegt (Fallstrick 4.6). Zangeneh berichtet
   unabhängig ein Gibbs-Phänomen bei spannweitiger Reihenentwicklung
   (`GLEICHUNGSABGLEICH.md` Ergebnis 8.4). Stattdessen: formerhaltende Regularisierung, etwa
   Tikhonov auf die zweite Ableitung.
2. **Stille Begrenzer werden protokolliert.** Abschneidungen (rC̄θ ≥ 0), Rückström-Sicherheits­
   faktoren und Relaxationsabsenkungen sind Konvergenzwarnsignale und müssen sichtbar sein, nicht
   stillschweigend wirken (Fallstrick 4.9).

**Wandbedingung als Stabilisierung:** ∂rC̄θ/∂n = 0 und ∂f/∂n = 0 an Nabe und Kranz. Das ist eine
Folge der Wandbedingung, die sich in einer konvergenten Rechnung von selbst einstellt; explizit
gesetzt beschleunigt sie und verhindert Divergenz — Zangenehs Vorgehen gegen die
Endwand-Singularität.

*Abnahme:* Konvergenz über mehrere Belastungsvarianten und beide Maschinenklassen; gemessene
Konvergenzordnung; kein aktiver Begrenzer im konvergierten Zustand.

### Schicht 6 — Bewertung

Δp nach LA20 Gl. (13), Druckfeld über die Impulsbilanz Gl. (14), Drehmoment, dazu die CFD-freien
Vorfilter: Richardson-Zahlen nach Balje (Ri > 0), C_p auf der Saugfläche, Lage des
Belastungsmaximums.

**Nicht im Kern, sondern nachgelagert:** die Czibere-Kennlinienauswertung. Ihre Eingangsliste ist
rein geometrisch — Mittelfläche, Dicke, Stromflächen, Schaufelzahl — also genau unsere Ausgabe.
Zu bauen ist ein Abbildungsmodul (Mittelfläche + Stromflächen → ebenes Gitter in der Bildebene)
und ein Löser für drei 2n×2n-Systeme mit gemeinsamer Matrix
(`_phase0/auswertung_czibere_kennlinie.md`).

**Harte Grenze, zu dokumentieren:** σ wird **nicht** aus der Druckverteilung des Inversverfahrens
abgeleitet. Die Schaufeldruckverteilung ist nur näherungsweise richtig (12 % mittlerer Fehler,
kein Staupunkt wegen unendlich dünner Schaufeln).

### Schicht 7 — Export

**Nicht** über das Punktnetz der Referenzimplementierung. Übernommen werden (r, z), f, t_θ und die
Schaufelgrenzen. Druck- und Saugseite liegen auf demselben (r, z)-Gitter und unterscheiden sich
nur in θ um ±½·t_θ/r — das **ist** bereits die `.rtzt`-Struktur. Damit entfallen z-Spiegelung
ohne θ-Gegenspiegelung (Händigkeitswechsel), Ausdünnung, 25 % Überstand und die 2000-Zeilen-Grenze
auf einen Schlag.

---

## 3. Datenmodell

Vier Objektarten, klar getrennt nach Lebensdauer:

| Objekt | Inhalt | Lebensdauer |
|---|---|---|
| **Kanal** | vier Konturkurven in (r, z), Betriebspunkt Q, H, ω, Schaufelzahl B | je Entwurf, unveränderlich |
| **Gitter** | Knoten (r, z, ξ, η), Metrik α, β, γ, J, τ, σ, zweite Ableitungen, Schaufelgrenzen | je Auflösung, **unveränderlich** |
| **Vorgabe** | λ(m̂, span), t_n(m̂, span), f an der Vorderkante, Normierungszustand | je Entwurf, unveränderlich nach Konstruktion |
| **Zustand** | Ψ, Φⁿ, f, rC̄θ und Ableitungen, t_θ, B_f, Geschwindigkeiten | veränderlich, eine Instanz je Iteration |

**Die Unveränderlichkeit von Gitter und Vorgabe ist Absicht.** In der Referenzimplementierung liegt
alles in zwei großen Arrays mit Spaltenindizes; die Grenze zwischen „einmal berechnet" und
„je Iteration neu" ist nur durch Kommentare markiert. Getrennte Objekte machen daraus eine
Eigenschaft des Programms.

**Ein Konventionsregister.** Metrikkonvention, Vorzeichen von β, Definition von J, die
Zuordnung physikalisch/rechnerisch — all das steht an genau einer Stelle, zusammen mit dem Verweis
auf `GLEICHUNGSABGLEICH.md`. Wer eine Gleichung aus einer Quelle übernimmt, prüft dort zuerst.

---

## 4. Reihenfolge des Aufbaus

Jeder Schritt hat ein Abnahmekriterium, das ohne die folgenden auskommt.

| # | Schritt | Abnahme |
|---|---|---|
| 1 | Kanal und Kontur (Schicht 0) | Hauptabmessungen im Streuband |
| 2 | Gitter und Metrik (Schicht 1) | Skaleninvarianz, analytisches Testgitter, Ordnung 2,0 |
| 3 | Operatoren und Assemblierer (Schicht 3) | Ordnung, Symmetrie, harmonische Funktion → null |
| 4 | Vorgaben und Felder (Schicht 2) | Normierung, Blockage, Wandsteigung |
| 5 | Mittlere Strömung (Schicht 4a) | Massenbilanz, schaufelloser Grenzfall, **B_f-Prüfpunkt** |
| 6 | Periodischer Anteil (Schicht 4b) | AGARD-Rechenbeispiel, Weinig-Grenzfall |
| 7 | Mittelfläche und Iteration (4c, 5) | Konvergenz, Roundtrip gegen CFD |
| 8 | Bewertung und Export (6, 7) | Francis-99 |

**Der Orakelabgleich läuft parallel ab Schritt 5**, nicht am Ende: der GPL-Code wird mit denselben
Eingaben gerechnet und die Zahlen verglichen. Getrennter Arbeitsschritt, kein Blick in den
Quelltext — Clean-Room-Regel aus `PHASE0_Referenzimplementierung.md` Abschnitt 1.

---

## 5. Technische Basis — Vorschlag

**Python mit NumPy und SciPy.** Begründung: `scipy.sparse` mit BiCGSTAB und ILU deckt beide Löser
ab, die vorhandene `.rtzt`-Kette und die Auswertewerkzeuge sind bereits in dieser Umgebung, und die
Rechenzeiten der Referenz (rund eine Minute bei mesh-unabhängiger Auflösung) lassen keinen
Leidensdruck für eine Hochsprache entstehen. Falls Phase 9 mit DOE und Surrogatmodellen den
Durchsatz erzwingt, sind die Löserkerne die einzigen Kandidaten für eine Auslagerung — sie sind
durch den Assemblierer klar abgegrenzt.

*Nicht entschieden, nur vorgeschlagen.* Die Architektur oben ist sprachunabhängig.

---

## 6. Was die Maschinenklassen-Entscheidung berührt

Nur zwei Stellen:

1. **Schicht 0**, Konturquelle: Bovet (diagonal) gegen Nabenverhältnis und Thomann (axial).
2. **Schicht 4a**, Eintrittsrandfläche der mittleren Strömung: Zylinderfläche gegen Kreisring.

Alles andere ist identisch. Die Entscheidung ist damit **nicht architekturkritisch** — sie
bestimmt, an welchem Fall zuerst verifiziert wird, nicht wie gebaut wird.

Empfehlung unverändert: **diagonal zuerst**, weil Francis-99 Geometrie *und* Messdaten liefert,
Bovet die Kontur bereitstellt und das Verfahren aus dieser Maschinenklasse stammt. Der axiale Fall
hat nach dem Ausfall des MATEC-Aufsatzes keinen publizierten Vergleichsfall und die
empfindlichere Konvergenz am Nabenschnitt.

---

## 7. Offene Punkte

1. **B_f auf der rechten Seite der Ψ-Gleichung** — in Schritt 5 am Orakel zu entscheiden.
2. **Freie Wirbelstärke** für spannweitig veränderliche Arbeit — Modellerweiterung, keine
   Schnittstellenfrage, aber die Zustandsobjekte sollten den zusätzlichen Anteil aufnehmen können,
   ohne umgebaut zu werden.
3. **Sprache und Werkzeugkette** — Vorschlag in Abschnitt 5, nicht entschieden.
4. **Maschinenklasse** — Abschnitt 6.
