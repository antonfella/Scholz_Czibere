# Phase 0 — Abschlussdokument

Stand 13.08.2026. Gegenstand: Auswertung der Referenzimplementierung, Erschließung der
Testfallbasis, Festlegung der rechtlichen Arbeitsweise und der Beschaffung.

**Getroffene Entscheidung (D4): Clean-Room mit engem Orakelabgleich.** Begründung und
Arbeitsanweisung in Abschnitt 1.

Grundlage: Leguizamón, S.; Avellan, F.: *Open-Source Implementation and Validation of a 3D
Inverse Design Method for Francis Turbine Runners*, Energies **13** (2020) 2020,
DOI 10.3390/en13082020 (CC BY), samt MATLAB-Code (GPL-3.0).

## Arbeitsdateien

| Pfad | Inhalt |
|---|---|
| `Leguizamon2020_MATLAB/` | entpackter Referenzcode, 24 `.m`-Dateien, GPL-3.0 |
| `_leguizamon2020_text.txt` | Textauszug des Aufsatzes; Quelle aller Gleichungsnummern (1)–(40) |
| `_phase0/audit_restmodule.md` | Modulaudit: Operatoren, NURBS, Dicke, Export |
| `_phase0/auswertung_mdpi_reviews.md` | Yang 2019 und Water 2023: Belastung, Stapelung, Kavitation |
| `_phase0/auswertung_bodner2013.md` | Graz-Praxis: Anhaltswerte, p_histo, Werkzeugkette |
| `_phase0/auswertung_czibere_kennlinie.md` | Czibere Abschnitt 5, Gl. 5.17–5.23 |
| `_phase0/auswertung_matec2022_axial.md` | axialer Vergleichsfall — Ergebnis: unbrauchbar |
| `_phase0/beschaffung_frei.md`, `_phase0/beschaffung_kern.md` | Beschaffungsstand |

---

## 1. Rechtliche Arbeitsweise — verbindlich

Der Aufsatz steht unter **CC BY**, der Code unter **GPL-3.0**. Ein Port des Codes wäre ein
abgeleitetes Werk; die Copyleft-Pflicht würde bei Weitergabe auf alles übergreifen, was mit ihm
zu einem Programm verbunden ist — also auf Verlustmodelle, Bewertungskette, `.rtzt`-Anbindung
und Optimierung. Das ist genau das Firmen-Know-how; der Methodenkern selbst ist publiziert und
als Geheimnis wertlos. Ein Port ist zudem nicht rückgängig zu machen.

**Arbeitsanweisung:**

- **Erlaubt beim Schreiben:** die Gleichungen (1)–(40) des Aufsatzes (CC BY) und
  `Literatur/59_Yang_1991_MIT-PhD`. Damit liegen **zwei unabhängige, vollständige Herleitungen**
  vor — die Herleitung ist doppelt abgesichert, ohne den Code.
- **Nicht erlaubt beim Schreiben:** die `.m`-Dateien als Vorlage. Auch intensives Lesen während
  der Implementierung ist zu vermeiden, weil es die Behauptung unabhängiger Schöpfung
  untergräbt.
- **Erlaubt und ausdrücklich vorgesehen:** den Code **ausführen** und die Zahlen als
  Vergleichsorakel verwenden. Das ist der „enge Orakelabgleich" und löst keine Pflicht aus.
- Die Zeilenverweise in diesem Dokument belegen Aussagen und sind keine Bauanleitung. Alle
  Fallstricke in Abschnitt 4 sind so formuliert, dass sie aus Aufsatz und Yang 1991 nachprüfbar
  sind.

**Praktische Folge für die Arbeitsteilung:** Wer den Solver schreibt, arbeitet aus Aufsatz und
Yang. Der Orakelabgleich läuft als getrennter Schritt gegen Zahlen, nicht gegen Quelltext.

---

## 2. Der Gleichungssatz

Drei gekoppelte Probleme, je äußerer Iteration einmal durchlaufen.

**(a) Umfangsgemittelte Strömung** — elliptisch, Stokes'sche Stromfunktion Ψ(ξ,η), Gl. (22):

```
α Ψ_ξξ + 2β Ψ_ξη + γ Ψ_ηη + µ Ψ_ξ + ν Ψ_η  =  −r·Bf·J · ( ∂_ξ(rC̄θ)·f_η − ∂_η(rC̄θ)·f_ξ )
```

RHS außerhalb des Schaufelgebiets null. Metrik α, β, γ, J, τ, σ nach Gl. (16)–(21);
µ, ν nach Gl. (23)/(24); Blockage Bf nach Gl. (4); Tangentialdicke t_θ nach Gl. (25).
Geschwindigkeiten C_r, C_z nach Gl. (26)/(27), C_ξ, C_η nach Gl. (28)/(29).
Randbedingungen: Eintritt gleichförmig radial, Austritt gleichförmig axial (Neumann);
Nabe Ψ = 0, Kranz Ψ = Q/2π (Dirichlet).

**(b) Periodischer Anteil** — Helmholtz-artig, je Harmonische n, Gl. (30):

```
α Φⁿ_ξξ + 2β Φⁿ_ξη + γ Φⁿ_ηη + µ̃ Φⁿ_ξ + ν̃ Φⁿ_η − (nB/r)² Φⁿ
      =  e^(−inBf)/(inB) · ∇²(rC̄θ)  −  e^(−inBf) · ζ
```

∇²(rC̄θ) nach Gl. (31), µ̃, ν̃ nach Gl. (32)/(33), ζ nach Gl. (34). Geschwindigkeit an der
Mittelfläche c_ξ, c_η, c_θ nach Gl. (36)–(38) — Mittelwert beider Schaufelseiten, die
Sägezahnfunktion fällt heraus. Randbedingungen: Ein- und Austritt Φⁿ = 0; Nabe und Kranz
∂Φⁿ/∂n̂ = 0.

**(c) Mittelfläche** — hyperbolisch, Tangentialitätsbedingung, Gl. (35):

```
(C_ξ + c_ξ,bl)·f_ξ + (C_η + c_η,bl)·f_η  =  rC̄θ/r² + c_θ,bl/r − ω
```

Charakteristikenverfahren: Rückwärtsintegration entlang der Meridianprojektion der Stromlinien,
Crank–Nicolson 2. Ordnung, Anfangsbedingung ist die Stapelbedingung f an der Vorderkante.

**(d) Druck — nachgelagert, nicht Teil der Iteration.** Δp nach Gl. (13), mittlerer
Meridiandruck aus der Impulsbilanz Gl. (14), Aufteilung symmetrisch p± = p̄ ± ½Δp.

**Zahl der Harmonischen.** N ist durch Nyquist–Shannon an die Gitterauflösung gebunden; die
Quellterme sind Exponentialfunktionen der Frequenz nB. Mehr Harmonische als zulässig erzeugen
Aliasing und speisen falsche periodische Geschwindigkeit ein.

---

## 3. Modulschnitt

| Schritt | Aufgabe | Gleichungen | Phase |
|---|---|---|---|
| Meridiankanal | Kontur aus Kennzahlen oder Vorgabe | Gl. (39), Bovet | 1 |
| Gitter und Metrik | α, β, γ, J, τ, σ | (15)–(21) | 2 |
| Vorgaben | λ, t_n, rC̄θ, ∇rC̄θ, ∇²rC̄θ, µ̃, ν̃, Startwert f | (1), (31)–(33) | 5, 2 |
| *je Iteration:* Integrationsparameter | ∇f, t_θ, Bf, ∇ln(1/Bf), µ, ν, ζ | (4), (23)–(25), (34) | 2 |
| Ψ lösen, C berechnen | umfangsgemittelte Strömung | (22), (26)–(29) | 2 |
| Φⁿ lösen, c berechnen | periodischer Anteil | (30), (36)–(38) | 3 |
| f neu integrieren | inverse Iteration | (35) | 4 |
| Relaxation, Glättung, Konvergenz | Stabilisierung | (40) | 4 |
| Δp, p±, Drehmoment, Geometrie | Bewertung und Ausgabe | (13), (14) | 6, 7 |

Beide linearen Systeme werden implizit als dünnbesetzte Matrizen aufgebaut und mit BiCGSTAB und
ILU-Vorkonditionierung gelöst.

**Architekturhinweise aus der Auswertung:**

1. **Ein Operator, zwei Randbedingungssätze.** Beide elliptischen Probleme haben dieselbe
   Operatorstruktur und unterscheiden sich nur in Absolutglied (−(nB/r)²), rechter Seite und
   Randbedingungen. Ein gemeinsamer Assemblierer spart die Hälfte der Arbeit an Phase 2 und 3.
2. **Die Metrik ist gemeinsame Infrastruktur.** Sie wird einmal je Gitter berechnet und von
   beiden Lösern und dem Charakteristikenverfahren genutzt. Metrikfehler verteilen sich sonst
   unsichtbar über alles Weitere — eigenständige Verifikation in Phase 2 ist Pflicht.
3. **Skaleninvarianz als Prüfstein.** Der Operator aus Gl. (31) ist invariant gegen Umskalierung
   von ξ und η (α → α/L², τ → τ/L, ∂/∂ξ → L ∂/∂ξ). Eine Normierung beider Koordinaten auf [0,1]
   muss daher **identische** Ergebnisse liefern. Das ist ein billiger, scharfer Test des
   gesamten Metrikapparats und gehört als erster Test in Phase 2.

---

## 4. Fallstricke für die Reimplementierung

**4.1 Das Vorzeichen des 1/r-Terms wechselt zwischen µ und µ̃.**
Gl. (23): µ = α ∂_ξ ln(1/Bf) + β ∂_η ln(1/Bf) **−** (1/r)·∂ξ/∂r + τ
Gl. (32): µ̃ = **+** (1/r)·∂ξ/∂r + τ
Analog ν und ν̃. Der Grund ist physikalisch: die mittlere Strömung folgt dem **Stokes'schen**
Stromfunktionsoperator (Gl. (3), mit −(1/r)∂Ψ/∂r), der periodische Anteil dem **gewöhnlichen
Laplace-Operator** (Gl. (11), mit +(1/r)∂Φ/∂r). Wer µ̃ aus µ durch Weglassen der Bf-Terme
gewinnt, bekommt das Vorzeichen falsch — und erzeugt eine glatte, plausible, falsche Geometrie.
*Der Referenzcode hält das korrekt getrennt; die Falle liegt bei uns, nicht dort.*

**4.2 Die Vorzeichenkonvention von Φˢ steckt in der rechten Seite, nicht in Gl. (30).**
Gl. (30) ist komplex geschrieben; die Aufspaltung in Kosinus- und Sinusreihe ist nicht
eindeutig. Maßgeblich ist die Konsistenz mit Gl. (36)–(38), insbesondere
c_θ,bl = Σ (nB/r)·[Φˢₙ cos(nBf) − Φᶜₙ sin(nBf)]. Bei umgekehrtem Vorzeichen von Φˢ ist die
periodische Tangentialgeschwindigkeit spiegelverkehrt und die Mittelfläche läuft in die falsche
Richtung, ohne dass die Iteration divergiert.

**4.3 Die Euler-Konsistenz ist eine Normierung, keine Prüfung.**
Die Belastungsverteilung wird so normiert, dass ihr Integral über m̂ ∈ [0,1] exakt eins ergibt,
und dann mit rC̄θ,ein = E/ω skaliert. Der Nutzer gibt nur die **Form** der Belastung vor, nie
ihren Betrag; die Bilanz ist damit strukturell erfüllt.
→ **Diese Normierung übernehmen.** Die im Fahrplan geforderte Assertion wird erst zwingend,
sobald spannweitig veränderliche Arbeit zugelassen wird (Abschnitt 5.1).

**4.4 Die Normierung schreibt das vorgegebene Spannweitenverhältnis um.**
Nabe und Kranz werden **einzeln** auf Integral eins skaliert, die Spannweiteninterpolation ist
eine Konvexkombination und erhält das. Folge: aus einem vorgegebenen Nabe-Kranz-Verhältnis der
Spitzenwerte von 1:2 wird tatsächlich **1:1,22**. Das ist nicht nur die Festlegung der
Arbeitsverteilung — die vorgegebene Belastungsform selbst wird stillschweigend umskaliert.

**4.5 Die inneren Differenzen sind schwächer als angegeben.**
Der Aufsatz nennt durchgehend zweite Ordnung. Tatsächlich verwendet der innere Gradient die
Zweipunktform (v₊−v₋)/(ξ₊−ξ₋) ohne den v_i-Term, die auf nicht-äquidistantem Gitter nur erster
Ordnung ist — und das ξ-Gitter ist zonenweise verschieden mit Sprüngen **genau an Vorder- und
Hinterkante**. Die Randformel ist dagegen die exakte Lagrange-Ableitung und genuin zweiter
Ordnung; der Rand ist damit genauer als das Innere. Die zweiten Ableitungen sind zweifach
angewandte erste, nicht kompakte Stencils: fünf Knoten Träger, gerade und ungerade Knoten
entkoppelt, Mischterm unsymmetrisch.
→ Der Aufsatz erklärt die gemessene Konvergenzordnung 1,79 mit der wachsenden Zahl der
Harmonischen. Das ist plausibel, aber nicht notwendigerweise die ganze Erklärung. **Für uns:
kompakte Stencils verwenden und die Ordnung selbst nachmessen.**

**4.6 Die spannweitige Glättung von f schränkt den Lösungsraum ein.**
In jeder Iteration wird δf über die Spannweite durch ein Polynom 3. Ordnung und das
aktualisierte f durch ein Polynom **6. Ordnung** ersetzt. Im Aufsatz nicht erwähnt. Für
Francis-Fälle mit konstanter Arbeit harmlos; für stark spannweitig veränderliche Belastung
— unser Zielfall — kann eine f-Verteilung, die kein Polynom 6. Grades ist, gar nicht
herauskommen.
→ **Durch ein formerhaltendes Verfahren ersetzen**, etwa Tikhonov-Regularisierung der zweiten
Ableitung.

**4.7 Die NURBS-Kurven gehen nicht durch ihre Kontrollpunkte.**
Nachgerechnet: die Dickenkurve erreicht nur **84 %** des vorgegebenen Maximums, die
Kranzbelastung 92 %. Die Gewichtung `[1 10 10 10 1]` bewirkt das nicht — auf der mittleren
Knotenspanne kürzen sich die aktiven Gewichte heraus; sie steuert nur die Steilheit an Vorder-
und Hinterkante.
→ Für Phase 5 entscheidend: Kontrollpunktwerte sind **Formhebel, keine physikalischen Größen**.
Entweder interpolierende Darstellung wählen oder die Kontrollpunkte vorab auf die Zielwerte
lösen. Sonst ist der im Fahrplan versprochene Vorteil — „Parameter reduzieren sich auf
physikalisch interpretierbare Größen" — nicht eingelöst.

**4.8 Normierungen von Dicke und Meridiankoordinate.**
t_n ist auf **eine einzige skalare** Bezugslänge für alle Spannweiten bezogen, und m̂ ist eine
ξ-normierte, spannweitenunabhängige Koordinate — **nicht** die Bogenlänge der jeweiligen
Stromlinie. Die abweichende Lesart ist naheliegend und falsch.

**4.9 Stille Begrenzer.** rC̄θ wird bei der Integration bei null abgeschnitten — eine
Belastungsverteilung mit negativen Abschnitten wird lautlos verstümmelt statt zurückgewiesen.
Mittlere und periodische Geschwindigkeit werden skaliert, sobald in der
Charakteristikenintegration Rückströmung droht. Fällt ein Skalierungsfaktor unter 1, ist das ein
Konvergenzwarnsignal und muss sichtbar sein, nicht stillschweigend hingenommen werden.

**4.10 Zwei harte Auslegungsgrenzen** sind zu übernehmen: Blockage Bf < 0,20 im Schaufelgebiet,
und eine Hinterkante, die dicker ist als der Meridianabstand des letzten Gitterintervalls.

**4.11 Die Randbedingung an Nabe und Kranz — KORRIGIERT 13.08.2026.**
Ursprünglich hier notiert als „∂(rV_θ)/∂n = ∂f/∂n = 0 an beiden Berandungen", nach Yang 2019.
**Das ist der Sonderfall, nicht die Bedingung.** HT84 Teil II Abschnitt 2.2 leitet die allgemeine
Form her (Gl. 21/22): eine Beziehung zwischen ∂f/∂r und ∂f/∂z an der Wand, in der ∂rV̄_θ/∂r und
∂rV̄_θ/∂z auftreten. Auf ∂f/∂r = 0 reduziert sie sich **nur, wenn ∂rV̄_θ/∂r an der Wand
verschwindet** — dem Freiwirbelfall. Für spannweitig veränderliche Belastung gilt die allgemeine
Form.
Außerdem ist es **keine Zusatzforderung, sondern eine Folge** der Wandbedingung V_r = 0, die sich
in einer konvergenten Rechnung von selbst einstellt; explizit erzwungen wird sie laut HT84 „to
shorten computing time and prevent divergence".
→ Gehört damit als **Stabilisierung in den Löser**, nicht als Assertion in die Eingabeprüfung.
Einzelheiten und Wortlaut: `GLEICHUNGSABGLEICH.md`, Ergebnis 4.

---

## 5. Die Einschränkungen — und wo genau sie sitzen

Die Autoren benennen drei Annahmen selbst als das, was „den Entwurfsraum begrenzt und den
breiten Einsatz verhindern kann". Für uns sind sie der Entwicklungsanteil.

**5.1 Konstante Arbeit über die Spannweite.** Sitzt an drei Stellen: rC̄θ,ein = E/ω als
**Skalar** über die ganze Spannweite; rC̄θ,aus ≡ 0 erzwungen; die normierungserhaltende
Spannweiteninterpolation (4.3/4.4). Aufzuheben durch eine vorgegebene Spannweitenverteilung
E(η) mit rC̄θ,ein(η) und rC̄θ,aus(η) als Eingabe — unter der Nebenbedingung aus 4.11. Ab dann
ist die Euler-Assertion **verpflichtend**.

**5.2 Drallfreier Austritt.** Steckt in derselben Annahme rC̄θ,aus = 0, ist aber von 5.1 zu
trennen: auch bei konstanter Arbeit kann Restdrall gewollt sein.

**5.3 Stoßfreie Eintrittskante.** Über λ = 0 an der Vorderkante gesetzt, Kutta analog an der
Hinterkante. Das ist eine Eigenschaft der vorgegebenen Belastungskurve, nicht des Codes — die
Randbedingung ist also bereits parametrisch offen.

**5.4 Francis-Spezialisierung der Randbedingungen — Präzisierung gegenüber dem Fahrplan.**
Die Eintrittsrandbedingung der mittleren Strömung ist eine gleichförmige **radiale**
Geschwindigkeit über eine Zylinderfläche konstanten Radius. Für ein axiales Laufrad, wo der
Eintritt ein Kreisring bei konstantem z ist, ist das unbrauchbar.
**Aber:** in der allgemeinen Fassung ist die Randbedingung nicht Francis-spezifisch — Yang 2019
fordert an Ein- und Austritt nur eine vorgegebene Normalkomponente V_∞·n̂, für einen Kreisring
also V_z(r). Die Spezialisierung liegt in der **Implementierung**, nicht in der Methode. Das ist
ein Umbau, kein Forschungsthema.

**5.5 Die eigentliche axiale Schwierigkeit liegt woanders.** Yang 2019 benennt sie allgemein:
aus ∂f/∂s = (V_θ − ωr)/(r·V_s) folgt bei kleinem Radius und kleiner Meridiangeschwindigkeit,
dass „the convergency problem is inevitable"; Gegenmittel ist eine V_θ-Verteilung, die der
Umfangsgeschwindigkeit folgt. Das ist der Nabenschnitt einer Kaplan- oder Rohrturbine.
→ **Diese Prüfung gehört als ∂f/∂s-Abschätzung schon in die Vorauslegung (Phase 1), nicht erst
in Phase 4.** Sie ist billig und verhindert, dass eine nicht konvergierbare Auslegung überhaupt
in den Solver geht.

**5.6 Ersetzbar, nicht kritisch:** die Meridiankanalerzeugung nach Bovet. Für uns kommt die
Kontur ohnehin aus Phase 1.

---

## 6. Testfallbasis

### 6.1 Der mitgelieferte Treiberfall ist nicht der publizierte Validierungsfall

Wer `Design_Turbine_Francis.m` unverändert rechnet und mit Abschnitt 3.2 des Aufsatzes
vergleicht, vergleicht zwei verschiedene Maschinen.

| | Treiberfall (Code) | Validierungsfall (Aufsatz) |
|---|---|---|
| n_q | **0,2396** (gerechnet) | **0,338** |
| P_hyd | **148,75 MW** (gerechnet) | **156,6 MW** |
| Schaufelzahl | 13 | 16 |
| Auflösung R | 5 (33 Knoten) | 6 (65 Knoten) |
| Stapelung | 16° Schrägung | quadratisch, Δf = 8,2° Kranz gegen Nabe, mittlere Schrägung 20° |

Treiberfall vollständig: Q = 40,0 m³/s, H = 380,0 m, 60 Hz, 14 Pole → n = 514,29 min⁻¹,
ω = 53,856 s⁻¹.
Belastung λ, Kontrollpunkte (normierte Meridiankoordinate → Wert):
Nabe `[0,00 0,02 0,50 0,98 1,00] → [0,00 0,75 0,70 0,55 0,00]`;
Kranz `[0,00 0,10 0,55 0,90 1,00] → [0,00 1,30 1,50 0,40 0,00]`.
Dicke t_n/c̄: Nabe `[0,000 0,015 0,180 0,700 1,000] → [0,000 0,046 0,104 0,064 0,010]`;
Kranz `[0,000 0,015 0,220 0,660 1,000] → [0,000 0,040 0,096 0,060 0,008]`.
NURBS-Ordnung 3, Knotenvektor `[0 0 0 0,25 0,75 1 1 1]`, Gewichte `[1 10 10 10 1]`.
Die Nullwerte an beiden Enden sind stoßfreie Zuströmung und Kutta-Bedingung.
**Wegen 4.7 sind diese Werte Formhebel, keine erreichten Belastungswerte.**

Q, H und ω des Validierungsfalls nennt der Aufsatz nicht; sie rekonstruieren sich nur bis auf
eine Einparameterfamilie (60 Hz, ganzzahlige Polzahl):

| z_p | n [min⁻¹] | H [m] | Q [m³/s] | Kontrolle |
|---|---|---|---|---|
| 12 | 600,00 | 333,20 | 48,02 | n_q = 0,338 / 156,6 MW |
| 14 | 514,29 | 294,54 | 54,33 | n_q = 0,338 / 156,6 MW |
| 16 | 450,00 | 264,70 | 60,45 | n_q = 0,338 / 156,6 MW |

Für den Geometrievergleich unerheblich — Kontur und Schaufelform hängen nur von n_q ab, die
Größe folgt aus R₂ₑ = (Q/(π·q₂ₑ(n_q)·ω))^(1/3). Nur für Absolutmaße oder Drücke muss die Zeile
festgelegt werden.

**Nicht rekonstruierbar:** die Belastungs- und Dickenkontrollpunkte des Validierungsfalls
(„ähnlich Abbildung 2"). Eine quantitative Reproduktion der Abbildungen 9, 14 und 15 ist damit
ausgeschlossen.

### 6.2 Konsequenz: das Abnahmekriterium von Phase 0 wird ersetzt

Das ursprüngliche Kriterium — „der publizierte Francis-Fall ist als Datensatz rekonstruiert" —
ist aus der Quelle nicht erreichbar. An seine Stelle tritt ein zweigliedriger Anker:

1. **Zahlengleichheit gegen den Treiberfall**, gerechnet mit dem GPL-Code als Orakel. Das ist
   der scharfe Test der eigenen Implementierung, und er ist vollständig spezifiziert.
2. **Francis-99** als physikalischer Validierungsfall für Phase 7: offene Geometrie, Netz,
   Druck- und LDA/PIV-Messdaten unter CC0 auf DataverseNO, DOI 10.18710/HKQ2RF (Workshop 1),
   10.18710/WLBL7M (2), 10.18710/XNWZIC (3). Testfallberichte liegen als
   `Literatur/53…56_*` vor. Das ist besser als die ursprüngliche Zielmarke, weil dort **Messung**
   statt nur CFD dahintersteht.

### 6.3 Kennwerte als Abnahmemarken

Gitterkonvergenz (Tabelle 1 des Aufsatzes, i7-4810MQ, 3,8 GHz, ein Kern):

| Auflösung R | 4 | 5 | 6 | 7 |
|---|---|---|---|---|
| Spannweitenknoten 2^R+1 | 17 | 33 | 65 | 129 |
| Diskretisierungsfehler [%] | ≈4 | ≈1,5 | ≈0,5 | ≈0 |
| Rechenzeit [min] | 0,051 | 0,154 | 1,06 | 13,4 |

Konvergenzordnung aus Richardson-Extrapolation **k₃ = 1,79** (siehe 4.5). Iterative Konvergenz
rund **25 Iterationen**, Abbruch bei |Δf|_L2 < 0,1° und |ΔC/C|_L2 < 0,1 %. Relaxationsfaktor
φ_f nach Gl. (40), typisch ≈ 0,5; periodische Geschwindigkeit von φ_c = 0,5 auf 1,0 bis zur
zehnten Iteration.

Validierung gegen ANSYS CFX 19.2, k-ω-SST, stationär, ein Schaufelkanal, 8,54 Mio. Elemente,
mittleres y⁺ = 15,1:

| Größe | Ergebnis |
|---|---|
| Geschwindigkeitsfelder C, C_r, C_z, C_θ | qualitativ gute Übereinstimmung |
| größte Abweichung | C_z am Kranz überschätzt (Reibungsfreiheit) |
| Δp über der Schaufel | **12 %** mittlerer relativer Fehler |
| Drehmoment | **3 %** |
| energetischer Wirkungsgrad (CFD) | **97,8 %** — ohne Leitapparat, Radseitenreibung, Spaltverluste |
| Rechenaufwand CFD zu Inversverfahren | **≈ 7000 : 1** |

Systematik des Δp-Fehlers: Unterschätzung auf den ersten 8 % der Sehne (kein Staupunkt wegen
unendlich dünner Schaufeln), Überschätzung bei 0,20 < m̂ < 0,40 besonders nahe dem Kranz. Die
symmetrische Aufteilung p± = p̄ ± ½Δp ist zu grob: laut Navier-Stokes ist der Druckabfall
saugseitig größer als der Anstieg druckseitig.

---

## 7. Kavitation — Thema C3, präzisiert

Die Ausgangslage bleibt: **σ ist nicht aus der Druckverteilung des Inversverfahrens abzuleiten.**
Yang 2019 bestätigt das unabhängig („there are issues related to the lack of a physical model of
cavitation"); σ und IEC-Bezug kommen in den Übersichtsarbeiten überhaupt nicht vor, alle
quantitativen Aussagen stammen aus zweiphasiger CFD, Modellversuch oder NPSH.

**Neu sind vier CFD-freie Vorfilter**, brauchbar zur Vorauswahl, nicht als Ersatz:

1. **Richardson-Zahlen Ri_ω, Ri_c nach Balje** mit dem Kriterium Ri > 0 — rein kinematisch aus
   dem Inversfeld auswertbar.
2. **C_p auf der Saugfläche** über den reduzierten statischen Druck.
3. **Ort und Höhe des Belastungsmaximums** — Regel: Maximum vom Niederdruckgebiet wegschieben.
4. **Cziberes Konturgeschwindigkeit** (Gl. 4.36) — siehe Abschnitt 8. Das ist der stärkste der
   vier, weil er endliche Dicke enthält und eine Staupunktaussage macht.

Auslegungsregeln zur Kavitation (Water 2023): nabenseitig aft-loaded, kranzseitig fore-loaded an
der Eintrittskante, umgekehrt am Austritt, positives Stacking — **im Widerspruch zur
Wirkungsgradempfehlung derselben Zusammenfassung.** Der Zielkonflikt ist real und gehört als
solcher in Phase 9, nicht als feste Regel in Phase 5.

**Warnung zur Stapelung:** die beiden Übersichtsarbeiten verwenden **widersprüchliche
Vorzeichenkonventionen** für den Lean (in Water 2023 heißt „positiv" auf S. 10 „Nabe voraus", auf
S. 14 „gegen die Drehrichtung"). Kein Lean-Zahlenwert darf ohne Konventionsprüfung übernommen
werden. Lean ist Designvariable in Phase 9, nicht in Phase 5 zu fixieren.

---

## 8. Czibere als Nachbereitung — belastbar und ankoppelbar

Die Gleichungen 5.17–5.23 liegen vollständig vor (`_phase0/auswertung_czibere_kennlinie.md`).
Die OCR-Ebene des Scans ist für Formeln unbrauchbar; die Gleichungen wurden aus dem
300-dpi-Faksimile abgelesen und anschließend **algebraisch gegengeprüft**: 5.20, 5.21 und 5.23
wurden aus 5.15–5.19 unabhängig hergeleitet und stimmen term- und zeichengenau. Fünf
Konsistenzprüfungen, alle exakt.

**Drei Befunde:**

1. **Die drei Gleichungssysteme sind rein geometrisch.** (5.12)–(5.14) teilen eine Systemmatrix
   mit drei rechten Seiten — eine LU-Zerlegung, drei Rücksubstitutionen. Von der
   Auslegungsströmung wird nichts gebraucht; Betriebspunkt und Zuströmwinkel kommen nachgelagert
   über ϰ und φ̄ hinein. Die Kennlinienauswertung ist damit reine Nachbereitung und rechnerisch
   billig.
2. **Die Ankopplung entfernt Cziberes eigene größte Näherung.** In der 2. Hauptaufgabe muss er
   die Skelettlinie durch die Symmetrielinie ersetzen, weil sie bei vorgegebenem Rad unbekannt
   ist — er benennt das selbst als schwerwiegendste Näherung. Unser Inversverfahren liefert die
   Mittelfläche exakt. Die übrigen Eingänge (Dicke normal zur Mittelfläche, Stromflächen r(σ),
   Breite b(σ), Schaufelzahl) sind genau die Ausgabe des Inversverfahrens. Zu bauen ist ein
   Abbildungsmodul nach Gl. (3.3) — Standardgeometrie.
3. **Czibere kann etwas, was das Inversverfahren nicht kann.** Er rechnet mit **endlicher
   Dicke** (Quellbelegung) und gibt in Gl. (4.36) eine **Konturgeschwindigkeit** an, inklusive
   der Aussage, dass sie im Nasenpunkt bei stoßfreier Zuströmung null ist. Damit ist im
   2D-Schnitt eine Saugspitzenbewertung möglich, die dem Inversverfahren wegen der unendlich
   dünnen Schaufeln verwehrt ist.

**Was G₀, G_ϰ, G_φ leisten:** sie ersetzen einen empirischen Minderleistungs- oder Abwindfaktor.
In ihnen steckt die volle Gitterwirkung inklusive endlicher Schaufelzahl, Staffelung,
Teilungsverhältnis und Breitenänderung. Das ist der Gewinn gegenüber der reinen Euler-Rechnung.

**Nutzung für das Inzidenzrisiko:** Das Inversverfahren legt die Vorderkante über verschwindende
Belastung stoßfrei aus. Gl. (5.19)/(5.20) ist die unabhängige Gegenprobe — aus der **fertigen**
Geometrie die drei Konstanten rechnen und prüfen, ob φ̄* den Auslegungspunkt trifft. Trifft es
nicht, ist die Vorderkantenbehandlung fehlerhaft, und zwar **ohne CFD** feststellbar. Gl. (5.21)
liefert zusätzlich φ̄_d, den Punkt drallfreier Abströmung; der Abstand φ̄* ↔ φ̄_d ist eine
Auslegungsgüte-Kennzahl.

**Drei harte Grenzen, zu dokumentieren statt zu umgehen:** keine radiale Kopplung — die
Teilkanalgeometrie des Auslegungspunkts wird eingefroren, die Konstruktion ersetzt das radiale
Gleichgewicht; keine Verluste — ψ̄_th ist die Euler-Druckzahl; kein Ablösekriterium — die Gerade
extrapoliert unbegrenzt. Für ein axiales Laufrad mit stark veränderlicher Spannweitenbelastung
ist die erste Grenze im Teillastbereich die ernsteste.

**Lücke:** die „Parallelschaltung" der Teilkanäle steht in **einem Satz ohne Formel**; der
Aufsatz enthält kein Zahlenbeispiel und keine gezeichnete Kennlinie. Der Summationsalgorithmus
ist selbst festzulegen (Vorschlag in `_phase0/auswertung_czibere_kennlinie.md`, Abschnitt 3.4,
als Interpretation gekennzeichnet).

---

## 9. Korrekturen am bisherigen Stand

| Bisher | Korrektur | Quelle |
|---|---|---|
| Phase 5: „für Francis wurde in der Graz-Praxis NACA-0006 verwendet, siehe Bodner" | **Nicht gedeckt.** Bodner nennt nur „4-ziffrige NACA-Profile" mit m = 0, also symmetrische NACA-00xx; Dickenverhältnisse werden nirgends angegeben, im Verifikationsfall wurde die Dicke als 4-Punkt-Bézier von Hand gesetzt | `_phase0/auswertung_bodner2013.md` |
| „Daneshkhah & Zangeneh 2010" | richtig ist **Daneshkah** | Crossref, Titelseite |
| Borges: „A three-dimensional inverse **design** method for turbomachinery" | Verlagstitel ohne „design": **„A Three-Dimensional Inverse Method for Turbomachinery"**. Konferenzfassungen 1989 (89-GT-136/137) heißen „**in** Turbomachinery" | Crossref, ASME |
| AGARD-AG-220 „noch fehlend" | **beschafft**, `Literatur/01_Scholz_1977_…pdf`. Der echte Dateihost ist `publications.sto.nato.int`, nicht `www.sto.nato.int` | `_phase0/beschaffung_frei.md` |
| MATEC 2022 als axialer Vergleichsfall | **Als Verifikationsfall unbrauchbar** (Abschnitt 10) | `_phase0/auswertung_matec2022_axial.md` |
| Francis-99 über `www.francis-99.org` | Domain löst nicht mehr auf; Daten vollständig offen auf **DataverseNO unter CC0** | `_phase0/beschaffung_frei.md` |

**Weitere Fallen, die beim Weiterarbeiten Zeit kosten:**

- Crossref führt bei ASME 90-GT-198 den zweiten Autor als „**Hawthrone**" — wer korrekt sucht,
  findet das Paper in Metadaten-APIs nicht.
- Zangeneh publizierte bis etwa 1990 als **Zangeneh-Kazemi**. Seine Cambridge-Dissertation
  (1989, PhD.15514) ist katalogisiert, aber gesperrt und ausdrücklich nur für „private study and
  non-commercial research" freigegeben — **für dieses Projekt rechtlich nicht tragfähig**.
- Bodners Thomann- und Akgün-Matrizen sind mit `[1, n_q, n_q², …]` beschriftet, die zugehörigen
  Diagramme laufen aber über **n_s**. Ungeprüft übernommen ergibt das ein um etwa Faktor 3
  falsches Laufrad. Thomanns Umrechnungsfaktor 3,652 ist kein Wirkungsgrad, sondern
  **metrische PS statt kW**: √(9,81/0,7355) = 3,652.

---

## 10. Konsequenzen für die Phasen

**Phase 1.** Bovet 1963 liegt vor (`Literatur/50_Bovet_1963_…pdf`), hat aber **keine Textebene**
— die Konstruktionsvorschrift muss abgetippt werden. Gegenprobe gegen die digitalisierten
Bodner-Anhalte ist möglich, weil die Umrechnung gesichert ist:

> **n_q,Bodner = 157,8 · n_q,ref** — aus n_q,ref = ω·√(Q/π)/(2gH)^(3/4) und
> n_q,dim = n[min⁻¹]·√Q/H^(3/4) folgt der Faktor (2π/60)·π^(−1/2)·(2g)^(−3/4) exakt.

Bodners Verifikationsfall n_q = 38,25 entspricht damit n_q,ref = 0,2424, sein Gültigkeitsbereich
26…80 dem Bereich 0,165…0,507. Der Leguizamón-Treiberfall liegt bei 0,2396 — praktisch dieselbe
Maschinenklasse, also eine echte Kreuzprüfung.
Streuband als Maßstab für das Abnahmekriterium (bei n_q = 38,25): Durchmesser ±10 %, Kanalhöhe
b₄ 44,75 %, Schaufellänge Faktor 2,4 zwischen den Anhalten.
**Offene Lücke: eine Schaufelzahl-Korrelation existiert nicht** — weder bei Bodner noch sonst;
die Schaufelzahl bleibt Vorgabe.
**Neu aufzunehmen:** die ∂f/∂s-Abschätzung aus 5.5 als Konvergenz-Vorprüfung.

**Phase 2.** Skaleninvarianztest zuerst (Abschnitt 3). Kompakte Stencils statt zweifach
angewandter erster Ableitungen (4.5).

**Phase 3.** Ruht nach dem Ausfall von MATEC allein auf **Schlichtings Abwindtafeln**
(VDI-FH 447). Deren Beschaffung ist damit von „nützlich" auf **hoch** gestiegen.

**Phase 5.** Parametrisierung ist **Dreisegment, nicht NURBS**: Knickpunkte N_C und N_D,
Steigung SLOPE des Mittelsegments, Belastung DRVT an der Vorderkante. Angegebene Bereiche
(SLOPE = 30°, N_C = 0,2–0,3, N_D = 0,7–0,8) gelten **ausdrücklich nur für Pumpen**;
Turbinenwerte werden nicht genannt. Kein Hinterkantenparameter — konsistent damit, dass die
Euler-Normierung ihn festlegt. Praxis-Parameterzahlen 5 bis 17, meist unter 10.
Dazu die Nebenbedingung aus 4.11 und die Kontrollpunktfalle aus 4.7.

**Phase 6.** Weder Bodner noch die beiden Übersichtsarbeiten enthalten ein Verlustmodell —
klares Negativergebnis. Bodner liefert nur das Auswerteschema (Totaldruckdifferenzen über
Leitapparat, Laufrad, Saugrohr, mit doppelter Wirkungsgradberechnung als billiger Assertion) und
das **p_histo-Kriterium**: das 0,5-%-Flächenquantil des Schaufelwanddrucks aus der CFD ersetzt
die netzabhängige Saugspitze in σ. **Denton bleibt nötig.** Größenordnung, die die
Bewertungskette auflösen muss: 0,3–1 % Gewinn im Nennpunkt, bis +9,2 % bei 40 % Leistung.

**Phase 7.** Anker ist Francis-99 (6.2). Die Ausgabe **nicht** über das Punktnetz des
Referenzcodes führen — dort wird z gespiegelt, ohne θ gegenzuspiegeln (Determinante −1, also
Händigkeitswechsel), dazu Ausdünnung, 25 % Überstand und eine 2000-Zeilen-Grenze. Stattdessen
(r,z), f, t_θ und die Schaufelgrenzen übernehmen: Druck- und Saugseite liegen auf demselben
(r,z)-Gitter und unterscheiden sich nur in θ — das ist bereits die `.rtzt`-Struktur.

**Phase 8.** Der Umbau der Randbedingungen (5.4) ist benanntes Arbeitspaket; die
Konvergenzschwierigkeit am Nabenschnitt (5.5) ist das eigentliche Risiko.

---

## 11. Beschaffung

### 11.1 Beschafft

| Datei | Werk |
|---|---|
| `01_Scholz_1977_Aerodynamics-of-Cascades_AGARD-AG-220.pdf` | 620 S., schließt die alte Fehlliste |
| `50_Bovet_1963_…pdf` | S. 47–70 vollständig, **ohne Textebene** |
| `51_Daneshkah_Zangeneh_2010_…pdf` | Belastungsverteilung und Stapelung, Phase 5 |
| `52_Wang_2019_…pdf` | Pump-as-Turbine, 3D-Inversdesign |
| `53…56_*` | Francis-99: drei NTNU-Testfallberichte und Energies-Review 9 (2016) 74 |
| `57_TanHawthorne_1993_NASA-CR-192957_…pdf` | begründet die r·c̄_θ-Vorgabe |
| `58_Dang_1983_MIT-GTL-173_…pdf` | nichtlineares 2D-Entwurfsverfahren derselben Gruppe |
| `59_Yang_1991_MIT-PhD_…pdf` | **vollständige Herleitung**, Clean-Room-Grundlage neben dem CC-BY-Aufsatz |

Yang 1991: Weiterverbreitung nicht gestattet, interner Projektgebrauch unproblematisch.

### 11.2 Zu bestellen — TIB Hannover (DE-89)

**Bestellung 1 — Herleitungsbasis:**

| Signatur | Heft | Deckt ab | Prio |
|---|---|---|---|
| `ZO 4532` | J. Turbomach. **112(3)**, S. 346–361 | Borges Teil I **und** Teil II | hoch |
| `ZS 4835/A` | J. Eng. Gas Turbines Power **106(2)**, S. 346–365 | Hawthorne Teil I **und** Tan Teil II | hoch |
| `ZO 858` | Int. J. Numer. Methods Fluids **13(5)**, S. 599–624 | Zangeneh 1991 | mittel |

Borges Teil I ist der wichtigste Titel: inkompressibel bei beliebiger Meridiangeometrie, näher
an unserem Fall als Zangeneh, und eine Hälfte des dokumentierten Widerspruchs. Tan Teil II
(Ringgitter) ist wegen des axialen Falls vom vierten auf den zweiten Rang gestiegen.

**Bestellung 2 — Verifikationsdaten Phase 3:**

| Signatur | Werk | Prio |
|---|---|---|
| `ZS 1750(447)` | Schlichting, VDI-FH 447 (1955), mit Anhang „Gitter-Abwindtafeln" | **hoch** |
| `ZS 1750(442)` | Scholz, VDI-FH 442 (1954), Teil II | mittel |
| *zu klären* | Krüger, Ing.-Arch. **26** (1958), S. 242–267 | mittel |

Die TIB-Signatur für *Ingenieur-Archiv* ist **nicht verifiziert** — Bestand wahrscheinlich
(Czibere kam aus derselben Zeitschrift), vor der Bestellung nachsehen. Alternativ Springer.

**Nicht bestellen: ASME 90-GT-198.** Konferenzvorfassung von Zangeneh 1991 und darin enthalten;
zugleich der einzige Titel ohne gesicherten Bibliotheksweg (lose ASME-GT-Papiere unter
`Z 457(<Jahr>-GT-…)`, für 1990 kein Katalogsatz auffindbar).

**Nicht verifiziert:** aktuelle subito-Tarife, ASME- und Wiley-Einzelpreise (Seiten liefern 403,
404 bzw. 402). Für eine gewerbliche Bestelladresse gilt die höhere Nutzergruppe mit
Urheberrechtsabgabe.

### 11.3 Kostenpflichtig geblieben, nachrangig

Leguizamón u. a. 2017 (Kavitation in Kaplan-Turbinen, ASME JFE 139, 061301) — EPFL Infoscience
führt nur Metadaten, Unpaywall meldet fälschlich einen Volltext. Trivedi u. a. 2013
(J. Fluids Eng. 135, 111102).

### 11.4 Neu auf die Liste

Aus den Literaturverzeichnissen der Übersichtsarbeiten, für die beiden offenen Fragen:

- **Watanabe & Harada 1999**, „Suppression of Secondary Flows in a Turbine Nozzle with
  Controlled Stacking Shape and **Exit Circulation** by 3D Inverse Design Method", ASME Turbo
  Expo — der einzige gefundene Titel, der gesteuerte Austrittszirkulation nennt, also die
  Aufhebung von 5.1/5.2 betrifft.
- **Zangeneh, Goto, Harada 1999**, Proc. IMechE C 213, 27–42 — die Quelle der
  Parametrisierung N_C/N_D/SLOPE/DRVT, damit Pflicht für Phase 5.
- **Boselli & Zangeneh 2011** (axiale Turbinen) und **Maillard & Zangeneh 2014** (Axiallüfter mit
  Spalt) — die einzigen axialen 3D-Inversdesign-Arbeiten in den Verzeichnissen.
- Frei und sofort holbar: **Ma u. a. 2019** (Energies 12, 307) mit einer
  7-Variablen-Dreisegment-Parametrisierung samt Suchraum — direkte Vorlage für Phase 5 und 9;
  Kerschberger & Gehrer 2010 (IOP); Wu 1952 (NACA-TN-2604).

---

## 12. Offene Punkte

1. **Erste Zielmaschine** — axial oder diagonal. Der diagonale Fall ist der Heimatfall des
   Verfahrens und hat mit Francis-99 einen Validierungsanker; der axiale ist das eigentliche
   Projektziel, aber der empfindlichere Grenzfall (5.4, 5.5) und hat nach dem Ausfall von MATEC
   keinen publizierten Vergleichsfall.
2. **Summationsalgorithmus der Czibere-Parallelschaltung** — festzulegen.
3. **Konvergenzordnung** — ob 1,79 allein aus der Harmonischenzahl folgt oder aus den
   Differenzenformeln mit (4.5). Klärt sich, sobald die eigene Implementierung mit kompakten
   Stencils vermessen wird.
4. **Händigkeit des Referenzexports** — gegen die publizierten Renderings zu prüfen, falls das
   Punktnetz doch als Orakel für die Geometrie dienen soll.
