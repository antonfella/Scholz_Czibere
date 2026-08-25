# Auswertung: MATEC 2022 – Hydraulic Design of an Axial Runner Using Classical Methods and CFD Simulation

## Bibliografische Angabe

**Hlbočan, P.; Murgašová, M.; Csuka, Z.; Varchola, M. (2022):**
*Hydraulic Design of an Axial Runner Using Classical Methods and CFD Simulation.*
MATEC Web of Conferences **369**, 01008 (2022).
Konferenz: 40th MDFMT & XXIII. AEaNMiFMaE-2022.
**DOI: https://doi.org/10.1051/matecconf/202236901008** (Kopfzeile jeder Seite)
Zugehörigkeit: (1) ZTS – Výskum a Vývoj, a.s., Dubnica nad Váhom, SK; (2) SjF STU Bratislava, SK (S. 1).
Korrespondenz: peter.hlbocan@ztsvav.eu (Fußnote S. 1).
Lizenz: CC-BY 4.0, Open Access (S. 1).
Umfang: 12 Seiten, 11 Abbildungen, 3 Tabellen (nur Gleichungstabellen), 15 Literaturstellen.

**Vorbemerkung zur Zitierweise:** Die gedruckten Seitenzahlen stimmen mit den PDF-Seiten überein (S. 1 … S. 12). Alle Angaben unten sind mit Seitenzahl belegt. Werte, die **nicht** im Aufsatz stehen, sind ausdrücklich als *„nicht angegeben"* markiert; von mir aus den Angaben **abgeleitete** Größen sind als *„abgeleitet"* gekennzeichnet und in einem eigenen Abschnitt gesammelt.

---

## 1. Klassisches Auslegungsverfahren

### 1.1 Verfahrensklasse

**Tragflügeltheorie am isolierten Profil mit Gitterkorrektur** – ausdrücklich **keine** Gittertheorie, **kein** Singularitätenverfahren, **kein** inverses Verfahren.

Belege:

| Aussage | Beleg |
|---|---|
| „Several hydraulic design methods have been developed based on simplified models of **two-dimensional flow of an ideal liquid using the theory of flow around aerodynamic (hydrodynamic) profiles**, for which experimentally determined courses of lift and drag coefficients are known." | S. 1, Abschn. 1 |
| „The measured lift and drag values refer to an **isolated airfoil** (obtained by measurements in wind tunnels), therefore it is necessary to apply **correction coefficients processed in the form of diagrams**, through which the lift coefficient of an isolated airfoil is corrected to a profile in an axial flow **blade cascade**." | S. 1, Abschn. 1 |
| Konkret angewandtes Verfahren: **„Voznesensky method"** („the hydraulic design of the new runner using the »classical« approach with the application of the Voznesensky method") | S. 5, Abschn. 2 |
| Auslegung auf mehreren **zylindrischen Stromflächen**: „The hydraulic design of blade profiles is usually realized on several **cylindrical surfaces** evenly distributed in the space of the runner (Fig. 3 right)." | S. 6, Abschn. 2.2 |
| „The calculation itself utilizes the **experimental results obtained in the wind tunnel on isolated profiles**." | S. 6, Abschn. 2.2 |
| Iterativer Ablauf: „The design itself is done **iteratively**." | S. 7, zu Fig. 6 |

Der Ablauf ist damit ein **direktes (analysierendes) Verfahren mit Zielvorgabe der Umfangskomponente**: Aus H, η_H und u folgt c_u2, daraus w_u∞, β_∞, β_e, Sehnenlänge l, Teilungsverhältnis t/l, Wölbung β*, Auftriebsbeiwert; iteriert wird über den Anstellwinkel δ.

### 1.2 Behandlung des Gittereinflusses

Der Gittereinfluss wird über **zwei getrennte Diagramm-Korrekturen** erfasst (S. 8, Abschn. zu Fig. 7):

| Korrektur | Symbol | Abhängig von | Wirkung | Beleg |
|---|---|---|---|---|
| Gitterkoeffizient („coefficient of cascade's impact") | **ξ = (c_z)₁/(c_z)** | relative Teilung **t/l** und Gitterstaffelungswinkel **β_e** | Umrechnung des Auftriebsbeiwerts im Gitter (c_z) auf den Beiwert des isolierten Profils (c_z)₁ | Gl. (11), S. 9; Diagramm Fig. 7 links, S. 8 |
| Anstellwinkeländerung | **Δδ** | relative Teilung **t/l** und Profilwölbungswinkel **β\*** | Ausgleich der Differenz endlicher/unendlicher Flügelstreckung im Gitter; geht in β_e = β_∞ + δ + Δδ ein | Gl. (15), S. 9; Diagramm Fig. 7 rechts, S. 8 |

Wertebereiche der abgedruckten Diagramme (Fig. 7, S. 8, aus der Grafik abgelesen):
- ξ-Diagramm: t/l von 0 bis 3, ξ von 0 bis ca. 2,5; Kurvenschar β_e = 10°, 15°, 20°, 25°, 30°, 35°, 40°, 45°, 50°, 60°, 80°.
- Δδ-Diagramm: β\* von 1° bis ca. 27°, Δδ von −0,5° bis ca. 4,5°; Kurvenschar t/l = 0,75; 0,8; 0,85; 0,9; 0,95; 1,0; 1,1; 1,2; 1,3; 1,4; 1,5; 1,7; 1,8; 1,9; 2,2.

**Wichtig:** ξ ist ausdrücklich der **Weinig-artige Gitterfaktor** in Diagrammform. Der Aufsatz nennt Weinig **nicht** namentlich; es wird nur „coefficient of cascade's impact ξ" gesagt (S. 8). Eine analytische Gitterlösung (konforme Abbildung, Singularitätenbelegung) wird **nicht** verwendet.

### 1.3 Behandlung der Umlenkung

Die Umlenkung wird **nicht** über eine Gitterströmungsrechnung, sondern über den **Wölbungswinkel β\*** aus der Euler-Gleichung rückgerechnet (S. 9, Tab. 2/3):

- Gl. (6): w_u∞ = u − c_u2/2 = u − g·H / (2·π·D·n·η_H)
- Gl. (7): β_∞ = arctan(c_m / w_u∞)
- Gl. (8)/(15): β_e = β_∞ + δ (+ Δδ)
- Gl. (9): l = φ_r·(D/2) / cos β_e  (Sehnenlänge aus **Schaufelspannwinkel φ_r**)
- Gl. (10): t/l = π·D / (z·l)
- Gl. (12): w_∞ = √(c_m² + w_u∞²)
- Gl. (13): β\* = [ g·H / (z·n·η_H) ] / (ξ·w_∞·l)   ← **Wölbungs-/Umlenkwinkel**
- Gl. (14): (c_z)₁ = [ 2·g·H / (z·n·η_H) ] / (l·w_∞) · 1,6/ξ
- Gl. (16)–(21): Kontrollrechnung des NACA-Profil-Auftriebs, induzierter Anstellwinkel δ_i = 57,3·(c_z)₁/(π·λ), δ_λ = δ_i + Δδ; **Iteration von δ bis (c_z) ≈ (c_z)₁** (S. 8 unten).

Ergebnisgrößen je Schnitt sind laut Text **l, β_e, m/l, t\*** (S. 9 unten); daraus werden die Profilkoordinaten auf den Stromflächen „B – A" (Fig. 3) berechnet. Die Umsetzung erfolgte in einem **Excel-VBA-Inhouse-Programm**, Export der Schnittkoordinaten als Textdatei in die CFD-Software (S. 9 unten).

### 1.4 Besonderheit des Falles

Das **Kaplan-Laufrad wurde als Axialpumpen-Laufrad ausgelegt** (Reversibilität): Die Turbinen-Auslegungsparameter wurden in **Pumpen-Betriebsparameter umgerechnet** und diese als Eingang der Gl. (1)–(21) verwendet (S. 5, Abschn. 2, letzte drei Absätze). **Die verwendeten Umrechnungsverhältnisse und die resultierenden Pumpen-Parameter (Q_Pumpe, H_Pumpe) werden nicht angegeben.** Das ist für eine Nachrechnung ein zentraler Mangel (siehe Abschn. 6).

---

## 2. Kennzahlen und Hauptabmessungen

### 2.1 Explizit im Aufsatz angegeben

| Größe | Wert | Beleg |
|---|---|---|
| Drehzahl n | **360 min⁻¹** | S. 4, Abschn. 2; S. 5 |
| Laufraddurchmesser D (Kammer) | **1100 mm** | S. 4, Abschn. 2; S. 5 |
| Auslegungs-Durchfluss Q (BEP) | **4,36 m³/s** | S. 5, Abschn. 2 |
| Auslegungs-Fallhöhe H (BEP, neu) | **8,2 m** | S. 5 |
| BEP-Fallhöhe der Ursprungsturbine | **10,75 m** | S. 5 |
| „Garantierte" Fallhöhe (CFD-Vergleichskurven Fig. 9, 10) | **6,7 m** | Bildunterschriften Fig. 9 (S. 11) und Fig. 10 (S. 11) |
| Fallhöhe des Modellversuchs (Fig. 11) | **5,23 m** | Bildunterschrift Fig. 11, S. 11 |
| Geforderter Wirkungsgrad bei Mindestdurchfluss | **≥ 87 %** | S. 4 |
| Geforderter Betriebsbereich (Fig. 2 links) | Q ≈ 1,6 … 5,3 m³/s, H ≈ 5,3 … 10 m (aus Diagramm abgelesen) | Fig. 2, S. 5 |
| Muscheldiagramm Ursprungsturbine, max. Wirkungsgradinsel | **92 %** (Isolinien 80/85/88/90/90,5/91/91,5/92 %) | Fig. 2 rechts, S. 5 |
| Statorteile (Leitapparat, Gehäuse, Saugrohr) | **unverändert gegenüber Originalturbine** | S. 5 |
| Maschinentyp | **Rohr-Kaplanturbine** („tubular Kaplan turbine"), doppelt reguliert | S. 4; S. 10 („specific position of the runner blades and the distributor vanes") |

### 2.2 Nicht angegeben — kritische Lücken

| Größe | Status |
|---|---|
| Spezifische Drehzahl n_q / n_s / n_b des Auslegungsfalls | **nicht angegeben** (die Definitionsgleichung n_b, Gl. (1) S. 6, ist zwar da, ein Zahlenwert aber nirgends) |
| Schaufelzahl z des Laufrads | **nicht im Text angegeben.** Aus Fig. 8 (S. 10) sind **4 Laufschaufeln** erkennbar (abgezählt); es steht nicht dabei, ob Fig. 8 das neue oder das ursprüngliche Laufrad zeigt. Leitschaufeln in Fig. 8: **ca. 16** (abgezählt, unsicher). |
| Nabenverhältnis d_n/D | **nicht angegeben** (nur die Schätzformel Gl. (5), S. 6) |
| Anzahl der Spannweitenschnitte | **nicht angegeben.** Die generische Prinzipskizze Fig. 3 links (S. 6, aus Ref. [3]) zeigt **5 Durchmesser D_B, D_D, D_S, D_C, D_A**; der Text sagt nur „several cylindrical surfaces" (S. 6) bzw. „streamline surfaces »B – A«" (S. 9). Für den konkreten Entwurf ist die Anzahl nicht genannt. |
| Sehnenlängen l je Schnitt | **nicht angegeben** |
| Teilungsverhältnis t/l je Schnitt | **nicht angegeben** |
| Staffelungswinkel β_e je Schnitt | **nicht angegeben** |
| Schaufelspannwinkel φ_r | **nicht angegeben** (nur Nomogramm Fig. 4, S. 7: φ_r = 40…90° über n_b = 0,3…2,1 für z = 2…6 plus „fi max"-Grenzkurve) |
| Hydraulischer Wirkungsgrad η_H der Auslegung | **nicht angegeben** („determined on the basis of diagrams compiled according to experimental data", S. 7) |
| Flügelstreckung λ in Gl. (21) | **nicht angegeben** |
| Modell-Laufraddurchmesser (Fig. 11) | **nicht angegeben** (nur „model size", S. 11) |
| Spaltweite Schaufelspitze/Kammer | **nicht angegeben** (Spalte werden nur allgemein in der Literaturdiskussion zu [15] erwähnt, S. 3) |

### 2.3 Abgeleitete Kennzahlen (von mir gerechnet — **nicht im Aufsatz**)

Aus n = 360 min⁻¹ = 6 s⁻¹, Q = 4,36 m³/s, H = 8,2 m, g = 9,81 m/s²:

| Größe | Definition | Wert | Bemerkung |
|---|---|---|---|
| n_b | Gl. (1), S. 6, n in s⁻¹ | **0,466** | liegt im Gültigkeitsbereich 0,33 < n_b < 1 von Gl. (2) |
| n_q | n[min⁻¹]·√Q / H^0,75 | **≈ 155 min⁻¹** | Turbinenbetrieb, BEP |
| n_s (metrisch) | n·√P[kW] / H^1,25 | **≈ 466** | mit **angenommenem** η = 0,92 → P ≈ 323 kW; η bei BEP wird im Aufsatz nicht genannt |

**Plausibilitätsprobe der klassischen Formelkette (wichtiger Befund):**
Setzt man die *im Aufsatz genannten Turbinen*-Parameter in Gl. (1)–(5) ein, ergibt sich
K_m = 0,386 → c_m = 4,89 m/s → d_n/D = 0,555 → **D = 1306 mm**.
Der Aufsatz gibt aber **D = 1100 mm** vor (S. 4). Die Abweichung von **+19 %** bestätigt, dass die Gleichungen (1)–(5) **nicht** mit den publizierten Turbinen-Werten gerechnet wurden, sondern mit den **nicht veröffentlichten, in Pumpenbetrieb umgerechneten** Werten (S. 5) — und dass D ohnehin durch die vorhandene Maschine festgelegt war. **Damit ist die Auslegungskette aus dem Aufsatz allein nicht nachvollziehbar.**

---

## 3. Profilfamilie

| Frage | Antwort | Beleg |
|---|---|---|
| Profilfamilie | **NACA** – ausdrücklich und mehrfach genannt („experimentally determined values (c_z) of a **NACA profile**", „the geometry (coordinates) of the designed **NACA airfoil**") | S. 8; Tab. 3 Überschrift, S. 9 |
| Konkrete NACA-Nummer / 4-stellig, 5-stellig, 6er-Serie? | **nicht angegeben** | — |
| Göttinger Profile / Kreisbogenprofile | **nicht verwendet, nicht erwähnt** | — |
| Dickenverteilung | Nur der **Parameter** relative Maximaldicke **t\*/l** wird als „selected parameter" genannt; **kein Zahlenwert, keine Verteilung über die Spannweite** | S. 8 unten; S. 9 unten |
| Wölbungsverteilung | Über **m/l** (max. Wölbung/Sehnenlänge) und **L\*/l** (Lage der max. Wölbung). Explizit verwendet: **L\* = 0,4·l**, d. h. **maximale Wölbung bei 40 % Sehnenlänge**, Gl. (19) ist als „(m/l)_40%" bezeichnet | Tab. 3, Gl. (18)/(19), S. 9 |
| Berechnung von m/l | m/l = sin²(β\*/2)/sin β\* − (1/20)·tan(β\*/5), Gl. (19) | S. 9 |
| Auftriebsanstieg | ∂c_z/∂δ = 0,079 − 0,037·(t\*/l), Gl. (17) — Gradient je **Grad** | S. 9 |
| Nullauftriebswinkel | δ₀° = −83,3·(m/l)·(0,74 + L\*/l), Gl. (18) | S. 9 |
| Auftriebsbeiwert c_z | Gl. (16): (c_z) = ∂c_z/∂δ · (δ_λ − δ₀); Vergleichswert (c_z)₁ aus Gl. (14) mit Faktor 1,6/ξ | S. 9 |
| **Zahlenwerte für c_z, δ, m/l, t\*/l, β\*** des ausgelegten Laufrads | **allesamt nicht angegeben** | — |

Fazit zu Punkt 3: Die **Methodik** der Profilerzeugung ist vollständig beschrieben (Gl. 16–21), die **konkreten Profildaten des ausgelegten Laufrads sind vollständig weggelassen**. Es wird kein einziger Zahlenwert für Dicke, Wölbung, Anstellwinkel oder Auftriebsbeiwert genannt.

---

## 4. Spannweitenverteilung des Dralls r·c_u

**Ergebnis: Freiwirbel (r·c_u = const über die Spannweite) — aber NICHT explizit in Worten gesagt; es muss aus den Gleichungen und aus Fig. 3 geschlossen werden.**

Herleitung aus den abgedruckten Angaben:

1. **Gl. (6), S. 9:** w_u∞ = u − c_u2/2 = u − g·H / (2·π·D·n·η_H).
   Mit u = π·D·n folgt daraus unmittelbar
   **c_u2 = g·H / (π·D·n·η_H) = g·H / (u·η_H)**, also **r·c_u2 = g·H / (2π·n·η_H) = const**,
   sofern H und η_H **für alle zylindrischen Schnitte gleich** angesetzt werden — genau das ist im Verfahren der Fall (H und η_H sind globale Eingangsgrößen, D ist die *lokale* Schnitt-Durchmesser-Variable, wie Gl. (9) und (10) zeigen).
   ⇒ **r·c_u2 = const ⇒ Freiwirbel.**
2. **Gl. (6) impliziert außerdem c_u1 = 0** (drallfreie Zuströmung im Pumpen-Auslegungsmodus), da w_u∞ = u − c_u2/2 dem Mittelwert aus w_u1 = u und w_u2 = u − c_u2 entspricht.
3. **Fig. 3 rechts (S. 6)** bestätigt das grafisch: Zirkulation **Γ = 0** vor dem Laufrad (Station 0), **Γ = Γ_z·z** hinter dem Laufrad (zwischen Station 2 und 3, als **eine** über den Radius konstante Größe eingezeichnet), **Γ = 0** hinter dem nachgeschalteten Leitrad (Station 5). Eine über die Spannweite konstante Gesamtzirkulation Γ ist gleichbedeutend mit r·c_u = Γ/(2π) = const.
   (Anmerkung: Die Reihenfolge Laufrad → Leitapparat in Fig. 3 bestätigt die **Pumpen**-Konfiguration, mit der ausgelegt wurde, S. 5.)
4. **Fig. 3 rechts** zeigt zusätzlich c_m am Eintritt und c_5m am Austritt als eingezeichnete **gleichförmige** Profile; Gl. (3) liefert **ein einziges c_m** für die ganze Spannweite ⇒ **konstante Meridiangeschwindigkeit über den Radius**, was zusammen mit r·c_u = const die klassische Freiwirbel-Auslegung vervollständigt.

**Explizite Aussage im Text: fehlt.** Die Begriffe „free vortex", „constant circulation", „r·c_u" oder „Drallverteilung" kommen im Aufsatz **nicht** vor. Es gibt auch **keine Belastungsverteilung über den Meridian** (∂(r·c_u)/∂m) — die klassische Methode kennt eine solche Verteilung gar nicht, sie legt nur den **Sprung** von 0 auf r·c_u2 über das Schaufelgitter fest.

---

## 5. CFD-Vergleich

### 5.1 Numerisches Setup (S. 10, Abschn. 3)

| Punkt | Angabe | Beleg |
|---|---|---|
| Rechengebiet | **volle Turbinen-Strömungsdomäne** (Einlauf, Leitapparat, Laufrad, Saugrohr — Saugrohr in Fig. 8 rechts sichtbar) | S. 10 |
| Netz | **rein hexaedrisch**, **≈ 7 Mio. Zellen** | S. 10 |
| Netzunabhängigkeitsstudie | **nicht angegeben** | — |
| y⁺-Werte / Wandbehandlung | **nicht angegeben** | — |
| Strömungsmodell | stationär, inkompressibel, isotherm; Navier-Stokes + Kontinuität | S. 10 |
| Turbulenzmodell | **k-ε RNG** | S. 10 |
| Rotor-Stator-Kopplung | **Mixing-Plane** | S. 10 |
| Diskretisierung | **2. Ordnung** | S. 10 |
| Randbedingungen | Eintritt: **Totaldruck + Turbulenzintensität**; Austritt: **statischer Druck**; **Drehzahl** | S. 10 |
| Turbulenzintensitätswert | **nicht angegeben** | — |
| Solver-Name (ANSYS CFX / Fluent / …) | **nicht angegeben** (ANSYS Workbench und CAESES werden nur in der Literaturdiskussion zu [14] genannt, S. 2) | — |
| Spaltmodellierung im Laufrad | **nicht angegeben** | — |
| Anzahl gerechneter Betriebspunkte | **53 Betriebszustände** mit unterschiedlichen Leitschaufel- und Laufschaufelstellungen | S. 10 |
| Ausgewertete Integralgrößen | **Durchfluss, Drehmoment des gesamten Rotors, Leistung, Wirkungsgrad** | S. 10 |
| **Kavitation / σ** | **im vorliegenden Fall NICHT untersucht.** σ_ref = 1,25 / 0,83 / 0,77 und W_cav beziehen sich ausschließlich auf die **zitierten Fremdarbeiten [14] und [15]** (S. 2, S. 3) | S. 2/3 vs. S. 10 |
| **Kennfeld** | Es wird **kein** CFD-Kennfeld gezeigt; nur **Kennlinien η(Q) und P(Q) bei je einer festen Fallhöhe** | Fig. 9–11 |

### 5.2 Verglichene Kennwerte und Abweichungen

**Es wird KEIN direkter Zahlenvergleich „klassische Auslegung ↔ CFD" für η, H oder M angegeben.** Der Aufsatz nennt nirgends den mit der klassischen Methode berechneten Wirkungsgrad, die berechnete Fallhöhe oder das berechnete Drehmoment. Die einzige qualitative Aussage ist: „A CFD simulation showed that the runner designed using the classical method **meets all the required parameters**" (S. 11, Abschn. 5).

Die drei Vergleichsdiagramme (Werte aus den Grafiken **abgelesen**, Zwischenwerte daher ±0,1 Prozentpunkt unsicher):

**(a) Fig. 9, S. 10/11 — Anforderung („contracted") vs. CFD Neuentwurf, H = 6,7 m**

| Q [m³/s] | η gefordert [%] | Q [m³/s] | η CFD Neuentwurf [%] |
|---|---|---|---|
| 2,12 | 87,2 | 1,90 | 89,7 |
| 2,65 | 88,8 | 3,53 | **92,6 (Maximum)** |
| 3,17 | 89,7 | 4,70 | 91,5 |
| 3,68 | 90,2 | 5,28 | 90,75 |
| 4,24 | **90,3 (Maximum)** | | |
| 4,76 | 90,0 | | |
| 5,29 | 89,35 | | |

→ CFD-Wirkungsgrad des Neuentwurfs liegt **durchweg ~+1,4 bis +2,5 Prozentpunkte über der Forderung**; die 87-%-Forderung bei Kleinlast wird deutlich übertroffen (89,7 % statt 87,2 %).
→ **Leistung:** „Required Power" (rot) und „Power – New Design – CFD" (grün) liegen **praktisch deckungsgleich** aufeinander, ca. 110 kW bei Q ≈ 1,9 m³/s bis ca. 310 kW bei Q ≈ 5,3 m³/s. Ein Zahlenwert der Abweichung wird nicht genannt.

**(b) Fig. 10, S. 11 — CFD Originallaufrad vs. CFD Neuentwurf, H = 6,7 m**

| Q [m³/s] | η Original CFD [%] | Q [m³/s] | η Neuentwurf CFD [%] | Δη [PP] |
|---|---|---|---|---|
| 1,84 | 87,15 | 1,87 | 89,65 | **≈ +2,5** |
| 3,62 | 91,4 | 3,53 | 92,6 | **≈ +1,2** |
| 4,43 | 91,0 | 4,70 | 91,6 | **≈ +0,6** |
| 5,30 | 90,25 | 5,28 | 90,8 | **≈ +0,55** |

→ Der beabsichtigte Effekt (Verschiebung des Bestpunkts zu kleineren Durchflüssen/Fallhöhen, Anhebung im linken unteren Kennfeldbereich) ist erreicht: BEP-Verschiebung von Q ≈ 3,8 (Original) auf Q ≈ 3,6 m³/s und Anhebung des Maximums von 91,4 % auf 92,6 %.
→ Leistungskurven Original/Neu praktisch identisch.

**(c) Fig. 11, S. 11 — CFD-Validierung: Modellversuch (Originalgeometrie, Modellgröße) vs. CFD, H = 5,23 m**

| Q [m³/s] | η gemessen [%] | η CFD [%] | Δ (CFD − Messung) [PP] |
|---|---|---|---|
| 0,162 | 82,5 | 85,6 | **+3,1** |
| 0,243 | 87,0 | 89,45 | **+2,45** |
| 0,324 | 88,7 | 90,0 | **+1,3** |
| 0,392 | 89,3 | 89,5 | **+0,2** |
| 0,476 | 89,0 | 88,85 | **−0,15** |

→ Leistung (rot gemessen / grün CFD) fällt nahezu zusammen, ca. 7 kW (Q = 0,162) bis ca. 21,5 kW (Q = 0,476).
→ Bewertung im Aufsatz: „**relatively good agreement**" (S. 11) — **ohne Zahlenangabe der Abweichung.** Tatsächlich ist die Übereinstimmung nur im rechten Kennlinienast gut; bei Teillast überschätzt die CFD den Wirkungsgrad um bis zu **3 Prozentpunkte** (eigene Ablesung).
→ **Wichtig:** Validiert wird die **Originalgeometrie im Modellmaßstab**, nicht der Neuentwurf. Für das neue Laufrad existiert **keine Messung**.

### 5.3 Was beim CFD-Vergleich fehlt

- **Kein** Vergleich der klassisch berechneten mit der CFD-berechneten **Fallhöhe** (die Auslegung H = 8,2 m taucht in keinem CFD-Diagramm auf; alle CFD-Diagramme sind bei H = 6,7 bzw. 5,23 m).
- **Kein** Zahlenwert für **Drehmoment**, obwohl als ausgewertete Größe genannt (S. 10).
- **Keine** Kavitationsauswertung, **kein** σ des Neuentwurfs.
- **Kein** Kennfeld (Muscheldiagramm) des Neuentwurfs; Fig. 2 rechts zeigt nur das Kennfeld der **Originalturbine**.
- **Keine** Strömungsfeldbilder (Geschwindigkeits-/Druckverteilung, Schaufeldruckverteilung), obwohl die „engineering approach"-Diskussion (S. 4) genau darauf abhebt.
- **Keine** Angabe des CFD-Wirkungsgradtyps (hydraulisch / gesamt / mit oder ohne Spaltverlust).

---

## 6. Beurteilung als axialer Verifikationsfall für ein 3D-Inversverfahren (Zangeneh-Typ)

### 6.1 Grundsätzliche methodische Passung

| Kriterium | Bewertung |
|---|---|
| Maschinentyp axial | **ja** – Rohr-Kaplanlaufrad (S. 4) |
| Drallverteilung als Auslegungsgröße vorhanden | **ja, aber nur implizit**: r·c_u2 = const (Freiwirbel), aus Gl. (6) und Fig. 3 erschließbar (Abschn. 4 oben). Das ist genau die einfachste Vorgabe, die ein Zangeneh-Verfahren verarbeiten kann. |
| Meridiane Belastungsverteilung ∂(r·c_u)/∂m vorgegeben | **nein** – das klassische Verfahren kennt keine meridiane Belastungsverteilung; es setzt nur den Sprung 0 → r·c_u2 über das Gitter. Ein Zangeneh-Lauf müsste die Verteilung **frei erfinden**, damit ist ein Geometrievergleich nicht mehr aussagekräftig. |
| Referenzgeometrie zum Vergleich vorhanden | **nein** (s. u.) |

### 6.2 Verfügbarkeit der Eingabedaten — Checkliste

| Benötigte Eingabe für einen Zangeneh-Nachbau | Im Aufsatz? | Beleg / Anmerkung |
|---|---|---|
| Betriebspunkt Q, H, n | **ja** (Q = 4,36 m³/s, H = 8,2 m, n = 360 min⁻¹) | S. 5 |
| Laufraddurchmesser D | **ja** (1100 mm) | S. 4/5 |
| Nabendurchmesser d_n / Nabenverhältnis | **NEIN** | nur Schätzformel Gl. (5), S. 6 |
| Meridiankontur Nabe (Nabenkörper-Kontur, Radien) | **NEIN** | Fig. 3 rechts ist eine **generische Prinzipskizze aus Ref. [3]**, ohne Maße |
| Meridiankontur Kranz/Kammer (zylindrisch? konisch? sphärisch?) | **NEIN** | — |
| Axiale Position und Form von Eintritts-/Austrittskante | **NEIN** | — |
| Schaufelzahl z | **NEIN im Text**; aus Fig. 8 (S. 10) sind 4 Schaufeln abzählbar, Zuordnung neu/alt unklar | — |
| Dickenverteilung (t\*/l je Schnitt, Dickenverlauf über Sehne) | **NEIN** | nur Symbol t\*, kein Wert (S. 8/9) |
| Wölbung m/l, Wölbungslage L\*/l je Schnitt | L\*/l = 0,4 **ja** (Gl. 19, S. 9); m/l-**Werte NEIN** | — |
| Staffelungswinkel β_e je Schnitt | **NEIN** | — |
| Sehnenlängen l je Schnitt / Schaufelspannwinkel φ_r | **NEIN** | — |
| Teilungsverhältnis t/l je Schnitt | **NEIN** | — |
| Drallverteilung r·c_u über Spannweite | nur implizit als **const** ableitbar; kein Zahlenwert | Abschn. 4 |
| Drallverteilung r·c_u über Meridian (Belastung) | **NEIN, existiert im Verfahren nicht** | — |
| Hydraulischer Wirkungsgrad η_H der Auslegung | **NEIN** | S. 7 |
| Umrechnungsfaktoren Turbine ↔ Pumpe und die tatsächlich gerechneten Pumpen-Parameter | **NEIN** — und das ist der Kern der Auslegung! | S. 5 |
| Spaltweite | **NEIN** | — |
| Leitapparatgeometrie (Zuströmdrall ins Laufrad) | **NEIN** (nur „stator parts remained original", S. 5) | — |
| Modellmaßstab / Modell-Laufraddurchmesser | **NEIN** | S. 11 |

### 6.3 Verfügbarkeit der Ergebnisgeometrie

**Es sind weder Koordinaten noch maßstäbliche Zeichnungen der ausgelegten Schaufel veröffentlicht.**

- Der Text sagt zwar, dass das Inhouse-Tool „text files containing the coordinates of the blade cuts (profiles)" exportiert (S. 9) — diese Dateien sind aber **nicht Bestandteil des Aufsatzes** und es gibt **keinen Data-Availability-Hinweis, kein Supplement, kein Repository**.
- **Fig. 3, Fig. 5, Fig. 6** (S. 6, 7) sind **generische Prinzipskizzen aus Ref. [3]** (Varchola/Bielik/Hlbočan 2013), **nicht** die entworfene Geometrie.
- **Fig. 1** (S. 3) ist die parametrisierte Geometrie **aus Ref. [15]**, also einer Fremdarbeit.
- Die einzige Abbildung der tatsächlichen Geometrie ist das **Rechennetz in Fig. 8 (S. 10)** — eine unbemaßte Ansicht ohne Skala und ohne Angabe, ob altes oder neues Laufrad.

⇒ **Nur Bilder, und selbst diese überwiegend generisch. Keine Koordinaten.**

### 6.4 Zusätzliche Störfaktoren für eine Verifikation

1. **Auslegung erfolgte in Pumpen-Betriebsart** mit unveröffentlichten, umgerechneten Parametern (S. 5). Ein Nachbau mit den publizierten Turbinenwerten reproduziert die Auslegung nachweislich nicht — Plausibilitätsprobe in Abschn. 2.3 zeigt D_klassisch = 1306 mm gegenüber vorgegebenen 1100 mm (**+19 %**).
2. **Verstellbare Lauf- und Leitschaufeln** (S. 10): Jeder CFD-Punkt hat eine eigene Schaufelstellung; die Stellwinkel werden **nicht** angegeben. Damit ist selbst ein reiner CFD-Nachrechnungsvergleich unmöglich.
3. **CFD-Betriebspunkte (H = 6,7 m) ≠ Auslegungspunkt (H = 8,2 m)**; ein Vergleich „Auslegungsziel erreicht?" bei H = 8,2 m fehlt vollständig.
4. **Validierungsmessung nur an der Originalgeometrie** im Modellmaßstab, nicht am Neuentwurf (S. 11).
5. Fehlerbalken, Messunsicherheiten, Netzstudie: **alle nicht angegeben**.

### 6.5 Wofür der Aufsatz dennoch brauchbar ist

- Als **kompakte, geschlossene Formelreferenz** der Voznesensky/Tragflügel-Methode für axiale Laufräder: Gl. (1)–(21), Tab. 1–3 (S. 6, 9) sind vollständig und selbstkonsistent nachvollziehbar; die beiden Gitterkorrekturdiagramme (Fig. 7, S. 8) und das Schaufelzahl-/Spannwinkel-Nomogramm (Fig. 4, S. 7) sind abgedruckt und **digitalisierbar**.
- Als **Beleg für die Freiwirbel-Grundannahme** der klassischen axialen Auslegung (Abschn. 4).
- Als **Argumentationsquelle für die Motivation** eines Inversverfahrens: Der Aufsatz sagt selbst, dass das Ergebnis nur eine „primary geometry" ist, die anschließend optimiert werden muss (S. 11), und dass automatische Optimierung „tens to hundreds" bis 700+/3000 Designpunkte kostet (S. 2, S. 3).
- Als **Größenordnungs-Referenz** für erreichbare Wirkungsgrade axialer Rohrturbinenlaufräder (CFD: 92,6 % max., Modellmessung: 89,3 % max.).

---

## Ampel-Bewertung

> ## 🔴 ROT — als quantitativer axialer Verifikations-/Vergleichsfall für ein 3D-Inversverfahren (Zangeneh-Typ) **NICHT geeignet**
>
> ## 🟡 GELB — als **Methoden- und Kontextreferenz** (Formelapparat der klassischen Tragflügelmethode, Gitterkorrekturdiagramme, Motivation) **gut brauchbar**

**Begründung (rot):**
Der Aufsatz veröffentlicht **keine einzige Zahl der entworfenen Geometrie**. Weder Schaufelzahl (nur aus einem Netzbild abzählbar), noch Nabenverhältnis, Meridiankontur, Kantenlage, Sehnenlängen, Staffelungswinkel, Wölbungs- oder Dickenwerte, noch die tatsächlich verwendeten (in Pumpenbetrieb umgerechneten) Auslegungsparameter. Die publizierten Geometriebilder sind überwiegend **generische Skizzen aus Fremd-/Vorarbeiten**. Der Nachweis in Abschn. 2.3 (D_klassisch = 1306 mm vs. vorgegebene 1100 mm, +19 %) zeigt, dass die Auslegungskette mit den publizierten Werten **nachweislich nicht reproduzierbar** ist. Zusätzlich sind die CFD-Betriebspunkte bei einer anderen Fallhöhe als der Auslegungspunkt gerechnet, mit unveröffentlichten Lauf- und Leitschaufel-Stellwinkeln, und die einzige Messung betrifft die **alte** Geometrie im Modellmaßstab. Ein Inversverfahren müsste praktisch alle Eingaben frei erfinden; ein Geometrie- oder Leistungsvergleich hätte damit keine Aussagekraft.

**Vollständige Liste der fehlenden Eingabedaten (Nachbau-Blocker):**

1. Nabendurchmesser d_n bzw. Nabenverhältnis d_n/D
2. Meridiankontur der Nabe (Kontur des Nabenkörpers, Radien, axiale Länge)
3. Meridiankontur der Laufradkammer / des Kranzes (zylindrisch, konisch, sphärisch?)
4. Axiale Lage und Form von Eintritts- und Austrittskante
5. Schaufelzahl z (nur aus Fig. 8 vermutbar: 4; Zuordnung neu/alt unklar)
6. Anzahl und Radien der Auslegungs-Stromflächen (Zylinderschnitte)
7. Sehnenlängen l je Schnitt bzw. Schaufelspannwinkel φ_r
8. Teilungsverhältnis t/l je Schnitt
9. Staffelungswinkel β_e je Schnitt
10. Anstellwinkel δ, Δδ, δ_λ, δ_i und Flügelstreckung λ
11. Auftriebsbeiwerte c_z bzw. (c_z)₁ je Schnitt, Gitterkoeffizient ξ je Schnitt
12. Relative Maximaldicke t\*/l je Schnitt und Dickenverteilungsgesetz (welche konkrete NACA-Serie?)
13. Wölbungsverhältnis m/l je Schnitt und Wölbungswinkel β\* je Schnitt
14. Zahlenwert der Drallverteilung r·c_u2 (nur als „= const" ableitbar)
15. Angenommener hydraulischer Wirkungsgrad η_H der Auslegung
16. Umrechnungsverhältnisse Turbine ↔ Pumpe und die tatsächlich verwendeten Pumpen-Auslegungsparameter (Q_P, H_P, n_b,P) — **zentraler Blocker**
17. Spaltweite Schaufelspitze/Kammer
18. Leitapparatgeometrie und Zuströmdrall ins Laufrad; Leitschaufelzahl und -stellwinkel je Betriebspunkt
19. Laufschaufel-Stellwinkel je simuliertem Betriebspunkt
20. Modellmaßstab / Modell-Laufraddurchmesser der Validierungsmessung
21. Ergebnisgeometrie als Koordinaten (Blade-Cut-Textdateien werden erwähnt, aber nicht bereitgestellt)
22. CFD-Details: Solvername, y⁺/Wandbehandlung, Turbulenzintensität, Netzunabhängigkeitsstudie, Wirkungsgraddefinition
23. Kavitationskennwert σ des Neuentwurfs (im Aufsatz gar nicht untersucht)

**Empfehlung:** Diesen Aufsatz **nur als Methodenbeleg** zitieren (klassische Tragflügelmethode mit Gitterkorrektur, Freiwirbel-Annahme, „primary geometry"-Argument). Für einen belastbaren **axialen Verifikationsfall** eines Zangeneh-Verfahrens ist eine andere Quelle mit publizierter Geometrie oder ein selbst definierter Testfall erforderlich. Falls dieser Fall trotzdem gewünscht ist, müssten die Primärquellen [1] Varchola & Hlbočan (2016) *Hydraulický návrh axiálneho stroja* und [3] Varchola, Bielik & Hlbočan (2013), *Engineering Mechanics* 20(2), 107–118 („Methodology of 3D hydraulic design of a impeller of axial turbo machine") beschafft werden — dort liegen die hier fehlenden Diagramme und ggf. Zahlenbeispiele (S. 12, Literaturverzeichnis).
