# Auswertung der beiden MDPI-Übersichtsarbeiten zum 3D-Inversverfahren

Stand 13.08.2026. Bearbeitet für Phase 0 des Fahrplans.

## Quellen und Zitierweise

| Kürzel | Werk | Seiten |
|---|---|---|
| **[Y19]** | Yang, W.; Liu, B.; Xiao, R.: *Three-Dimensional Inverse Design Method for Hydraulic Machinery.* Energies **12** (2019) 3210. DOI 10.3390/en12173210 | Artikel hat nur die Artikelnummer 3210; zitiert wird die interne Paginierung „x of 19" = PDF-Seite x |
| **[W23]** | Zanetti, G.; Siviero, M.; Cavazzini, G.; Santolin, A.: *Application of the 3D Inverse Design Method in Reversible Pump Turbines and Francis Turbines.* Water **15** (2023) 2271. DOI 10.3390/w15122271 | ebenso, „x of 19" = PDF-Seite x |

Volltextauszüge: `Referenz/_phase0/_yang2019_text.txt`, `Referenz/_phase0/_water2023_text.txt`
(erzeugt mit PyMuPDF, Seitenmarken `===== PAGE n =====`).

**Charakter der beiden Arbeiten.** Beide sind als *Review* deklariert, nicht als Methodenarbeit.
[Y19] gibt den Gleichungssatz des Zangeneh/Borges-Verfahrens kompakt wieder (Gl. 1–20) und ist damit
die einzige der beiden mit verwertbarem Formelapparat. [W23] enthält keinen eigenen Löser, sondern
referiert 16 Anwendungsarbeiten zu Pumpturbinen und Francis-Laufrädern und destilliert daraus
Auslegungsregeln. Für die Fragen 2 und 3 ist [W23] die dichtere Quelle, für die Fragen 1 und 5 [Y19].

> **Warnung zur Verwendbarkeit des Formelapparats in [Y19].** Der Gleichungssatz ist
> notationell inkonsistent gesetzt: die Stromfunktion heißt in Gl. (5) `ϕ`, in Gl. (8) `ψ`, in der
> zugehörigen Randbedingung `ϕ` und `Ψ` (S. 4); Gl. (6) beruft sich auf „the assumption in
> Equation (2)", gemeint ist die Clebsch-Zerlegung; auf S. 8 steht dreimal `ΔC_BB` statt `ΔC_p`.
> **Meine Folgerung:** [Y19] taugt als Landkarte des Verfahrens und zur Gegenprüfung der
> Gleichungsstruktur, **nicht** als Implementierungsgrundlage. Das bestätigt Punkt 2 der
> Phase-0-Ergebnisse im Fahrplan: Implementierungsgrundlage bleibt Leguizamón & Avellan 2020.

---

## Frage 1 — Spannweitig veränderliche Arbeit

### Was im Text steht

**a) Die Belastung wird an Nabe und Kranz getrennt vorgegeben und über die Spannweite interpoliert.**
[W23], S. 8: Zangeneh empfiehlt eine Verteilung von ∂(rC_u)/∂m, „which is generally specified along
the hub and shroud streamlines". [W23], S. 9 wörtlich: „The blade loading inside the blade channel is
determined by a linear interpolation between the hub and shroud."

**b) Spannweitig *unterschiedliche* Belastungsformen sind der Normalfall der referierten Praxis.**
Belegstellen in [W23]:
- S. 11 (Chen u. a.): Spitzen von ∂(rC_u)/∂m „located in the forepart of the shroud and in the hub aft part".
- S. 11 (Zhu u. a.): „a fore-loaded distribution on the hub, and an aft loaded one on the shroud".
- S. 12 (Liu u. a. 2017): optimiert „middle-loaded on the hub and back-loaded on the shroud".
- S. 12 (Wang u. a.): „moderate aft-loaded hub loading" für Pumpbetrieb gegen „very strong fore-loaded
  streamwise loading distribution on the hub" für Turbinenbetrieb.
- S. 13 (Hu u. a. 2023): „runners with a fore-loaded shroud section and an aft-loaded hub section are optimal".

**c) Mehr als zwei Spannweitenstationen kommen vor.** [Y19], S. 14, Tabelle 1: für die Diagonalpumpe
sind die Entwurfsvariablen „Blade loading at hub, midspan and shroud" (8 bis 13 Parameter).

**d) Die Belastung an Nabe und Kranz wird explizit *gegenläufig* verstellt.** [Y19], S. 8: „we can
decrease ΔC_p by decreasing blade loading at the shroud and increase ΔC_p by increasing blade loading
at the hub" — als Rezept der Sekundärströmungsunterdrückung.

**e) Randbedingungen des umfangsgemittelten Problems, wie [Y19] sie nennt** (S. 4, zu Gl. 8):
„ϕ = constant at walls and −(1/r) ∂Ψ/∂s = V_∞·n at both the upstream and downstream boundaries,
where … V_∞ is the circumferentially-averaged velocity vector at the boundaries."
Für den periodischen Anteil (S. 5, zu Gl. 14): „Φ_m = 0 at both the upstream and downstream
boundaries, and ∂Φ_m/∂n = (∂rV_θ/∂n)·e^(−imBf)/(imB) at endwalls."

**f) Eine harte Nebenbedingung an die *spannweitige* Verteilung wird genannt** — und zwar aus
Konvergenzgründen, nicht aus Arbeitsgründen. [Y19], S. 5, Abschnitt 2.4: weil die Schaufel durch
Wirbelbeläge ersetzt wird, entsteht bei nicht senkrecht auf die Berandung treffender Schaufel eine
unendliche induzierte Geschwindigkeit; „to avoid this type of velocity singularity, it is necessary to
set the normal gradient of both the circumferentially-averaged velocity circulation rV_θ and the wrap
angle f to zero at the endwalls. … This condition is an essential one for the convergency of the
present IDM."

### Was NICHT im Text steht — die Lücke

**Beide Arbeiten sagen nichts darüber, ob und wie die *entzogene Arbeit* Δ(rC_θ) über die Spannweite
veränderlich vorgegeben werden darf.** Es findet sich in beiden Texten:

- keine Erwähnung der Bedingung rC_θ,aus = 0 (drallfreie Abströmung),
- keine Alternative dazu,
- keine Diskussion der Euler-Konsistenz ∫ ∂(rC_θ)/∂m dm = gH_th/ω,
- keine Aussage, wie der Austrittsdrall bei spannweitig veränderlicher Arbeit gewählt wird,
- keine Aussage über radiales Gleichgewicht / Verwindungsgesetz (Freiwirbel o. a.) an der Austrittskante.

Der einzige Ort, an dem in beiden Arbeiten überhaupt eine „Arbeitsaufteilung" quantifiziert wird, ist
das **Splitter-Arbeitsverhältnis** R_s = rC_u^s / rC_u ([W23], S. 12, Gl. 7) — das ist eine
Aufteilung zwischen Haupt- und Splitterschaufel, also blade-to-blade, **nicht** spannweitig. Nicht
verwechseln.

Die Wirkung spannweitig veränderlicher Vorgaben auf den Austritt wird nur indirekt und qualitativ
berührt: [W23], S. 12, zum Schaufel-Lean: „the choice of the blade lean angle showed an impact on the
discharge angle and the mass flow distribution along the span".

### Meine Folgerung

1. Die *Belastungsverteilung* λ(m̂) ist in der referierten Praxis unstrittig spannweitig veränderlich
   (Punkte a–d). Was **nicht** belegt ist: dass sich dabei auch das **Integral** der Belastung,
   also Δ(rC_θ) und damit die spezifische Arbeit, über die Spannweite ändert. In allen referierten
   Fällen ist plausibel, dass nur die *Form* der Verteilung zwischen Nabe und Kranz variiert, während
   der Endwert Δ(rC_θ) gleich bleibt — das ist genau die Einschränkung, die Leguizamón & Avellan
   selbst benennen. **Die Frage bleibt in beiden Arbeiten unbeantwortet. Die Lücke ist bestätigt.**
2. Punkt (f) ist trotzdem ein konkretes Ergebnis für uns und war so im Fahrplan noch nicht notiert:
   **∂(rC_θ)/∂n = 0 und ∂f/∂n = 0 an Nabe und Kranz sind Pflicht**, sonst singuläre induzierte
   Geschwindigkeit. Das ist eine Formvorschrift für jede spannweitige Verteilung, die wir vorgeben —
   sie muss an beiden Rändern mit waagerechter Tangente auslaufen. Eine über die Spannweite lineare
   Arbeitsverteilung verletzt das an den Rändern; ein tanh-/Cosinus-artiger Verlauf mit
   Nullsteigung an Nabe und Kranz erfüllt es. **Das gehört als Assertion in Phase 5.**
3. Punkt (e) ist für Frage 5 wichtiger als für Frage 1 — siehe dort.
4. Zu beschaffen ist die Arbeit, deren Titel die Lücke direkt adressiert: Watanabe & Harada 1999,
   „… Controlled Stacking Shape and **Exit Circulation** by 3D Inverse Design Method" (siehe
   Beschaffungsliste unten).

---

## Frage 2 — Belastungsparametrisierung

### Was im Text steht

**[W23], S. 8, ist die einzige Stelle in beiden Arbeiten mit einer konkreten Parametrisierung.**
Wörtlich: „Zangeneh et al. [16,20,50] suggested a flexible distribution of the meridional derivative
∂(rC_u)/∂m, which is generally specified along the hub and shroud streamlines (Figure 4). **For each
streamline, the distribution is represented by three segments and four parameters: the connection
point locations N_C and N_D, the slope of the linear line SLOPE, and the loading at the leading edge
DRVT.** These are used to control the distribution curve."

Also: **Dreisegment-Parametrisierung, keine NURBS.** Von NURBS oder B-Splines ist in beiden Arbeiten
nirgends die Rede.

**Empfohlene Wertebereiche**, [W23], S. 9, wörtlich:
„The blade loading inside the blade channel is determined by a linear interpolation between the hub
and shroud. **For pump applications, good results were obtained with SLOPE = 30°, N_C = 0.2–0.3, and
N_D = 0.7–0.8.**"

**Parameterzahlen der referierten Anwendungen:**

| Fall | Parameter | Quelle |
|---|---|---|
| Francis, Zweistufen-Optimierung (Ma u. a. 2019) | 7 Steuervariablen, „three-segment blade load parametrization proposed by Zangeneh" | [W23] S. 14 |
| Pumpturbine, Tiefteillast (Hu u. a. 2023) | 8 Belastungsparameter + Lean-Winkel | [W23] S. 13 |
| Pumpturbine mit Splittern (Hu u. a. 2018) | 17 = 16 Belastungsparameter + R_s | [W23] S. 12 |
| Pumpen-Inducer | 5 (Belastung an Nabe und Spitze) | [Y19] S. 14, Tab. 1 |
| Diagonalpumpe | 8–13 (Nabe, Mitte, Kranz + Stapelung + Umschlingungswinkel) | [Y19] S. 14, Tab. 1 |
| Pumpturbine / PaT | 6–9 (Belastung Nabe+Kranz, Stapelung, Meridiankanal) | [Y19] S. 14, Tab. 1 |
| Turbine | 11–17 (Belastung Nabe+Kranz, Stapelung, Meridiankanal, **Dicke**) | [Y19] S. 14, Tab. 1 |
| Verdichter / Fan | 4–12, in einem Fall 16 | [Y19] S. 14, Tab. 1 |

[Y19], S. 14/15 fasst zusammen: „The main design parameter is blade loading, and the number of the
parameters is less than 10 in most cases."

**Definition der Belastung und Zusammenhang zur Druckdifferenz.** Beide Arbeiten definieren die
Belastung als meridionale Ableitung der Zirkulation, nicht als Δp:
- [Y19], S. 6, Gl. (18): Δp = p⁺ − p⁻ = (2π/B) ρ W_bl ∂(rV_θ)/∂s, mit **W_bl = Relativgeschwindigkeit
  an der Schaufeloberfläche**; dazu S. 6: „In some design methods, the blade loading is defined as Δp,
  and in some other ones … ∂rV_θ/∂s … Hereafter … we apply the latter one."
- [W23], S. 8, Gl. (6): p⁺ − p⁻ = (2π/Z) ρ **C_m** ∂(rC_u)/∂m, mit „C_m the meridional velocity at
  the blades".

**Hinweis:** die beiden Gleichungen sind nicht identisch (W_bl gegen C_m). Bei Zangeneh/Borges ist
W_bl die richtige Größe; [W23] Gl. (6) ist gegenüber [Y19] Gl. (18) vereinfacht bzw. fehlerhaft.
Bei einer Implementierung ist [Y19] Gl. (18) zu nehmen, geprüft gegen Leguizamón & Avellan.

**Sperr-/Blockagefaktor** ([Y19], S. 4, Gl. 3–4): ∇·(B_f V) = 0 mit B_f = 1 − (t_θ/r)·B/(2π),
t_θ = tangentiale Schaufeldicke. Zur Dickenverteilung selbst sagen beide Arbeiten nichts Quantitatives;
[Y19], S. 6/7 erklärt ausdrücklich, sie werde nicht behandelt: „we focus on the blade loading
distribution and the blade stacking condition since more research has been done on their influence".

### Lücken in Frage 2

- **Kein Parameter für die Steigung an der Hinterkante.** Die vier genannten Parameter sind
  N_C, N_D, SLOPE (Steigung des linearen Mittelsegments) und DRVT (Belastung an der **Vorderkante**).
  Eine explizite Vorgabe des Hinterkantenwerts oder der Hinterkantensteigung ist in beiden Arbeiten
  nicht beschrieben, ebenso keine Kutta-Bedingung über verschwindende Belastung an der Hinterkante.
- **Kein Wertebereich für Turbinen.** SLOPE = 30°, N_C = 0.2–0.3, N_D = 0.7–0.8 wird ausdrücklich
  nur „for pump applications" angegeben ([W23], S. 9). Für Francis- und Pumpturbinen im
  Turbinenbetrieb werden nur qualitative Muster genannt (fore-/mid-/aft-loaded), keine Zahlen.
- **Keine Angabe, wie die Segmentgrenzen zwischen Nabe und Kranz interpoliert werden.** Es steht nur,
  dass die *Belastung* linear interpoliert wird ([W23], S. 9).

### Meine Folgerung für Phase 5

- Der Parametersatz für Phase 5 kann direkt übernommen werden: **je Stromlinie
  (N_C, N_D, SLOPE, DRVT)**, zwei Stromlinien (Nabe, Kranz) → 8 Parameter, optional Mittelschnitt
  → 12. Damit landen wir in dem Bereich, den [Y19] S. 14/15 als praxisbewährt nennt (< 10 bis 17).
- Der fehlende Hinterkantenparameter ist kein Zufall: der Hinterkantenwert **ist** durch die
  Euler-Konsistenz festgelegt (Integral der Belastung = Δ(rC_θ)). Mit N_C, N_D, SLOPE, DRVT und der
  Integralbedingung ist die Dreisegmentkurve bestimmt. **Das ist die saubere Kopplung zwischen
  Phase 1 und Phase 5** und ein Argument, die Assertion aus dem Fahrplan als Normierungsschritt statt
  als reine Prüfung zu implementieren.
- Für Turbinenbetrieb ist der Wertebereich zu erarbeiten, nicht zu übernehmen. Ausgangspunkt sind
  die qualitativen Muster aus [W23], S. 14 (siehe Frage 3/4).

---

## Frage 3 — Stapelbedingung, Lean

### Was im Text steht — Definition und Mechanismus

**Definition.** [Y19], S. 6: „an initial value of the wrap angle f should be specified along a
spanwise line in the meridional channel between the hub and shroud for the integration of the blade
shape based on Equation (16). This initial wrap angle value is called the blade stacking condition.
If the wrap angle values are set to be the same along a spanwise line, then a straight blade filament
with zero blade lean angle on that line is obtained. By prescribing different values of the wrap angle
at the shroud and hub, a linear or nonlinear blade filament on the line can be obtained."

**Wirkmechanismus.** [Y19], S. 7: „The blade lean can generate blade force, which has direct
influence on the pressure distribution at both shroud and hub. For example, if the blades are leaned
against the rotation direction … for a centrifugal pump, the generated blade force will reduce the
pressure at the hub and increase the pressure at the shroud." Ergänzend S. 7: die Stapelbedingung
„can affect the spanwise gradients of the pressure coefficient between the hub and shroud".

**Wo gestapelt wird.** [W23], S. 10 (Yang & Xiao): „Linear stacking was imposed on the **high-pressure
edge** of the blades, corresponding to the trailing edge in pump mode." Bei einer Turbine ist die
Hochdruckkante die **Eintrittskante** — die Stapelung sitzt dort also an der Vorderkante des
Turbinenlaufrads. [W23], S. 14 spricht entsprechend vom „inlet lean angle".

### Wirkung auf Sekundärströmung

- [Y19], S. 7: „According to Zangeneh [43–45], a **linear distribution of the wrap angle at the
  trailing edge**, … where the blade at the hub is leading the blade at the shroud in the rotation
  direction, is beneficial to secondary flow suppression for radial and mixed flow turbomachines."
- [Y19], S. 9 (Goto u. a.): mit dieser „ideal type of stacking condition" wird zusätzlich zur
  Meridian-Sekundärströmung „the jet-wake flow pattern at the impeller exit … also suppressed".
- [Y19], S. 10: „By controlling blade loading parameters and stacking conditions (blade lean)
  simultaneously, the secondary flows can be minimized or suppressed effectively."
- [W23], S. 8: „In pumps, a linear lean of the blade trailing edge against the direction of rotation
  is usually adopted. With this approach, close to the impeller outlet section, the load decreases at
  the shroud and increases at the hub. **However, there are limits to the inclination of the blade
  trailing edge due to structural and manufacturing constraints.**"
- [W23], S. 11 (Chen u. a.): „Benefits in terms of secondary flow removal and efficiency were also
  obtained by an appropriate choice of the stacking angle **at the shroud in pump mode and at the hub
  in turbine mode**."

### Wirkung auf Wirkungsgrad

- [W23], S. 12 (Liu u. a. 2017): „Runners with a large positive blade lean angle had an improved
  efficiency in both modes, while runners with a large negative blade lean angle had an increased
  efficiency in pump mode that decreased in turbine mode."
- [W23], S. 14 (Zusammenfassung): „If designers want to concentrate on the turbine mode in order to
  increase its efficiency, a large positive blade lean angle on the high-pressure side is suggested,
  which means blades are leaning linearly against the direction of rotation in pump mode."
- [W23], S. 14 (Ma u. a., Francis): „a high negative inlet lean angle is recommended for runners with
  a relatively short flow passage"; die dortigen Läufer erreichten „an improvement from 0.37% up to
  0.91%".
- [W23], S. 13 (Hu u. a.): Wirkungsgrad und Umschlingungswinkel gekoppelt — „runners with a lower
  arch and a smaller wrap angle have an effectively improved turbine-rated efficiency, while a higher
  arch and a larger wrap angle can improve the part-load efficiency".

### Wirkung auf Kavitation

- [Y19], S. 11: „the blade stacking condition (blade lean) can also have an influence on the static
  pressure distribution at specific positions of the impeller, and it can also be used to suppress
  cavitation."
- [Y19], S. 11, Bild 10: Wasserdampf-Volumenanteil bei **−15°, −30° und −45° Stapelung** eines
  Francis-Laufrads: „by using different stacking conditions, cavitation performance of the turbine is
  different, and **an optimal stacking condition exists**."
- [W23], S. 13/14 (Daneshkah & Zangeneh): dieselben drei Konfigurationen −15/−30/−45°; „The negative
  sign … indicates the direction of stacking in such a way that the pressure loading on the hub
  suction is reduced and the pressure loading at the shroud is increased."
- [W23], S. 14 (Warnung): „**Large blade lean angles may also induce a drop in the lowest pressure,
  negatively affecting the cavitation characteristics.** To avoid this, the blade loading on the
  shroud should be reduced near the low-pressure side."
- [W23], S. 14 (Ma u. a.): „By increasing the blade lean, the low pressure region enlarges along the
  blade suction side near the outlet, likely reducing the cavitation characteristics."
- [W23], S. 13/14: „Benefits are also derived from the use of **positive** stacking conditions"
  (Okamoto & Goto, Francis) — bzw. „The adoption of a **negative** lean angle may also improve the
  machine cavitation behavior, resulting in a decrease in the pressure loading on the hub suction side
  and a pressure rise at the shroud surface."

### Wirkung auf Stabilität und Druckpulsation

[W23], S. 12: „the choice of the blade lean angle showed an impact on the discharge angle and the mass
flow distribution along the span with possible consequences on pressure fluctuations and hence on the
runner hydraulic stability, particularly at deep partial loads in turbine mode." Und weiter: der
Läufer mit großem negativem Lean, „whose load distribution was more uniform, showed a greater
operational stability, confirming the effectiveness of the negative lean angle in limiting the low
pressure separation region."

### Wertebereiche

| Bereich | Quelle |
|---|---|
| Lean-Steigung −10° bis +10°, „positive stacking in the case of the hub preceding the shroud in the rotational direction" | [W23] S. 10 (Yang & Xiao) |
| −15°, −30°, −45° (Francis, Kavitationsstudie) | [Y19] S. 11, Bild 10; [W23] S. 13/14 |
| Obergrenze durch Festigkeit und Fertigung, nicht durch Strömung | [W23] S. 8 |

### Meine Folgerung

1. **Die Vorzeichenkonventionen der referierten Arbeiten widersprechen sich.** In [W23], S. 10 ist
   „positiv" = Nabe läuft dem Kranz in Drehrichtung **voraus**; in [W23], S. 14 wird „large positive
   blade lean" mit „leaning linearly **against** the direction of rotation" gleichgesetzt; [Y19], S. 7
   nennt genau die Konfiguration „hub leading the shroud in the rotation direction" als die günstige.
   Diese Aussagen sind nur widerspruchsfrei zu lesen, wenn man Bezugspunkt (Nabe oder Kranz) und
   Betriebsart (Pump- oder Turbinenmodus) jedes Mal mitliest. **Konsequenz für unser Programm: eine
   einzige, explizit dokumentierte Vorzeichenkonvention festlegen und in jeder Ausgabe mitführen.
   Zahlenwerte aus der Literatur nie ohne Konventionsprüfung übernehmen.**
2. Die physikalisch belastbare, konventionsfreie Formulierung ist die aus [Y19], S. 7: Lean erzeugt
   eine Schaufelkraftkomponente, die den Druck an einer Berandung senkt und an der anderen hebt. Das
   ist implementierbar und prüfbar; die Vorzeichen folgen dann aus der eigenen Rechnung.
3. Wirkungsgrad und Kavitation ziehen beim Lean in **entgegengesetzte** Richtungen (großer Lean gut
   für Wirkungsgrad und Stabilität, schlecht für den Minimaldruck am Austritt). **Der Lean-Winkel ist
   damit ein Pflicht-Designparameter für Phase 9, nicht ein in Phase 5 fixierter Wert.**

---

## Frage 4 — Kavitation

### Was im Text steht

**Der grundsätzliche Ansatz: Steuerung über die Belastung, Bewertung über CFD oder Versuch.**

[Y19], S. 10/11: „For IDM, it is convenient to control the static pressure distribution on blade
surfaces by tailoring blade loading parameters rather than the blade geometry parameters. **Normally,
the low-pressure region happens at the position where the pressure load is large, and it can be
suppressed by shifting the blade loading maximum to a different streamwise location.**"

**Das ausdrückliche Eingeständnis: das Inversverfahren hat kein Kavitationsmodell.**
[Y19], S. 11, wörtlich: „**The pressure distribution is strongly affected by even a very thin
cavitation formation. Thus, there are issues related to the lack of a physical model of cavitation.
This will be a serious problem when we attempt to create more detailed controls of cavitation-related
phenomena by the inverse design method.**"

Und, bemerkenswert, [Y19], S. 11 zu den Inducer-Arbeiten von Ashihara & Goto: „It is interesting that
**the physics have not been considered in their inverse design theory, but such abnormal phenomena can
still be controllable** by carefully tailoring the blade loading distribution."

**Woher die Kavitationsaussagen tatsächlich kommen:**
- Zweiphasige CFD, Wasserdampf-Volumenanteil: [Y19], S. 11, Bilder 10 und 11.
- Modellversuch mit Sichtbarmachung: [Y19], S. 12, Bild 12 (Inducer ICHA/INVA/INVB).
- NPSH_r als Optimierungsziel und Ergebnisgröße: [Y19], S. 14, Tab. 1 („NPSHr, Impeller leading edge
  sweep angle"); [W23], S. 13: „NPSHr decreases by 0.36 m".
- Modellversuch für Pumpturbine: [W23], S. 10 (Kerschberger & Gehrer): „the cavitation free zone was
  widened by shifting the onset of suction side cavitation to lower flow rates".

**Ein Kriterium, das ohne zweiphasige CFD auskommt, wird verwendet:** „**Minimum pressure at the blade
surface**" bzw. „Minimum pressure on the blade surfaces" als Optimierungszielgröße —
[Y19], S. 14, Tab. 1, Zeilen „Pump-turbine/Pump as turbine" (Punkt 3) und „Turbine" (Punkt 2).
Wo diese Größe herkommt (Inversverfahren oder CFD), sagt [Y19] nicht; in den referierten Arbeiten
(Bonaiuti & Zangeneh, Ma u. a.) ist sie CFD-basiert.

**Ein zweites CFD-freies Kriterium, das [W23] anbietet — allerdings für Sekundärströmung, nicht für
Kavitation:** die Richardson-Zahlen nach Balje, [W23], S. 5, Gl. (1) und (2):
Ri_ω = 2ω/(dW/dy), Ri_c = (W/R)/(dW/dy); „the fluid flow will manifest a stable behavior for values of
Ri_c and Ri_ω above 0" (S. 5/6). Und der Druckbeiwert auf der Saugseite, [W23], S. 7, Gl. (4):
C_p = (rotary stagnation pressure − p*)/(0.5 ρ U_t²), mit p* = p − ρω²r²/2 als reduziertem statischen
Druck; nach Zangeneh ist zur Sekundärströmungsunterdrückung „the distribution of the predicted
pressure coefficient C_p on the suction surface" zu optimieren.

**Explizite σ-Definition, Thoma-Zahl, Saugkennziffer, IEC-Bezug:** in beiden Arbeiten **nicht
vorhanden.** Der Buchstabe σ kommt in keiner der beiden Arbeiten als Kavitationskennzahl vor.

### Auslegungsregeln zur Kavitation, die beide Arbeiten liefern

Aus [W23], S. 13 (Okamoto & Goto, Francis) und S. 14/15 (Zusammenfassung):
- „A better solution for blade loading distribution at the leading edge was **aft-loaded at the hub
  surface** to suppress pressure reduction, and **fore-loaded at the shroud surface**, while the
  opposite situation occurred in the outlet section." (S. 13)
- „The machine cavitation behavior can be improved by adopting an aft-loaded blade at the hub surface
  and a fore-loaded blade at the shroud surface at the leading edge to suppress pressure reductions,
  while the opposite situation occurs at the outlet section. Benefits are also derived from the use of
  positive stacking conditions." (S. 15)
- „the larger the wrap angle, the larger the improvement in runner cavitation performance, but the
  smaller the pump peak efficiency." ([W23], S. 13, Hu u. a.)
- Kompromissempfehlung: „a combination of the hub aft-loaded and shroud fore-loaded loading patterns
  with a positive blade lean angle for the runners targeting a wide output range" ([W23], S. 15).

**Achtung, interner Widerspruch in [W23]:** dieselbe Zusammenfassung empfiehlt für den Wirkungsgrad
bei Francis „to load the hub forward and the shroud downward" (S. 15) und für die Kavitation
„aft-loaded … at the hub … fore-loaded … at the shroud" (S. 15). Das sind gegenläufige Vorgaben für
dieselbe Maschine. („downward" ist zudem keine etablierte Bezeichnung; gemeint ist wohl aft/back-loaded.)

### Meine Folgerung

1. **Punkt 7 des Fahrplans ist durch [Y19] unabhängig bestätigt und verschärft.** Nicht nur ist die
   Druckverteilung des Inversverfahrens ungenau (Leguizamón & Avellan); [Y19] S. 11 stellt zusätzlich
   fest, dass das Verfahren gar kein Kavitationsmodell enthält und dass die Druckverteilung schon von
   einer sehr dünnen Dampfschicht stark verändert wird. **σ muss aus CFD oder Versuch kommen.
   Thema C3 bleibt so wie im Fahrplan festgelegt.**
2. **Es gibt trotzdem CFD-freie Kriterien, und sie sind für Phase 6 brauchbar** — aber als
   *Rangordnungsgrößen* in der Vorauswahl, nicht als Absolutaussagen:
   - Belastungs-Surrogat: Ort und Höhe des Maximums von |∂(rC_θ)/∂m| × W_bl (aus [Y19] Gl. 18) an
     Nabe und Kranz. Regel aus [Y19] S. 11: kein Belastungsmaximum dort, wo der Druck ohnehin niedrig
     ist — Maximum streamwise verschieben.
   - C_p auf der Saugfläche nach [W23] Gl. (4) — verlangt nur das umfangsgemittelte Feld plus die
     Druckdifferenz, ist also aus unserer Phase 2/3 heraus berechenbar.
   - Richardson-Zahlen Ri_ω, Ri_c nach [W23] Gl. (1)/(2) mit dem Stabilitätskriterium Ri > 0 —
     ein rein kinematisches Kriterium für Sekundärströmung, direkt aus dem Inversfeld auswertbar.
     **Das ist der brauchbarste CFD-freie Fund der beiden Arbeiten und war im Fahrplan nicht notiert.**
3. Die Kavitationsregeln der Literatur widersprechen einander teilweise (Okamoto/Ma: positives
   Stacking gut; Daneshkah/Zhu: negatives Lean gut). **Nicht als Regeln übernehmen, sondern als
   Startbereich für die DOE in Phase 9.**

---

## Frage 5 — Axiale Maschinen

### Was im Text steht

**[W23] behandelt axiale Maschinen überhaupt nicht.** Der Gegenstand ist ausdrücklich auf reversible
Pumpturbinen und Francis-Turbinen beschränkt (Titel; S. 2, Aufbau; S. 10, Abschnitt 4). Die einzige
axiale Arbeit im Literaturverzeichnis ist Ref. [9], Peng u. a. 2002, „Design optimization of axial
flow hydraulic turbine runner: Part I—An improved Q3D inverse method" — und die ist **quasi-3D**,
nicht das 3D-Zangeneh-Verfahren.

**[Y19] nennt axiale Anwendungen, aber nur im Verzeichnis und in der Tabelle, nicht im Fließtext.**
- S. 2 nennt allgemein Anwendungsfelder „pumps, turbines, compressors, diffusers, inducers"; axiale
  Wasserturbinen kommen darin nicht vor. Die als [3] und [4] zitierten axialen Arbeiten (Peng u. a.,
  Cao u. a.) werden ausdrücklich der **Q3D-Vorstufe** zugerechnet: „the IDM developed from
  two-dimensional to quasi three-dimensional [3,4]" (S. 2).
- S. 14, Tab. 1, Zeile „Compressor/Fan" verweist auf Ref. [51] = Maillard & Zangeneh, „Application of
  3D Inverse Design Based Multi-Objective Optimization of Axial Cooling Fan with Large Tip Gap"
  (S. 18) — **eine axiale 3D-IDM-Anwendung, im Fließtext nicht erläutert.**
- Ref. [74] = Boselli & Zangeneh, „An Inverse Design Based Methodology for Rapid 3D
  Multi-objective/multidisciplinary of Axial Turbines", ASME Turbo Expo 2011 (S. 19) — **axiale
  Turbinen mit dem 3D-IDM, ebenfalls im Fließtext nicht erläutert.** In Tab. 1 tauchen daraus die
  Zielgrößen „leakage loss, profile loss" auf.
- Weitere axiale, aber nicht Zangeneh-basierte Verfahren: Ref. [40] Qiu, Ji, Dang „Three-Dimensional
  Viscous Inverse Method for Axial Blade Design" (S. 19); Ref. [28] Roidl & Ghaly „Dual Point Redesign
  of Axial Turbines Using a Viscous Inverse Design Method" (S. 18); Ref. [33] Roidl & Ghaly,
  J. Turbomach. 133 (2010) 011009 (S. 18).

**Die Randbedingungen der umfangsgemittelten Strömung, wie [Y19] sie formuliert** (S. 4):
- an Wänden: ϕ = const;
- an der stromauf- und stromabwärtigen Berandung: −(1/r) ∂Ψ/∂s = V_∞·n, „where s is the distance
  along the boundaries, n is the unit vector perpendicular to the boundaries, and V_∞ is the
  circumferentially-averaged velocity vector at the boundaries";
- für den periodischen Anteil (S. 5): Φ_m = 0 stromauf und stromab, ∂Φ_m/∂n am Nabe/Kranz-Rand.

Es steht **keine** Aussage im Text, die die Ein- oder Austrittsberandung geometrisch festlegt
(„gleichförmig radial", „gleichförmig axial" o. Ä.). Die Grundannahme (1) lautet allerdings
([Y19], S. 3): „the flow is steady and **the incoming flow is uniform and irrotational**".

**Die einzigen zwei Schwierigkeiten, die [Y19] für die Methodenfamilie benennt** (S. 5, Abschnitt 2.4)
— beide betreffen genau den axialen Grenzfall:
1. **Wirbelbeleg-Singularität an den Berandungen.** „if the blades are not perpendicular to the
   endwalls, the vortex sheet, which represents the blade, will result in infinite velocity induced by
   the vortex system. To avoid this type of velocity singularity, it is necessary to set the normal
   gradient of both the circumferentially-averaged velocity circulation rV_θ and the wrap angle f to
   zero at the endwalls. … This condition is an essential one for the convergency of the present IDM."
2. **Nabenseitige Divergenz aus Gl. (17).** ∂f/∂s = (V_θ − ωr)/(r V_s), und dazu wörtlich: „when the
   radius and meridional velocity is small, which is usually the case along the hub streamline, the
   denominator on the right side … is very small, resulting in an unacceptably large value of the wrap
   angle. In this case, **the convergency problem is inevitable**; however, it can be solved by
   carefully setting a V_θ-distribution that closely follows the peripheral speed of the blade.
   In other words, the specified blade loading distribution should match the meridional channel
   reasonably to avoid the convergency problem or highly-twisted blade geometry."

### Lücke

**Weder [Y19] noch [W23] behandelt die Anwendung des 3D-Zangeneh-Verfahrens auf axiale
Wasserturbinen (Kaplan, Propeller, Rohrturbine).** Es gibt in beiden Arbeiten:
- keine axiale Wasserturbinen-Anwendung im Fließtext,
- keine Diskussion der Ein-/Austrittsrandbedingung für einen Kreisring bei konstantem z,
- keine Behandlung von Spaltströmung oder Nabenverhältnis,
- keine Aussage zur geringen Gitterdichte / kleinen Meridiankrümmung axialer Laufräder.

Die im Fahrplan formulierte Vermutung (Phase 8: axiale Laufräder sind der empfindlichere Grenzfall)
wird von diesen beiden Arbeiten **weder bestätigt noch widerlegt** — sie äußern sich nicht dazu.

### Meine Folgerung

1. **Die Randbedingung ist in der allgemeinen Formulierung nicht Francis-spezifisch.** [Y19], S. 4
   fordert an der Ein- und Austrittsberandung eine vorgegebene **Normalkomponente** V_∞·n. Für einen
   Kreisring bei konstantem z ist n = e_z und die Vorgabe lautet V_z(r) — also ein vorgegebenes
   Axialgeschwindigkeitsprofil. Die im Fahrplan als problematisch benannte Francis-Randbedingung
   („Eintritt gleichförmig radial") ist eine **Spezialisierung der Referenzimplementierung**, keine
   Eigenschaft der Methode. Das entschärft die Sorge, ist aber aus [Y19] nur ableitbar, nicht belegt —
   [Y19] sagt zum axialen Fall nichts.
2. **Zwei konkrete axiale Schwierigkeiten sind aus [Y19] S. 5 ableitbar, und beide sind für uns
   relevant:**
   - Gl. (17) im Nabenschnitt einer Axialmaschine: r ist klein, V_θ − ωr ≈ −ωr ist betragsgroß,
     V_s moderat → ∂f/∂s groß. Genau der von [Y19] als „convergency problem inevitable" bezeichnete
     Fall. Bei einer Kaplan- oder Rohrturbine mit kleinem Nabenverhältnis tritt das systematisch auf.
     **Gegenmaßnahme nach [Y19]: die vorgegebene V_θ-Verteilung muss der Umfangsgeschwindigkeit
     folgen — das ist eine Vorgabe an die spannweitige Belastungsverteilung, kein Solverparameter.**
     Das gehört als Vorabprüfung („∂f/∂s-Schätzung aus der Vorauslegung") in Phase 1/5, damit die
     Divergenz nicht erst in Phase 4 auffällt.
   - Die Forderung ∂(rV_θ)/∂n = ∂f/∂n = 0 an Nabe und Kranz kollidiert mit der bei Axialmaschinen
     üblichen, über die Spannweite stark veränderlichen Belastung: die Verteilung muss an beiden
     Rändern mit Nullsteigung auslaufen. **Das ist eine bislang nicht notierte Formvorschrift für
     Phase 5 und gleichzeitig ein Hinweis, dass Frage 1 und Frage 5 dieselbe Wurzel haben.**
3. Der Wert von Φ_m = 0 an den stromauf-/stromabwärtigen Berandungen setzt voraus, dass die
   Berandungen weit genug von der Schaufel entfernt liegen, dass der periodische Anteil abgeklungen
   ist. Bei kleiner Schaufelzahl (Kaplan: 4–6) klingt e^{-mB·Abstand} langsamer ab als bei einem
   Francis-Laufrad mit 13–17 Schaufeln. **Folge: der Rechenbereich muss bei Axialmaschinen axial
   deutlich länger sein; als Netzkriterium in Phase 2 aufnehmen.** (Meine Folgerung, nicht im Text.)

---

## Verlustmodelle, Wirkungsgradkorrelationen — Ausbeute für Phase 6

**Keine der beiden Arbeiten enthält ein Verlustmodell oder eine Wirkungsgradkorrelation.**
Das ist ein klares Negativergebnis: für Phase 6 sind beide Arbeiten unbrauchbar, was quantitative
Verlustrechnung betrifft. Verwertbar sind nur die folgenden Bausteine:

| Baustein | Inhalt | Stelle |
|---|---|---|
| Sekundärströmungs-Kinematik | W·∇(W·Ω) = 2Ω·(W·∇)W + Ω·(2ω×W); W·Ω ist die streamwise-Wirbelkomponente = „Sekundärströmung"; Sekundärströmung entsteht, wo Stromlinienkrümmung oder Coriolis in Wirbelrichtung wirken | [Y19] S. 7, Gl. (19) |
| Reduzierter statischer Druck | P_r = p − ρω²r²/2; Sekundärströmung entsteht, wo ∇P_r eine Komponente in Wirbelrichtung hat | [Y19] S. 7, Gl. (20); [W23] S. 7, Gl. (3) |
| Druckbeiwert-Kriterium | C_p = (rotary stagnation pressure − p*)/(0.5 ρ U_t²), zu optimieren auf der Saugfläche | [W23] S. 7, Gl. (4) |
| Richardson-Stabilitätskriterium | Ri_ω = 2ω/(dW/dy), Ri_c = (W/R)/(dW/dy); stabil für Ri > 0 | [W23] S. 5, Gl. (1)/(2), nach Balje 1978 |
| Jet-Wake-Mechanismus | Coriolis überwiegt Zentrifugal → hohe W zur Druckseite, niedrige W zur Saugseite; im Meridianschnitt wandert energiearmes Fluid zum Kranz (Ric > 0) | [W23] S. 6/7 |
| Verlust*größen*, die in Optimierungen als Zielfunktionen dienen | „profile loss", „secondary loss factor", „entropy, blockage", „leakage loss, profile loss", „peak stress", „choke margin", „mass flow parameter", „NPSHr", „minimum pressure on blade surfaces", „maximum slope in flow-head curve", „shut-off power/head" | [Y19] S. 14, Tab. 1 |
| Verlust-gegen-Belastung-Regel | „to suppress secondary flows and increase the efficiency in pump mode, a moderate aft-loaded hub loading distribution is suggested, whereas to minimize the profile loss and increase the efficiency in turbine mode, a very strong fore-loaded streamwise loading distribution on the hub was suggested" | [W23] S. 12 (Wang u. a., nach Zangeneh u. a. 1999) |
| Viskose Effekte im Inversverfahren | einführbar über Blockage-, Wirbel- oder Entropiegradientterme in einem interaktiven Verfahren | [Y19] S. 2 (Ref. [23] = Zangeneh 1994); [W23] S. 4 (Ref. [41]) |
| Erreichte Wirkungsgradgewinne (Größenordnung) | Borges radial: +1,4 % gegen konventionell ([W23] S. 3); Liu u. a.: +0,6 % Pumpe / +0,7 % Turbine ([W23] S. 12); Wang u. a.: +2 % Turbinenbetrieb ([W23] S. 11); Hu u. a. Splitter: +0,34 % Pumpe / +2,07 % Turbine ([W23] S. 12); Hu u. a. 2023: +0,45 % Pumpen-Bestpunkt, +0,12 % Turbine-Nennpunkt, **+9,2 % bei 40 % Leistung**, NPSHr −0,36 m ([W23] S. 13); Ma u. a. Francis: +0,37 bis +0,91 % ([W23] S. 14) | |

**Meine Folgerung:** Die Größenordnung der erreichbaren Gewinne im Nennpunkt liegt bei
**0,3 bis 1 %**, im Teillastbereich deutlich höher (bis +9 %). Das ist die realistische Zielmarke für
Phase 9 und gleichzeitig das Genauigkeitsniveau, das die Bewertungskette in Phase 6/7 auflösen muss.
Ein Verlustmodell, das schlechter als 0,3 % auflöst, kann diese Optimierung nicht führen — dann
entscheidet nur die CFD. Denton bleibt also auf der Beschaffungsliste.

## Optimierung — Ausbeute für Phase 9

**Prozesskette**, [Y19] S. 13, Bild 13 und S. 12/13:
Meridianform festlegen → Schaufel-Parametrisierung über das Inversverfahren samt
Variationsbereichen → orthogonale DOE → Inversentwurf je Konfiguration → CFD → Least-Squares-Regression
zum RSM → MOGA-Suche → Trade-off-Auswahl → CFD-Nachprüfung („Agree with the RSM model?") →
bei Abweichung RSM aktualisieren.

**Begründung, warum das mit dem Inversverfahren besser funktioniert als mit Geometrieparametern**
([Y19] S. 14): die strömungsmechanischen Parameter wirken direkter auf die Leistung, der Zusammenhang
zur Zielgröße ist glatter (günstig für Surrogatmodelle), und es braucht **weniger** Parameter als eine
Geometrie-Parametrisierung. „the number of the parameters is less than 10 in most cases" (S. 14/15).

**Verwendete Algorithmen** ([Y19] S. 14, Tab. 1): DOE, PSA (Parameter-Sensitivitätsanalyse), RSM,
RBF, RBNN (Radial-Basis-Neuronennetz), MOGA, NSGA-II, SLP, EP, SA, GA, Adjoint; FEA für
Mehrdisziplin-Optimierung (Spitzenspannung, Strukturintegrität, Refs. [59], [65], [72]).

**Warnung für Phase 9**, [W23] S. 15: „the IDM applications so far proposed have not considered the
typical transient phenomena characterizing the fluid flow in hydraulic turbines" — und [W23] S. 4:
„all applications currently do not take into account the unsteady behavior of the flow and thus do not
directly address the important aspect of the instability of turbomachinery."

---

## Beschaffungsempfehlung

### Für Frage 1 — spannweitig veränderliche Arbeit, Austrittsdrall (Priorität 1)

1. **Watanabe, H.; Harada, H.: „Suppression of Secondary Flows in a Turbine Nozzle with Controlled
   Stacking Shape and Exit Circulation by 3D Inverse Design Method."** ASME Turbo Expo, Indianapolis,
   7.–10.6.1999, Vol. 1. — [Y19] Ref. [47], S. 18. **Die einzige Quelle in beiden
   Literaturverzeichnissen, deren Titel die gesteuerte Austrittszirkulation ausdrücklich nennt.
   Höchste Priorität für Frage 1.**
2. **Zangeneh, M.; Goto, A.; Harada, H.: „On the Design Criteria for Suppression of Secondary Flows in
   Centrifugal and Mixed Flow Impellers."** J. Turbomach. **120** (1998) 723–735
   — [Y19] Ref. [43], S. 17; [W23] Ref. [49]. Die Ursprungsarbeit aller
   Nabe/Kranz-Belastungsregeln, inklusive der spannweitigen Vorgabe.
3. **Zangeneh, M.; Goto, A.; Harada, H.: „On the Role of Three-Dimensional Inverse Design Methods in
   Turbomachinery Shape Optimization."** Proc. IMechE Part C **213** (1999) 27–42
   — [Y19] Ref. [49], S. 18; [W23] Ref. [50]. **Die von [W23] als Quelle
   der Parametrisierung (N_C, N_D, SLOPE, DRVT) genannte Arbeit — Pflicht für Phase 5.**
4. **Zangeneh, M.: „An Inverse Design Method for Radial Turbomachines."** VKI Lecture Series,
   Sint-Genesius-Rode 1992 — [W23] Ref. [17]. Vorlesungsskript; solche Skripte sind bei
   Randbedingungen und Parametrisierung meist deutlich expliziter als die Zeitschriftenfassung.
5. **Zangeneh, M.: „Inverse Design of Centrifugal Compressor Vaned Diffusers in Inlet Shear Flows."**
   J. Turbomach. **118** (1996) 385–393 — [Y19] Ref. [15], S. 16.
   Behandelt **ungleichförmige Zuströmung** — der einzige Beleg in beiden Verzeichnissen dafür, dass
   die Annahme „uniform incoming flow" aufgehoben werden kann. Relevant für Fragen 1 und 5.
6. **Zangeneh, M.; Dawes, W. N.; Hawthorne, W. R.: „Three-Dimensional Flow in Radial-Inflow
   Turbines."** ASME Paper 88-GT-103, 1988 — [W23] Ref. [48]. Grundlage der reduzierten-Druck-
   Formulierung.

### Für Frage 5 — axiale Maschinen (Priorität 1)

7. **Boselli, P.; Zangeneh, M.: „An Inverse Design Based Methodology for Rapid 3D
   Multi-objective/Multidisciplinary Optimization of Axial Turbines."** ASME Turbo Expo 2011,
   Vancouver, 6.–10.6.2011 — [Y19] Ref. [74], S. 19. **Die einzige Arbeit in beiden Verzeichnissen,
   die das 3D-Zangeneh-Verfahren auf axiale Turbinen anwendet. Höchste Priorität für Frage 5.**
8. **Maillard, M.; Zangeneh, M.: „Application of 3D Inverse Design Based Multi-Objective Optimization
   of Axial Cooling Fan with Large Tip Gap."** SAE Technical Paper, Detroit 2014 — [Y19] Ref. [51],
   S. 18. Axialer Läufer **mit Spaltströmung** — der Fahrplan nennt die Spaltströmung als bekannte
   Modellgrenze bei Kaplan; hier ist sie im Inversdesign-Kontext behandelt.
9. **Peng, G.; Cao, S.; Ishizuka, M.; Hayama, S.: „Design Optimization of Axial Flow Hydraulic Turbine
   Runner: Part I — An Improved Q3D Inverse Method."** Int. J. Numer. Methods Fluids **39** (2002)
   517–531 — [Y19] Ref. [3], S. 16; [W23] Ref. [9]. **Die einzige axiale
   *Wasserturbine* in beiden Verzeichnissen.** Q3D, also nicht unser Verfahren, aber die
   Randbedingungs- und Verwindungsdiskussion für die Axialmaschine ist dort zu erwarten.
   Teil II mitbeschaffen.
10. **Qiu, X.; Ji, M.; Dang, T.: „Three-Dimensional Viscous Inverse Method for Axial Blade Design."**
    Inverse Probl. Sci. Eng. **17** (2009) 1019–1036 — [Y19] Ref. [40], S. 19. Alternative
    Methodenfamilie (Euler/Navier-Stokes-basiert, vorgegebene Druckverteilung) speziell für axiale
    Schaufeln; als Quervergleich, falls das Zangeneh-Verfahren im axialen Grenzfall zickt.
11. **Tan, C. S.; Hawthorne, W. R.; McCune, J. E.; Wang, C.: „Theory of Blade Design for Large
    Deflections: Part II — Annular Cascades."** J. Eng. Gas Turbines Power **106** (1984) 354–365 —
    steht bereits auf der Fahrplan-Liste, **rückt aber für den axialen Fall von Rang 4 auf Rang 1**:
    das Ringgitter ist die axiale Geometrie, in der die Methodenfamilie ursprünglich formuliert wurde.

### Nachrangig, aber nützlich

12. Zangeneh, M.: „Inviscid-Viscous Interaction Method for Three-Dimensional Inverse Design of
    Centrifugal Impellers." J. Turbomach. **116** (1994) 280–290 — [Y19] Ref. [23]. Der einzige
    genannte Weg, Viskosität ins Inversverfahren zu holen (Blockage-/Wirbel-/Entropieterme).
    Für Phase 6.
13. Wu, C. H.: NACA-TN-2604 (1952) — [Y19] Ref. [5]. Frei über NASA NTRS. Für den Q3D-Quervergleich.
14. Balje, O. E.: „A Model for Centrifugal Compressor Rotors." Trans. ASME J. Eng. Power **100**
    (1978) 148–158 — [W23] Ref. [47]. Ursprung der Richardson-Kriterien (Frage 4, CFD-freies
    Kriterium).
15. Zanetti, G.; Cavazzini, G.; Santolin, A.: „Three-dimensional evolution of the flow unsteadiness in
    the S-shape of pump-turbines and its correlation with the runner geometry." J. Energy Storage
    **57** (2022) 106176 — [W23] Ref. [57]. Für den Kennfeld-/Stabilitätsteil von Phase 6.
16. Kerschberger, P.; Gehrer, A.: IOP Conf. Ser. Earth Environ. Sci. **12** (2010) 012039 —
    [W23] Ref. [59]. **Frei zugänglich (IOP Open Access).** Inversdesign + CFD + Modellversuch für
    eine Pumpturbine niedriger Fallhöhe; enthält Eingabeparameterliste und Modellversuchsvergleich.
17. Daneshkah, K.; Zangeneh, M.: IOP Conf. Ser. Earth Environ. Sci. **12** (2010) 012058 —
    [Y19] Ref. [13]; [W23] Ref. [73]. **Frei zugänglich.** Steht schon in Fahrplan-Punkt 9; hier
    bestätigt als Quelle der −15/−30/−45°-Stapelstudie.
18. Ma, Z.; Zhu, B.; Rao, C.; Shangguan, Y.: „Comprehensive Hydraulic Improvement and Parametric
    Analysis of a Francis Turbine Runner." Energies **12** (2019) 307 — [W23] Ref. [74].
    **Frei zugänglich (MDPI).** Enthält die 7-Variablen-Dreisegment-Parametrisierung eines
    Francis-Läufers samt Suchraum — direkte Vorlage für Phase 5 und 9.

---

## Zusammenfassung der Lücken

| Frage | Status in [Y19] / [W23] |
|---|---|
| 1 — spannweitig veränderliche **Arbeit**, Ersatz für rC_θ,aus = 0 | **unbeantwortet in beiden Arbeiten.** Belegt ist nur spannweitig veränderliche Belastungs*form* bei linearer Interpolation zwischen Nabe und Kranz. |
| 2 — Belastungsparametrisierung | **beantwortet** ([W23] S. 8/9): Dreisegment, 4 Parameter je Stromlinie (N_C, N_D, SLOPE, DRVT), Zahlenwerte für Pumpen. Keine NURBS. Kein Hinterkantenparameter, keine Turbinen-Zahlenwerte. |
| 3 — Stapelbedingung, Lean | **beantwortet, aber mit widersprüchlichen Vorzeichenkonventionen.** Mechanismus, Wirkung auf Wirkungsgrad/Sekundärströmung/Kavitation/Stabilität und Wertebereiche (±10°, −15/−30/−45°) sind belegt. |
| 4 — Kavitation, σ | **beantwortet im negativen Sinn:** kein Kavitationsmodell im Inversverfahren ([Y19] S. 11), σ/NPSH kommt aus CFD oder Versuch. CFD-freie Ersatzkriterien vorhanden (C_p auf der Saugfläche, Richardson-Zahlen, Ort des Belastungsmaximums). Die Kennzahl σ selbst kommt in keiner der beiden Arbeiten vor. |
| 5 — axiale Maschinen | **unbeantwortet in beiden Arbeiten.** [W23] behandelt nur RPT/Francis. [Y19] nennt zwei axiale 3D-IDM-Arbeiten nur im Verzeichnis. Zwei axial-relevante Konvergenzprobleme sind aber allgemein benannt ([Y19] S. 5). |
| Verlustmodelle, η-Korrelationen | **kein Modell, keine Korrelation in beiden Arbeiten.** Nur Zielgrößenlisten und Größenordnungen der Gewinne. |
