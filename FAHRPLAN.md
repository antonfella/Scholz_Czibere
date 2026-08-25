# Fahrplan: Inverses 3D-Designprogramm für axiale und diagonale Wasserturbinen

Dieses Dokument sagt, **wohin** es geht. Wo das Projekt gerade steht, was
entschieden ist und woran man wieder anknüpft, sagt **[`PROJEKTSTAND.md`](PROJEKTSTAND.md)**.

Literaturbasis und Beschaffungsstand: `Literatur/README.md`. Die Einzelauswertungen
zu Phase 0 liegen unter `Referenz/_phase0/`.

## Stand der Phasen (14.08.2026)

| Phase | Stand |
|---|---|
| 0 — Literatur und Referenzimplementierung | **abgeschlossen** 13.08.2026 |
| 1 — Vorauslegung und Meridiankontur | **teilweise** — für den axialen Fall aus einer Vorlageschaufel gelöst, keine eigene Konturvorschrift |
| 2 — Umfangsgemittelter Löser | **abgeschlossen** — `meanflow.py`, gegen das Orakel abgeglichen |
| 3 — Periodischer Anteil | **abgeschlossen mit Vorbehalt** — `periodic.py` läuft; die AGARD-Abnahme steht aus, ist aber auf nachrangig gestuft (Faktor B wirkt nur mit 0,96°) |
| 4 — Inverse Iteration | **abgeschlossen** bis auf den Roundtrip-Test, der die CFD braucht |
| 5 — Belastungsparametrisierung und Dickenaufbau | **abgeschlossen** — `loading.py`, drei Stützstellen statt zwei |
| 6 — Verluste, Kavitation, Kennfeld | **nicht begonnen**; Kavitationsvorprüfung liegt gerechnet vor, ist aber zurückgestellt |
| 7 — Geometrieexport und CFD-Validierung | **Export fertig**, Validierung offen — der Engpass |
| 8 — Axial, dann diagonal | axial umgesetzt, diagonal nicht begonnen |
| 9 — Optimierung | nicht begonnen |

Ergebnis dieser Phasen ist eine lauffähige Bibliothek (`src/inverse_design/`, 14
Module, 94 Tests), eine Entwurfsoberfläche (`app/`) und eine konkrete Auslegung
(**MHN-1680**, `Referenz/_mhn/`) samt CFD-Paket.

## Entscheidung und ihre Konsequenz

**Kern des Programms: 3D-Inversverfahren vom Zangeneh-Typ.** Vorgegeben wird die
Schaufelbelastung als Verteilung der Drehimpulsdichte r·c_u über Meridiankoordinate und
Spannweite; gesucht ist die Schaufelmittelfläche (Umschlingungswinkel f).

Das ist eine bewusste Abweichung von der klassischen Route, und sie verschiebt die Rolle der
beschafften Literatur. Klar benannt, damit später niemand darüber stolpert:

| Werk | Rolle im gewählten Pfad |
|---|---|
| Czibere 1964 | **nicht mehr Kern.** Wird Vergleichsverfahren und Quelle für die Kennlinienauswertung (Gl. 5.19–5.23: stoßfreie Lieferzahl, drallfreie Abströmung, ψ̄_th(φ̄)) |
| Scholz VDI-FH 442 Teil II | Profilentwurf ebenes Gitter — Quervergleich, Profilfamilien |
| Schlichting VDI-FH 447 (Gitter-Abwindtafeln) | **Verifikationsdatensatz** für den 2D-Grenzfall des neuen Solvers |
| Krüger 1958 (Druckverteilung gerade + radiale Gitter) | **Verifikationsdatensatz**, besonders für den diagonalen/radialen Ausbau |
| Scholz 1965 / AGARD-AG-220 | Verlustbeiwerte, Umlenkfähigkeit, Ablösekriterien, Profilsystematik |
| Thomann | Hauptabmessungen, Schaufel- und Profillängen in der Vorauslegung |
| MDPI-Papiere im Ordner (Energies 2019/2020, Water 2023) | **jetzt Primärliteratur** |

Die alte Literatur wird also nicht wertlos — sie wandert von „Bauplan" zu „Prüfstand und
Datenbasis". Der Prüfstand-Anteil ist real: Schlichtings Abwindtafeln und Krügers
Druckverteilungen sind Zahlenmaterial, mit dem sich der neue Solver ohne CFD gegenprüfen lässt.

**Reicht die vorhandene Literatur für den gewählten Pfad?** Nein. Die tragenden Arbeiten des
Zangeneh-Verfahrens fehlen und müssen in Phase 0 beschafft werden (siehe unten). Der eine
Glücksfall: die validierte Open-Source-Implementierung für Francis-Laufräder liegt bereits als
`Literatur/13_Energies_2020_OpenSource-3D-Inverse-Design-Francis-Runners.pdf` vor — das ist
Referenzimplementierung und Validierungsfall in einem.

## Zu beschaffende Kernliteratur (Phase 0)

Bibliografisch über Crossref verifiziert:

1. **Zangeneh, M.: „A compressible three-dimensional design method for radial and mixed flow
   turbomachinery blades."** Int. J. Numer. Methods Fluids **13** (1991), S. 599–624.
   DOI 10.1002/fld.1650130505 — **die Referenzarbeit des gewählten Ansatzes.**
2. **Zangeneh, M.; Hawthorne, W. R.: „A Fully Compressible Three Dimensional Inverse Design
   Method Applicable to Radial and Mixed Flow Turbomachines."** ASME 1990, Paper 90-GT-198.
   DOI 10.1115/90-GT-198.
3. **Hawthorne, W. R.; Wang, C.; Tan, C. S.; McCune, J. E.: „Theory of Blade Design for Large
   Deflections: Part I — Two-Dimensional Cascade."** J. Eng. Gas Turbines Power **106** (1984),
   S. 346–353. DOI 10.1115/1.3239571.
4. **Tan, C. S.; Hawthorne, W. R.; McCune, J. E.; Wang, C.: „… Part II — Annular Cascades."**
   ebd., S. 354–365. DOI 10.1115/1.3239572.
   → Teile I und II sind die theoretische Grundlage (Clebsch-Formulierung, Zerlegung in
   umfangsgemittelten und periodischen Anteil), auf der Zangeneh aufsetzt. Ohne diese beiden
   ist die Herleitung in Zangeneh 1991 schwer nachvollziehbar.

Ergänzend, nicht blockierend: Borges (inkompressibles radiales Inversdesign), Zangeneh & Goto
zu Pumpenlaufrädern, Denton: „Loss Mechanisms in Turbomachines" (1993) für das Verlustmodell,
IEC 60193 für Kavitations- und Modellversuchsdefinitionen.

### Reihenfolge nach Abschluss von Phase 0 geändert

Die obige Liste bleibt richtig, aber die Prioritäten haben sich verschoben. Maßgeblich ist jetzt:

| Rang | Werk | Grund der Änderung |
|---|---|---|
| 1 | **Borges 1990, Teil I** (DOI 10.1115/1.2927666) | inkompressibel bei beliebiger Meridiangeometrie — näher am eigenen Fall als Zangeneh; zugleich eine Hälfte des von Leguizamón & Avellan gemeldeten Widerspruchs. Stand vorher nur unter „ergänzend" |
| 2 | **Tan u. a. 1984, Teil II** (Ringgitter) | für den axialen Fall die tragende Konfiguration — aufgestiegen von Rang 4 |
| 3 | **Hawthorne u. a. 1984, Teil I** | ebenes Gitter, theoretische Grundlage |
| 4 | **Zangeneh 1991** | bleibt Referenzarbeit, aber der Aufsatz benennt selbst Inkonsistenzen gegenüber Borges |
| — | ~~ASME 90-GT-198~~ | **nicht bestellen** — Konferenzvorfassung von Zangeneh 1991 und darin enthalten; einziger Titel ohne gesicherten Bibliotheksweg |

**Titelkorrektur:** Borges' Verlagstitel lautet „A Three-Dimensional Inverse **Method** for
Turbomachinery" — ohne „design". Die verbreitete Form stammt aus dem Literaturverzeichnis von
Leguizamón & Avellan.

**Keiner dieser Titel blockiert den Baubeginn.** Mit dem CC-BY-Aufsatz und Yang 1991
(`Literatur/59_…`) liegen zwei unabhängige vollständige Herleitungen vor. Die Originale werden
gebraucht, um den Borges-Zangeneh-Widerspruch aufzulösen — nicht, um anzufangen.

Bestellliste mit Signaturen: `Referenz/PHASE0_Referenzimplementierung.md`, Abschnitt 11.2.

## Was das Verfahren vorgibt und was es löst

- **Vorgegeben:** Meridiankontur (Nabe/Kranz), Schaufelzahl, Dickenverteilung normal zur
  Mittelfläche, Verteilung von r·c_u über Meridian und Spannweite, Stapelbedingung
  (Umschlingungswinkel an einer Spannweitenstation).
- **Gesucht:** Schaufelmittelfläche, iterativ über die Tangentialitätsbedingung — die mittlere
  Stromfläche muss mit der mittleren Geschwindigkeit fluchten.
- **Strömungsmodell:** reibungsfrei; Schaufel wird durch gebundene und freie Wirbelbeläge
  ersetzt; Geschwindigkeitsfeld = umfangsgemittelter Anteil + periodischer Anteil (Fourierreihe).
- **Harte Konsistenzbedingung:** das Integral der vorgegebenen Belastung über den Meridian muss
  die Euler-Arbeit treffen, ∫ ∂(r·c_u)/∂m dm = Δ(r·c_u) = g·H_th/ω. Wird das verletzt, ist das
  Inversproblem inkonsistent gestellt und die Iteration läuft in eine Geometrie, die die
  Fallhöhe nicht liefert.
  **Korrektur nach Phase 0:** die Referenzimplementierung löst das eleganter — die
  Belastungsverteilung wird auf Integral eins normiert und mit r·c̄_θ,ein = E/ω skaliert; der
  Nutzer gibt nur die *Form* vor, nie den Betrag. Die Bedingung ist damit strukturell erfüllt und
  die Assertion überflüssig. **Diese Normierung ist zu übernehmen.** Verpflichtend wird die
  Assertion erst, sobald spannweitig veränderliche Arbeit zugelassen wird — dann trägt die
  Normierung nicht mehr.

## Ergebnisse aus Phase 0 (Stand 13.08.2026)

Die Referenzimplementierung ist ausgewertet: **Leguizamón, S.; Avellan, F.: „Open-Source
Implementation and Validation of a 3D Inverse Design Method for Francis Turbine Runners",
Energies 13 (2020) 2020**, EPFL Laboratory for Hydraulic Machines. Der Quellcode liegt als
`Literatur/40_Leguizamon_2020_InverseDesign_MATLAB-Code_s001.zip` vor.

**1. Herkunftslinie des Verfahrens, damit die Beschaffung stimmt.**
Tan u. a. 1984 (Ringgitter, unendlich dünne Schaufeln) → **Borges 1990** (Meridiankanal
beliebiger Geometrie) → **Zangeneh 1991** (kompressibel, endliche Dicke). Kommerziell umgesetzt
als TURBOdesign.

**2. Warnung, die die Literaturpriorität ändert.** Die Autoren stellen fest, dass zwischen
Borges und Zangeneh **mathematische Inkonsistenzen in der Endform der Gleichungen im
krummlinigen Koordinatensystem** bestehen, „which hinder independent implementations of the
method". Ihre Arbeit konsolidiert die Herleitung.
→ **Implementierungsgrundlage ist Leguizamón & Avellan 2020, nicht Zangeneh 1991 allein.**
Borges Teil I und II gehören zusätzlich auf die Beschaffungsliste (DOI 10.1115/1.2927666 und
10.1115/1.2927667).

**3. Der Code ist GPL-3.0 — ENTSCHIEDEN am 13.08.2026: Clean-Room mit engem Orakelabgleich.**
Ein Port nach Python wäre ein abgeleitetes Werk; die Copyleft-Pflicht würde bei Weitergabe auf
alles übergreifen, was mit ihm zu einem Programm verbunden ist — Verlustmodelle, Bewertungskette,
`.rtzt`-Anbindung, Optimierung. Das ist das Firmen-Know-how; der Methodenkern ist publiziert und
als Geheimnis wertlos. Ein Port ist zudem nicht rückgängig zu machen.

Ausschlaggebend für die Entscheidung war ein Fund aus Phase 0: mit **Yang 1991** (MIT-Dissertation,
Betreuer C. S. Tan, `Literatur/59_…`) liegt neben dem CC-BY-Aufsatz eine **zweite unabhängige,
vollständige Herleitung** vor. Der Clean-Room kostet damit kaum noch Mehraufwand.

**Arbeitsanweisung:** geschrieben wird aus Aufsatz (CC BY) und Yang 1991. Die `.m`-Dateien werden
beim Implementieren nicht geöffnet. Ausführen und die Zahlen als Vergleichsorakel verwenden ist
ausdrücklich vorgesehen und löst keine Pflicht aus. Einzelheiten:
`Referenz/PHASE0_Referenzimplementierung.md`, Abschnitt 1.

**4. Die Modulstruktur des Referenzcodes ist unsere Architekturvorlage.** Sie deckt sich mit dem
Phasenschnitt und lässt sich direkt übernehmen:

| Referenzcode | Aufgabe | unsere Phase |
|---|---|---|
| `francisMeridionalChannel.m` | Meridiankanal aus Kennzahlen (Bovet-Konstruktion) | 1 |
| `calcBladeLoading.m`, `calcBladeThickness.m` | Vorgaben λ(r,z) und t_n(r,z) | 5 |
| `buildMesh.m`, `initFields.m`, `initPsi.m`, `nonLinspace.m` | Diskretisierung | 2 |
| `calcMeanVelField.m`, `solveMeanFlowSys.m` | umfangsgemittelte Strömung | 2 |
| `calcPeriodicVelField.m`, `solvePeriodicFlowSys.m` | periodischer Anteil, harmonische Zerlegung | 3 |
| `computeCamberSurf.m` | Schaufelmittelfläche, inverse Iteration | 4 |
| `calcVarGrad.m`, `calcVarLaplacian.m`, `checkConv.m` | Operatoren, Konvergenz | 2–4 |
| `outputResults.m` | Ausgabe, **nur Knotenkoordinaten** | 7 |

Der Ausgabeteil ist erklärtes Schwachstellen-Thema der Autoren („unnecessarily cumbersome") —
genau die Lücke, die unsere bestehende `.rtzt`-Kette schließt.

**5. Eingabegrößen des Verfahrens, bestätigt.** Fallhöhe H, Durchfluss Q, Drehzahl ω,
Schaufelzahl B; Meridiankanal aus Nabe, Kranz, Ein- und Austrittskante; Umschlingungswinkel f
entlang der Eintrittskante als Stapelbedingung; Dickenverteilung t_n normal zur Mittelfläche;
Belastung λ(r,z) = ∂(r·c̄_θ)/∂m̂. Dicke und Belastung werden an Nabe und Kranz vorgegeben und
über die Spannweite interpoliert.

**6. Einschränkungen der Referenzimplementierung — von den Autoren selbst benannt.**
Eintrittskante als stoßfrei angenommen, Drall am Austritt gleich null, und **die entzogene
Arbeit ist über die Spannweite konstant**. Wörtlich: „they limit the design space and may prevent
a widespread use of the method in real applications."
→ **Genau diese drei Annahmen muss unsere Fassung aufheben**, wenn spannweitig veränderliche
Belastung ausgelegt werden soll. Das ist der eigentliche Entwicklungsanteil, nicht der Nachbau.

**7. Belastbarkeit der Ergebnisse — wichtig für die Kavitationsbewertung.** Validierung gegen
Navier-Stokes zeigt: Geschwindigkeitsfelder gut, **Schaufeldruckverteilung nur näherungsweise**
(genäherte Impulsbilanz, symmetrische Aufteilung der Druckdifferenz, kein Staupunkt wegen
unendlich dünner Schaufeln). Die Mittelfläche selbst ist robust, weil sie überwiegend von den
mittleren Geschwindigkeitskomponenten abhängt, die der Blockagefaktor korrigiert.
→ **Folge für Thema C3: σ darf nicht aus der Druckverteilung des Inversverfahrens abgeleitet
werden, sondern muss aus der CFD kommen.** Das Inversverfahren liefert Geometrie, nicht
Kavitationsaussagen.

**8. Rollenverteilung quantifiziert.** Die CFD-Rechnung kostet rund **7000-mal** mehr als ein
Durchlauf des Inversverfahrens. Damit ist der Arbeitsablauf klar: Inversverfahren erzeugt
Kandidaten, CFD bewertet sie. Der im Aufsatz genannte Wirkungsgrad von 97,8 % ist kein
Maschinenwirkungsgrad — Leitapparat, Radseitenreibung und Spaltverluste sind nicht enthalten.

**9. Zusätzliche freie Quellen aus dem Literaturverzeichnis** (für Phase 1, 6 und E1):
Bovet 1963 (Meridiankanal-Konstruktion, EPFL Infoscience — **beschafft**); Daneshkah & Zangeneh 2010
(Einfluss von Belastungsverteilung und Stapelbedingung auf Wirkungsgrad und Kavitation — direkt
für Phase 5); Wang u. a. 2019 (Pump-as-Turbine, 3D-Inversdesign); Leguizamón u. a. 2017
(Kavitationsmechanismen in Kaplan-Turbinen); **Francis-99** als offener Testfall mit
Modellversuchsdaten.

## Phasenplan

Jede Phase hat ein Abnahmekriterium. Bei einem Inversverfahren ist das nicht Formalismus:
Fehler äußern sich nicht als Absturz, sondern als plausibel aussehende, falsche Geometrie.

### Phase 0 — Literatur und Referenzimplementierung — ABGESCHLOSSEN 13.08.2026
Kernliteratur 1–4 beschaffen. Die Open-Source-Francis-Implementierung (Energies 2020)
durcharbeiten, deren Testfall als Zielmarke festhalten.

*Abnahme — geändert:* Das ursprüngliche Kriterium („der publizierte Francis-Fall ist als
Datensatz rekonstruiert") ist aus der Quelle **nicht erreichbar** — der Aufsatz beziffert die
Belastungs- und Dickenkontrollpunkte des Validierungsfalls nicht („ähnlich Abbildung 2"). Auch
ist der mitgelieferte Treiberfall (n_q = 0,2396, 148,75 MW, 13 Schaufeln) **nicht** der
publizierte Validierungsfall (n_q = 0,338, 156,6 MW, 16 Schaufeln). An die Stelle tritt ein
zweigliedriger Anker:
1. **Zahlengleichheit gegen den Treiberfall**, gerechnet mit dem GPL-Code als Orakel — vollständig
   spezifiziert und der scharfe Test der eigenen Implementierung.
2. **Francis-99** als physikalischer Validierungsfall für Phase 7 — offene Geometrie, Netz,
   Druck- und LDA/PIV-Messdaten unter CC0 (DataverseNO, DOI 10.18710/HKQ2RF, /WLBL7M, /XNWZIC;
   Testfallberichte als `Literatur/53…56_*`). Besser als die alte Zielmarke, weil dort Messung
   statt nur CFD dahintersteht.

### Phase 1 — Vorauslegung und Meridiankontur — TEILWEISE
n_q und Kennzahlen, Hauptabmessungen nach Thomann, Nabe/Kranz-Kontur, Schaufelzahl,
Spannweitenverteilung von r·c_u (Freiwirbel oder abweichend), Dickenverteilung.
*Repos:* `Empirical_Correlation`, `KennfeldDrehzahl`.

**Stand 14.08.2026 — auf anderem Weg gelöst, die Lücke bleibt.** Für MHN-1680 kamen
Hauptabmessungen und Schaufelzahl als Vorgabe vom Anwender, Meridiankontur und
Dickenverteilung aus einer **Vorlageschaufel** (`Referenz/_mhn/vorlage_MHN1550.rtzt`,
auf den Zieldurchmesser skaliert). Das war für diesen Fall der richtige Weg — die
Vorlage ist eine gebaute Maschine derselben Bauart.

Eine **eigene Konturvorschrift** (Bovet, Thomann) ist damit **nicht** umgesetzt. Wer
ohne Vorlage entwerfen will, muss sie nachziehen; Bovet 1963 liegt vor, hat aber
keine Textebene und müsste abgetippt werden. Die genannte ∂f/∂s-Vorprüfung ist
ebenfalls nicht umgesetzt — der Bedarf trat nicht auf, weil die axiale Iteration
zuverlässig konvergierte (17 Durchläufe).

**Grundlage nach Phase 0:** Bovet 1963 liegt vor (`Literatur/50_…`), hat aber **keine Textebene** —
die Konstruktionsvorschrift muss abgetippt werden. Gegenprobe gegen die aus Bodner
digitalisierten Anhaltswerte (Siervo/Leva, Thomann, Akgün, Giesecke) ist möglich, weil die
Umrechnung gesichert ist: **n_q,Bodner = 157,8 · n_q,ref**. Bodners Verifikationsfall
n_q = 38,25 entspricht n_q,ref = 0,2424, sein Gültigkeitsbereich 26…80 dem Bereich
0,165…0,507 — der Leguizamón-Treiberfall liegt bei 0,2396, also dieselbe Maschinenklasse.
*Falle:* Bodners Thomann- und Akgün-Matrizen sind in n_q beschriftet, laufen aber über **n_s**;
ungeprüft übernommen ergibt das ein um etwa Faktor 3 falsches Laufrad.

**Neu aufzunehmen:** eine **∂f/∂s-Abschätzung als Konvergenz-Vorprüfung**. Aus
∂f/∂s = (V_θ − ωr)/(r·V_s) folgt bei kleinem Radius und kleiner Meridiangeschwindigkeit, dass die
inverse Iteration nicht konvergiert — das ist der Nabenschnitt einer Kaplan- oder Rohrturbine.
Billig, und verhindert, dass eine nicht konvergierbare Auslegung überhaupt in den Solver geht.

**Offene Lücke:** eine **Schaufelzahl-Korrelation existiert nicht** — weder bei Bodner noch in
den übrigen ausgewerteten Quellen. Die Schaufelzahl bleibt vorerst Vorgabe.

*Abnahme:* Euler-Bilanz geschlossen; Hauptabmessungen einer Referenzmaschine innerhalb der
Streubänder reproduziert. Maßstab dafür (Bodner, bei n_q = 38,25): Durchmesser ±10 %,
Kanalhöhe b₄ 44,75 %, Schaufellänge Faktor 2,4 zwischen den Anhalten.

### Phase 2 — Umfangsgemittelter Strömungslöser (Kern 1) — ABGESCHLOSSEN 14.08.2026
Achsensymmetrische, umfangsgemittelte Strömung im Meridiankanal mit Schaufelkraft aus der
vorgegebenen Belastung; Stromfunktions- oder Clebsch-Formulierung.
*Abnahme:* Massenbilanz geschlossen; Grenzfall r·c_u = const reproduziert die schaufellose
Lösung; Vergleich mit meridional gemittelter CFD einer bekannten Maschine.

**Umgesetzt als `src/inverse_design/meanflow.py`** (Stokes-Stromfunktion Ψ) auf dem
gemeinsamen Assemblierer `operators.py`. Abnahme erfüllt über die Ordnungsmessung
(zweite Ordnung, nachgewiesen) und den Orakelvergleich: mit Versperrungsfaktor auf
der rechten Seite Abweichung exakt null, ohne 1,58e-1 — daraus folgt D6.
Der CFD-Vergleich entfällt zugunsten des schärferen Orakeltests.

### Phase 3 — Periodischer Anteil (Kern 2)
Gebundene und freie Wirbelbeläge, periodische Geschwindigkeit als Fourierreihe, Einfluss der
endlichen Schaufelzahl.
*Abnahme:* **Hier zahlt sich die alte Literatur aus** — im 2D-Grenzfall (gerades Gitter, große
Nabenverhältnisse, kleine Meridiankrümmung) muss der Solver Schlichtings Abwindtafeln treffen.
Zusätzlich Weinig-Faktoren als analytischer Grenzfall.
**Verschärfung nach Phase 0:** der MATEC-Aufsatz 2022 ist als axialer Verifikationsfall
ausgefallen — er veröffentlicht keine einzige Zahl der entworfenen Geometrie, und die
Auslegungskette ist mit den publizierten Werten nachweislich nicht reproduzierbar (D wich um
+19 % ab; ausgelegt wurde in Pumpenbetrieb mit unveröffentlichten Parametern). Einzelheiten:
`Referenz/_phase0/auswertung_matec2022_axial.md`.

**Entwarnung, 13.08.2026 — der Verifikationsdatensatz liegt vor.** Damit ruhte die 2D-Verifikation
zunächst allein auf Schlichtings Abwindtafeln, einem noch zu beschaffenden Print-Titel. Die Daten
stehen aber in **AGARD-AG-220** (`Literatur/01_Scholz_1977_…`), das seit dem 13.08.2026 vorliegt:
Abschnitt 4.1.6.1 die vollständige Schlichting-Methode, Anhang Tafel I die Abwindfunktionen
(PDF-S. 552–560), und — wichtiger — Abschnitt 4.1.6.2 einen **vollständig durchgerechneten Fall**:
NACA 8410, t/l = 0,75, β_s = 60°, mit Sollwerten c_A(α), α* = 5,4°, c*_A = 0,793, α₀ = −9,3° und
der Saugseitenverteilung in Bild 4.13. Die dafür nötigen Abwindfunktionen sind in Tafel 4.8 bereits
ausgewertet, die Tafeln müssen für diesen Test also nicht digitalisiert werden.
→ **Schlichting VDI-FH 447 fällt damit von „hoch" auf nachrangig.** Einzelheiten, Zahlenwerte und
Digitalisierungsweg: `Referenz/PHASE3_Verifikationsdaten.md`.

*Abnahme, präzisiert:* der Solver muss im 2D-Grenzfall die Integralgrößen dieses Falls treffen
(c_A(α), α*, α₀) **und** die Verteilung über die Sehne aus Bild 4.13. Zusätzlich Weinig-Faktoren
als analytischer Grenzfall.

**Stand 14.08.2026 — umgesetzt, Abnahme ausgesetzt.** `src/inverse_design/periodic.py`
löst die Helmholtz-Gleichung für Φⁿ und läuft; zusätzlich eingebaut ist eine
**Aliasing-Schranke** (|Δ(nBf)| < π zwischen Knoten), die die reine Knotenzahl-
Heuristik ersetzt — bei B = 96 zerfielen die Harmonischen sonst nicht mehr monoton.

Die AGARD-Abnahme ist **nicht** durchgeführt: es fehlen Gl. (4.75) in voller Form und
Tafel 4.6 (`Referenz/AGARD_ABNAHME.md`). Sie war als Weg gedacht, die **Faktor-B-Frage**
zu entscheiden. Diese ist inzwischen vermessen — die beiden Skalierungen unterscheiden
sich auf den vorliegenden Entwurf um **0,96° Effektivwert, maximal 2,09°** im
Umschlingungswinkel. Damit ist die Abnahme von blockierend auf **nachrangig** gestuft.
Bei kleinerer Schaufelzahl oder höherer Belastung wäre sie wieder scharf.

### Phase 4 — Inverse Iteration — ABGESCHLOSSEN 14.08.2026 (Roundtrip offen)
Tangentialitätsbedingung, Update des Umschlingungswinkels, Stapelbedingung, Behandlung von
Vorder- und Hinterkante (stoßfreie Zuströmung, Kutta-Bedingung über verschwindende Belastung
an der Hinterkante), Unterrelaxation.
*Abnahme:* Konvergenz über mehrere Belastungsvarianten; **Roundtrip-Test** — die entworfene
Geometrie in ein unabhängiges Analyseverfahren (CFD) geben, die vorgegebene r·c_u-Verteilung muss
innerhalb festzulegender Toleranz herauskommen. Ohne diesen Test ist das Programm nicht abgenommen.

**Umgesetzt als `iterate.py` und `camber.py`** (Charakteristikenverfahren,
Prädiktor-Korrektor). Konvergenz über mehrere Belastungsvarianten erreicht;
Begrenzer werden protokolliert statt still hingenommen. Als *innerer* Ersatz für den
Roundtrip dient das **Drehmoment auf zwei unabhängigen Wegen** — Druckintegral gegen
Drallbilanz, aktuell 0,37 %.

**Der Roundtrip-Test selbst steht aus und ist der Engpass des Projekts.** Das Paket
dafür liegt fertig: `Referenz/_mhn/CFD_UEBERGABE.md`. Bis er gelaufen ist, gilt das
Programm nach dem hier gesetzten Maßstab **nicht als abgenommen** — daran wird
nichts aufgeweicht.

### Phase 5 — Belastungsparametrisierung und Dickenaufbau — ABGESCHLOSSEN 14.08.2026
Dreisegment-Belastung (vorne/mitte/hinten) mit Steigungen an Vorder- und Hinterkante, spannweitige
Verteilung, Übergang zur Dicke normal zur Mittelfläche (NACA-4-stellig oder Göttinger Profile).

**Umgesetzt als `loading.py`.** Zwei Abweichungen von der Referenz, beide begründet:
die spannweitige Überblendung ist **glatt** (3s²−2s³) statt linear, weil die lineare
die Endwandbedingung verletzt (D7); und es gibt **drei** Stützstellen statt zwei, weil
zwei eine Konvexkombination bilden und den Höcker der realen Maschine bei einem
Drittel Spannweite grundsätzlich nicht abbilden können (D8).

**Die Dicke wird nicht erzeugt, sondern übernommen** — aus einer Vorlageschaufel im
`.rtzt`-Format. Das Verfahren liefert die Wölbung; Kantenlage, Sehnenlängen und
Profildicke müssen von außen kommen. Ein eigener Dickenaufbau (NACA/Göttingen) ist
damit **nicht** umgesetzt und bleibt offen, falls ohne Vorlage entworfen werden soll.

**Korrektur:** Die frühere Angabe „für Francis wurde in der Graz-Praxis NACA-0006 verwendet, siehe
Bodner" ist **durch die Quelle nicht gedeckt**. Bodner nennt nur „4-ziffrige NACA-Profile" mit
m = 0, also symmetrische NACA-00xx; Dickenverhältnisse an Nabe und Kranz werden nirgends
angegeben, im Verifikationsfall wurde die Dicke als 4-Punkt-Bézier von Hand gesetzt.

**Präzisierung der Parametrisierung nach Phase 0:** vier Parameter je Stromlinie — Knickpunkte
N_C und N_D, Steigung SLOPE des linearen Mittelsegments, Belastung DRVT an der Vorderkante.
Angegebene Bereiche (SLOPE = 30°, N_C = 0,2–0,3, N_D = 0,7–0,8) gelten **ausdrücklich nur für
Pumpen**; Turbinenwerte sind nicht publiziert. Kein Hinterkantenparameter — konsistent damit,
dass die Euler-Normierung ihn festlegt. Quelle der Parametrisierung ist Zangeneh/Goto/Harada
1999 (noch zu beschaffen).

Zwei Nebenbedingungen, die den Entwurfsraum einschränken:
- **Wandbedingung an Nabe und Kranz** — die wandtangentiale Komponente der gebundenen
  Wirbelstärke muss verschwinden, sonst entstehen unendliche induzierte Geschwindigkeiten.
  Maßgeblich ist die allgemeine Form **HT84 Teil II Gl. (22)**, eine Beziehung zwischen ∂f/∂r und
  ∂f/∂z an der Wand. Die oft zitierte Kurzform ∂f/∂n = 0 gilt **nur bei spannweitig konstantem
  r·c̄_θ an der Wand**, also im Freiwirbelfall — für unseren Zielfall nicht.
  Es ist zudem keine Zusatzforderung, sondern eine Folge der Wandbedingung, die sich in einer
  konvergenten Rechnung von selbst einstellt; explizit gesetzt wird sie zur Stabilisierung.
  → gehört in den **Löser (Phase 3/4)**, nicht als Eingabe-Assertion in Phase 5.
  Einzelheiten: `Referenz/GLEICHUNGSABGLEICH.md`, Ergebnis 4.
- **NURBS-Kontrollpunkte sind Formhebel, keine physikalischen Größen** — in der
  Referenzimplementierung erreicht die Dickenkurve nur 84 % des vorgegebenen Maximums. Entweder
  interpolierende Darstellung wählen oder die Kontrollpunkte vorab auf die Zielwerte lösen.

*Abnahme:* keine negativen Dicken, stetige Krümmung, Profilnase fertigungsfähig; Parameter reduzieren
sich auf eine handhabbare Zahl physikalisch interpretierbarer Größen — das ist der Hauptvorteil des
gewählten Ansatzes und die Voraussetzung für Phase 9. **Der zweite Punkt oben ist die Bedingung
dafür, dass dieses Versprechen überhaupt eingelöst wird.**

### Phase 6 — Bewertung: Verluste, Kavitation, Kennfeld — NICHT BEGONNEN
Verlustmodell (Scholz/AGARD-Gitterverluste, Denton, Spalt- und Nabenverluste), σ-Bewertung über
Minimaldruck und Saugspitzen, Wirkungsgradkennfeld, stoßfreier Betriebspunkt über den Bereich
(hier ist Czibere Gl. 5.19–5.21 direkt verwendbar).

**Stand 14.08.2026.** Eine Kavitationsvorprüfung liegt gerechnet vor
(`Referenz/_mhn/kavitation.py`), ist aber auf Wunsch **zurückgestellt** und nirgends
eingebunden. Sie leitet σ bewusst **nicht** aus der Schaufeldruckverteilung ab (D11)
und beschränkt sich auf die Geschwindigkeitsdreiecke und die exakte
Saughöhenbeziehung. Kernaussage: bei H = 5,2 m kippt die zulässige Aufstellhöhe
schon bei σ ≈ 1,94 ins Negative, das Laufrad wird also voraussichtlich unter
Unterwasserspiegel zu setzen sein.

**η_h und σ sind damit beide Annahmen und keine Rechenergebnisse.** Beide liefert
erst die CFD. Das ist die eigentliche Lücke dieser Phase, nicht das Kennfeld.
*Abnahme:* σ(Q)-Verlauf und η-Kennfeld gegen eine Referenzhydraulik; Vorgehen analog Bodner
(Druckhistogramm-Kriterium p_histo).

**Befund aus Phase 0 — klares Negativergebnis:** weder Bodner noch die beiden
Übersichtsarbeiten enthalten ein Verlustmodell. Bodner bilanziert Verluste ausschließlich als
Totaldruckdifferenzen aus der CFD über Leitapparat, Laufrad und Saugrohr (mit doppelter
Wirkungsgradberechnung als billiger Assertion) — kein Gitterverlust, kein Spalt, keine
Radseitenreibung, kein Kennfeld. **Denton bleibt nötig.**
*p_histo präzisiert:* p_histo,0.005 ist das 0,5-%-Flächenquantil des Schaufelwanddrucks aus der
CFD und ersetzt in σ die netzabhängige Saugspitze; Grenzwert nach Hauserfahrung
(Benigni/Jaberg/Schiffer 2008), IEC 60193 nur für NPSH_A. Achtung: Bodner notiert die Indizes an
einer Stelle um Faktor 10 falsch — die Tabelle gilt, nicht der Fließtext.
*Zusätzlich verfügbar, CFD-frei, zur Vorauswahl:* Richardson-Zahlen nach Balje mit Ri > 0,
C_p auf der Saugfläche, Lage des Belastungsmaximums, und Cziberes Konturgeschwindigkeit
(Gl. 4.36) — letztere als einzige mit endlicher Dicke und Staupunktaussage.
Größenordnung, die die Bewertungskette auflösen muss: 0,3–1 % im Nennpunkt, bis +9,2 % bei
40 % Leistung.

### Phase 7 — Geometrieexport und CFD-Validierung — EXPORT FERTIG, VALIDIERUNG OFFEN
Export in `.rtzt` über `blade2rtzt` / `SchaufelMacher`; Vernetzung über `turbomesh`, Rechnung in
OpenFOAM, Netzqualität über `yPlus_Turbo`.
*Abnahme:* **Francis-99** wird nachgerechnet und die veröffentlichten Kennwerte werden getroffen
(siehe Phase 0, geänderte Abnahme). Erst danach eigene Maschinen.

**Export umgesetzt** als `rtzt.py` plus `Referenz/_mhn/cfd_paket.py`. Geliefert werden
Schaufel, Kanalkontur, Eintrittsprofil und Sollverteilungen zum Abgleich, dazu
`CFD_UEBERGABE.md` mit Randbedingungen, Konventionen und Vorhersagen.
Geometrie auf Vernetzbarkeit geprüft (14.08.2026): Vorderkante gerundet nach
√s-Gesetz, Hinterkante stumpf mit 1,7…2,4 % der Sehne, keine Durchdringung
benachbarter Schaufeln, gleichmäßiger Punktabstand.

**Abweichung von der geplanten Abnahme, bewusst.** Validiert wird **nicht** zuerst
Francis-99, sondern die eigene axiale Maschine MHN-1680. Grund: die erste
Zielmaschine ist axial (D5), und mit der vorliegenden gebauten MHN-Schaufel steht ein
Vergleichsmaßstab derselben Bauart zur Verfügung. Francis-99 bliebe der bessere
*Methoden*anker — mit Messdaten statt nur CFD — und sollte nachgeholt werden, wenn
das Verfahren über den axialen Fall hinaus beansprucht wird.

**Auszuwerten ist r·c_θ über den Radius hinter der Hinterkante**, nicht Wirkungsgrad
und Fallhöhe. Begründung und Zuordnung möglicher Abweichungen:
`Referenz/_mhn/CFD_UEBERGABE.md`, Abschnitt 5.

**Nahtstelle präzisiert:** die Ausgabe **nicht** über das Punktnetz des Referenzcodes führen —
dort wird z gespiegelt, ohne θ gegenzuspiegeln (Determinante −1, also Händigkeitswechsel), dazu
Ausdünnung, 25 % Überstand über Nabe und Kranz und eine 2000-Zeilen-Grenze je Datei. Stattdessen
(r,z), f, t_θ und die Schaufelgrenzen übernehmen: Druck- und Saugseite liegen auf demselben
(r,z)-Gitter und unterscheiden sich nur in θ um ±½·t_θ/r — das **ist** bereits die
`.rtzt`-Struktur. Damit entfallen alle vier Probleme auf einmal.

### Phase 8 — Axial, dann diagonal — mit einer Korrektur an der Reihenfolge
Ein Hinweis, der die geplante Abfolge betrifft: **das Zangeneh-Verfahren stammt aus der
Radial- und Diagonalmaschine** („radial and mixed flow"). Der diagonale Fall ist damit der
Heimatfall, nicht der Ausbau. Rein axiale Laufräder mit kleiner Meridiankrümmung, geringer
Gitterdichte und stark veränderlicher Belastung über die Spannweite sind für diese
Methodenfamilie eher der empfindlichere Grenzfall.

Praktische Folge: die Validierung in Phase 7 sollte am veröffentlichten Diagonal-/Francis-Fall
erfolgen (dort existieren Referenzdaten), und für axiale Laufräder ist die 2D-Gitterverifikation aus
Phase 3 nicht optional. Falls in Phase 4 die axiale Konvergenz zickt, ist der Umweg über den
diagonalen Testfall der schnellere Weg zur Fehlerursache — nicht umgekehrt.

**Präzisierung nach Phase 0 — der axiale Arbeitsanteil ist jetzt benannt.** Zwei getrennte Dinge:

1. **Randbedingungen der mittleren Strömung, ein Umbau.** Die Referenzimplementierung setzt am
   Eintritt eine gleichförmige **radiale** Geschwindigkeit über eine Zylinderfläche konstanten
   Radius — für ein axiales Laufrad, dessen Eintritt ein Kreisring bei konstantem z ist,
   unbrauchbar. **In der allgemeinen Fassung ist das aber nicht Francis-spezifisch:** gefordert
   ist nur eine vorgegebene Normalkomponente V_∞·n̂, für einen Kreisring also V_z(r). Die
   Spezialisierung liegt in der Implementierung, nicht in der Methode — Arbeitspaket, kein
   Forschungsthema.
2. **Die eigentliche Schwierigkeit ist die Konvergenz am Nabenschnitt** (∂f/∂s, siehe Phase 1).
   Das ist das Risiko, nicht die Randbedingung.

Ebenfalls zu beachten: die spannweitige f-Glättung der Referenzimplementierung (Polynom
6. Ordnung je Iteration) beschneidet gerade den axialen Fall mit stark veränderlicher Belastung
und ist durch ein formerhaltendes Verfahren zu ersetzen.

### Phase 9 — Optimierung
DOE und Surrogatmodelle mit den Belastungsparametern aus Phase 5 als Designvariablen. Zielgrößen
Wirkungsgrad und σ, Nebenbedingungen Fallhöhe und Fertigbarkeit.

## Risiken und Gegenmaßnahmen

| Risiko | Gegenmaßnahme |
|---|---|
| Inkonsistent vorgegebene Belastung → Geometrie liefert die Fallhöhe nicht | Normierung der Belastung auf Integral eins (siehe oben); Assertion erst bei spannweitig veränderlicher Arbeit |
| Metrikfehler verteilen sich unsichtbar über beide Löser | Skaleninvarianztest: Normierung von ξ und η auf [0,1] muss identische Ergebnisse liefern — billig und scharf, gehört als erster Test in Phase 2 |
| Vorzeichenfalle: µ trägt −(1/r)∂ξ/∂r, µ̃ trägt +(1/r)∂ξ/∂r | getrennt herleiten, nie µ̃ aus µ durch Weglassen der Bf-Terme gewinnen; Ursache ist Stokes-Operator gegen Laplace-Operator |
| Glättung beschneidet den Lösungsraum unbemerkt | formerhaltende Regularisierung statt Polynomfit; die Referenz erzwingt f als Polynom 6. Grades über die Spannweite |
| Stille Begrenzer verdecken Konvergenzprobleme | Abschneidungen und Sicherheitsfaktoren protokollieren statt hinnehmen; ein Skalierungsfaktor < 1 ist ein Warnsignal |
| Divergenz oder Oszillation der inversen Iteration | Unterrelaxation, Glättung der Belastungsableitungen, Startlösung aus der Vorauslegung |
| Reibungsfreies Modell → Wirkungsgrad und Abrissgrenzen fehlen | Verlustmodell Phase 6 plus CFD-Schleife; keine Absolutaussagen ohne CFD |
| Dicke wird vorgegeben, nicht hergeleitet → Kavitation erst nachträglich sichtbar | σ-Bewertung in Phase 6 verpflichtend, Rückkopplung auf Dickenverteilung |
| Spaltströmung im Modell nicht enthalten (bei Kaplan relevant) | nur über CFD bewertbar; als bekannte Grenze dokumentieren |
| Dicke, stark gewölbte Nabenprofile am Rand der Modellannahmen | 2D-Verifikation gegen Krüger/Schlichting genau in diesem Bereich |
| Vorderkantensingularität, Inzidenzverhalten | stoßfreie Auslegung über Belastung an der Vorderkante; Nachprüfung über Czibere Gl. 5.19/5.20 |

## Nächste Schritte

> **Überholt seit 14.08.2026.** Die Punkte 3 und 4 sind erledigt, Punkt 1 ist nicht
> mehr blockierend, Punkt 2 hat sich durch den Weg über eine Vorlageschaufel
> erübrigt. Der maßgebliche nächste Schritt steht in
> [`PROJEKTSTAND.md`](PROJEKTSTAND.md), Abschnitt 8: **die CFD-Validierung von
> MHN-1680.** Der folgende Abschnitt bleibt als Beschaffungsübersicht stehen.

Phase 0 ist abgeschlossen; D4 ist entschieden (Clean-Room). Es folgt:

1. **Bestellung an die TIB Hannover** — zwei Positionen, Einzelheiten in
   `Referenz/PHASE0_Referenzimplementierung.md`, Abschnitt 11.2:
   *Herleitungsbasis:* `ZO 4532` (J. Turbomach. 112(3), S. 346–361 → Borges I+II),
   `ZS 4835/A` (J. Eng. Gas Turbines Power 106(2), S. 346–365 → Hawthorne I + Tan II),
   `ZO 858` (IJNMF 13(5), S. 599–624 → Zangeneh 1991).
   *Verifikationsdaten:* `ZS 1750(447)` (Schlichting, Abwindtafeln — **hoch**),
   `ZS 1750(442)` (Scholz Teil II), Krüger 1958 (Signatur zu klären).
   ASME 90-GT-198 **nicht** bestellen — in Zangeneh 1991 enthalten, kein gesicherter
   Bibliotheksweg.
   **Die Bestellung blockiert nichts:** mit Yang 1991 und dem CC-BY-Aufsatz liegen zwei
   unabhängige vollständige Herleitungen vor.

2. **Phase 1 starten.** Bovet 1963 abtippen (kein Textlayer), Meridiankontur, Gegenprobe gegen
   die Bodner-Anhaltswerte über n_q,Bodner = 157,8 · n_q,ref.

3. ~~Gesamtarchitektur und Datenmodell festlegen~~ — **erledigt 13.08.2026:**
   `Referenz/ARCHITEKTUR.md`. Acht Schichten mit je eigenem Abnahmekriterium, Datenmodell aus vier
   Objektarten, Aufbaureihenfolge und Prüfschritte. Kernentscheidungen: ein gemeinsamer
   Assemblierer für beide elliptischen Probleme, unveränderliche Gitter- und Vorgabeobjekte, ein
   zentrales Konventionsregister, kompakte Stencils statt zweifach angewandter erster Ableitungen,
   keine spannweitige Polynomglättung für f, Export über (r,z)/f/t_θ statt über das Punktnetz.
   Vorgeschlagen, nicht entschieden: Python mit NumPy und SciPy.

4. ~~Zu entscheiden: erste Zielmaschine — axial oder diagonal.~~ — **entschieden
   13.08.2026: axial** (D5). Der diagonale Fall ist der Heimatfall des Verfahrens und
   hat mit Francis-99 einen Validierungsanker mit Messdaten; der axiale ist das
   Projektziel, aber der empfindlichere Grenzfall und hat nach dem Ausfall des
   MATEC-Aufsatzes **keinen** publizierten Vergleichsfall.
   **Wie der fehlende Vergleichsfall ersetzt wurde:** durch eine gebaute Maschine.
   Die vorliegende MHN-Schaufel (1550 mm) dient als Vergleichsmaßstab; der Entwurf
   trifft sie an Nabe und Kranz auf 2,3° bzw. 0,4° ohne jede Kalibrierung. Der
   Mittelschnittfehler von 6,3° ist als Minderumlenkungs-Zugabe der alten Maschine
   erklärt — Einzelheiten in `PROJEKTSTAND.md`, Abschnitt 5. Das ersetzt keine CFD,
   ist aber ein stärkerer Anker als ein Aufsatz ohne Zahlen.

5. **Nachrangig zu beschaffen** (aus den Literaturverzeichnissen der Übersichtsarbeiten):
   Watanabe & Harada 1999 (gesteuerte Austrittszirkulation — betrifft die Aufhebung der
   Konstantarbeits-Annahme), Zangeneh/Goto/Harada 1999 (Quelle der Belastungsparametrisierung,
   Pflicht für Phase 5), Boselli & Zangeneh 2011 und Maillard & Zangeneh 2014 (die einzigen
   axialen 3D-Inversdesign-Arbeiten). Frei und sofort holbar: Ma u. a. 2019 (Energies 12, 307).

## Anmerkung zur Benennung

Der Projektordner heißt `Scholz_Czibere`. Unter der getroffenen Entscheidung trifft der Name den
Inhalt nicht mehr — Scholz und Czibere sind jetzt Verifikations- und Datenquellen, der Kern ist ein
anderer. Eine Umbenennung (etwa `InverseDesign` mit `Literatur/` als Unterordner) würde spätere
Verwirrung vermeiden; rein kosmetisch und jederzeit nachholbar.
