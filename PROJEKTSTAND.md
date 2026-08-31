# Projektstand

Stand **14.08.2026**. Dieses Dokument sagt, wo das Projekt steht, was entschieden
ist, was offen ist und woran man wieder anknüpft. Es ist der Einstieg nach einer
Pause — der [`FAHRPLAN.md`](FAHRPLAN.md) sagt, wohin es geht, dieses Dokument sagt,
wo wir sind.

> **Aktualitätshinweis vom 16.08.2026:** Dieses Dokument ist ein historischer
> Zwischenstand. Die hier noch als blockierend bezeichnete CFD-Validierung ist
> inzwischen durchgeführt und bestätigt die Kernaussage des Verfahrens innerhalb
> der Diskretisierungsunsicherheit. Der aktuelle Einstieg steht in
> [`ONBOARDING.md`](ONBOARDING.md), die Messwerte und Vorbehalte in
> [`CFD/CFD_ERGEBNIS.md`](CFD/CFD_ERGEBNIS.md).

## Nachtrag 28./29.08.2026 — Vorauslegung, Faktor B entschieden, neue Zielmaschine

Zwei Arbeitstage mit erheblichem Fortschritt und einer geschlossenen Grundsatzfrage;
die vollständige Übergabe für die nächste Sitzung steht in
[`UEBERGABE_2026-08-29.md`](UEBERGABE_2026-08-29.md). In Kürze:

- **Die Kette (Q, H, n) → Geometrie existiert** (`Referenz/_vorauslegung/`):
  D_a aus der de-Siervo-Korrelation (Original beschafft, digitalisiert, verifiziert —
  trifft MHN-1680 auf +1,1 %), Schaufelzahl und spannweitiges Spannwinkelprofil aus
  c_L-Zielen, Kantenlage daraus, Export. Demonstriert an H = 15 m / Q = 21 m³/s /
  n = 180 min⁻¹.
- **Faktor B ist ENTSCHIEDEN** — die AGARD-Abnahme wurde vollständig durchgeführt
  (Schlichting-Analyse implementiert, dreistufig am publizierten Beispiel verifiziert):
  die **publizierte Skalierung ist richtig** (+0,36 % Umlenkungsresiduum gegen −20,8 %
  der 1/B-Fassung). Auslieferungszustand bestätigt; die Drehmomentbilanz ist als
  Skalierungs-Schiedsrichter widerlegt (`Referenz/AGARD_ABNAHME.md`, Schritt 4).
- **Gitterfehler gefunden und behoben:** harte Blocknähte in `bladed_mesh` ließen den
  periodischen Löser bei feiner Sehnenauflösung divergieren (BackflowError); jetzt
  geometrisch gestufte Zonen mit Testwächter. Der MHN-Pfad (`axial_bladed_mesh`)
  blieb bitidentisch unberührt.
- **Neue Modellgrenze, sauber belegt:** die neue Zielmaschine wird mit ν = 0,45 gebaut
  (Hausstandard); an ihrem Betriebspunkt ist der Freiwirbel an der Nabe nicht
  darstellbar — echte Physik, kein Artefakt. Entschieden: **Modellerweiterung freie
  Wirbelstärke** (kein Verbiegen, keine Kalibrierung an der gebauten Maschine).
- **Befund 4 (Drehmomentbilanz-Lücke ~4 %) ist AUFGELÖST:** die Lücke sitzt
  vollständig im periodischen Anteil des Druckintegrals und ist der
  **Linearisierungsrest zweiter Ordnung** (wächst ~quadratisch mit der Belastung);
  Kantenbeiträge, fehlende Harmonische, Dickenkopplung und Gewichtung sind
  experimentell ausgeschlossen (`Referenz/_vorauslegung/BEFUNDE.md`). Die Bilanz ist
  als Abnahmeinstrument repariert: `kern` weist „Abweichung mittlerer Anteil"
  (Wächter, ≤ 0,2 % in allen Fällen) und „Linearisierungsrest" getrennt aus;
  beim Exponent-Drall (fehlende freie Wirbelstärke) trägt der Rest −7,1 % —
  dort misst die Modellerweiterung ihren Fortschritt.
- **Modellerweiterung freie Wirbelstärke ist GESTARTET** (29.08.2026, Abend):
  `Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md` — Bestandssichtung (keine fertige
  Formulierung in der Literatur im Haus; zu beschaffen: Dang & McCune 1984,
  ICIDES-I), sieben Codestellen der Freiwirbel-Annahme benannt, Abnahmekriterien
  K1–K6 vor der ersten Codezeile festgelegt. Die **mittlere Strömung ist fertig
  hergeleitet** (ω̄_θ = Schichtterm − r·dĪ/dψ; außerhalb Bragg-Hawthorne; an
  VK/HK stetig; Freiwirbel-Grenzfall termgleich) und als Löser-Baustein
  implementiert (`solve_mean_flow`, Voreinstellung bitidentisch), abgenommen
  gegen den unabhängigen Referenzlöser `Referenz/_wirbel/bragg_hawthorne.py`
  (< 2e-4). Offen: periodischer Anteil unter konvektierter Wirbelstärke,
  K3-Referenz, Verdrahtung in `run_design`/`kern`.
- Entscheidungen D13–D16 und die vereinbarte Arbeitsreihenfolge: siehe Übergabe.
- Stand der Prüfungen: **166 Tests grün** (vorher 152), MHN-Freigabelauf unverändert
  reproduziert. Clean-Room-Regel (D4) am 29.08.2026 ausdrücklich bestätigt.

---

## 1. In einem Absatz

Das Inversverfahren ist **fertig implementiert und läuft**. Aus der Belastungsvorgabe
entsteht eine Schaufel, alle acht Architekturschichten stehen, 94 Tests sind grün.
Eine konkrete Maschine ist ausgelegt — **MHN-1680**, 1,68 m, 6 Schaufeln, 200 min⁻¹,
5,2 m, 12 m³/s — und als CFD-Paket übergeben. Eine Desktop-Oberfläche erlaubt
interaktives Entwerfen. **Was fehlt, ist die CFD-Validierung**; sie liegt beim
Anwender und ist der einzige echte Engpass. Zwei Größen bleiben bis dahin Annahme:
der hydraulische Wirkungsgrad η_h und die Thoma-Zahl σ.

## 2. Was funktioniert

### Bibliothek `src/inverse_design/` — 14 Module, 94 Tests

| Modul | Aufgabe |
|---|---|
| `fd.py` | kompakte Stencils zweiter Ordnung, auch einseitig |
| `mesh.py` | Metrik, inverse Form nach LA20 Gl. (16)–(21) |
| `operators.py` | Assemblierer für beide elliptischen Probleme |
| `channel.py` | Ringkanal und axiales Schaufelgitter mit festen Kantenindizes |
| `fields.py` | Drall aus Belastung, Umfangsdicke, Versperrung |
| `loading.py` | Dreisegment-Belastung, spannweitige Überblendung |
| `meanflow.py` | Stokes-Stromfunktion Ψ |
| `periodic.py` | Helmholtz-Gleichung für Φⁿ, Aliasing-Schranke |
| `camber.py` | Charakteristikenverfahren für die Mittelfläche |
| `iterate.py` | äußere Iteration mit protokollierten Begrenzern |
| `loads.py` | Druckdifferenz, Drehmoment auf zwei Wegen |
| `geometry.py` | Schaufelflächen aus Mittelfläche und Dicke |
| `rtzt.py` | Lesen und Schreiben des `.rtzt`-Formats |

Die Prüfungen, die wirklich tragen — sie haben in der Entwicklung Fehler gefunden,
die kein Absturz gezeigt hätte:

- **Ordnungsmessung** der Diskretisierung. Fand einen falschen Lagrange-Gewichtsterm
  in `_one_sided_d2` (gemessene Ordnung −2,00 statt +2) und eine Riemann-Summe an der
  Ψ-Berandung, die das gesamte Verfahren auf erste Ordnung drückte.
- **Drehmoment auf zwei unabhängigen Wegen** — Druckintegral gegen Drallbilanz.
  Aktuell 0,37 % Abweichung. Das ist der schärfste Selbsttest des Verfahrens.
- **Skaleninvarianz** der Metrik.
- **Aliasing-Schranke** im periodischen Anteil: |Δ(nBf)| < π zwischen Knoten. Die
  reine Knotenzahl-Heuristik reichte nicht — bei B = 96 zerfiel die Harmonische
  nicht mehr monoton.

### Oberfläche `app/`

`kern.py` (Rechenkern, vollständig parametrisiert, ohne Fensterbezug) und
`oberflaeche.py` (tkinter, keine Physik). Sechs Ansichten, davon eine räumliche.
Rechnung im eigenen Faden, Eingabefehler als Klartext. Grobes Gitter 1,5 s, damit
ist automatische Neuberechnung nach jeder Änderung praktikabel. Einzelheiten:
[`app/README.md`](app/README.md).

### Auslegung MHN-1680

| Größe | Wert |
|---|---|
| D_a / Nabenverhältnis | 1,680 m / 0,45 |
| Schaufelzahl, Drehzahl | 6, 200 min⁻¹ |
| H (netto), Q | 5,2 m, 12,0 m³/s |
| η_h (**Annahme**) | 0,92 |
| r·c̄_θ am Eintritt | 2,2399 m²/s (Freiwirbel) |
| Leistung | 562,9 kW |
| Drehmoment Druck / Drall | 26 779 / 26 879 Nm (0,37 %) |
| Versperrung min | 0,783 |
| Austrittsdrall | 0 über den ganzen Radius (Vorgabe, exakt erfüllt) |

Belastungsparameter — **begründeter Entwurfssatz, nicht angepasst** (Begründung in
Abschnitt 5):

| | N_C | N_D | SLOPE |
|---|---|---|---|
| Nabe | 0,150 | 0,550 | +0,180 |
| Mitte | 0,200 | 0,550 | +0,350 |
| Kranz | 0,350 | 0,600 | +0,500 |

Dateien in `Referenz/_mhn/`: `MHN1680_inverse.rtzt`, `_kanal.csv`, `_eintritt.csv`,
`_vorhersage.csv`, `_belastung.csv`, dazu
[`CFD_UEBERGABE.md`](Referenz/_mhn/CFD_UEBERGABE.md) mit Randbedingungen,
Konventionen und Vorhersagen.

**Geometrie ist vernetzbar** (geprüft 14.08.2026): radiale Erstreckung trifft Nabe
und Kranz exakt, Vorderkante gerundet (t ~ m̂^0,43, also √s-Gesetz), Hinterkante
stumpf mit 9,2…9,9 mm = 1,7…2,4 % der Sehne, Nachbarschaufeln erreichen 18,3 % der
Teilung, Punktabstand gleichmäßig.

## 3. Entscheidungen, die gelten

| # | Entscheidung | Begründung, kurz |
|---|---|---|
| D1 | Kern ist das 3D-Inversverfahren vom Zangeneh-Typ | Belastung ist die physikalisch sprechende Vorgabe; Grundlage für spätere Optimierung |
| D2 | Implementierungsgrundlage ist **Leguizamón & Avellan 2020**, nicht Zangeneh 1991 allein | die Autoren konsolidieren nachweisbare Inkonsistenzen zwischen Borges und Zangeneh |
| D3 | Python mit NumPy und SciPy | keine Zusatzabhängigkeiten nötig, auch nicht für die Oberfläche |
| **D4** | **Clean-Room** gegenüber dem GPL-MATLAB-Code | siehe Abschnitt 4 — das ist die wichtigste Randbedingung des Projekts |
| D5 | Erste Zielmaschine **axial** | ist das Projektziel; der diagonale Umweg bleibt als Fehlersuchpfad offen |
| D6 | Versperrungsfaktor **auf der rechten Seite** der Ψ-Gleichung | vom Orakel entschieden: Abweichung exakt null mit, 1,58e-1 ohne |
| D7 | Spannweitige Überblendung **glatt** (3s²−2s³), nicht linear | lineare Überblendung verletzt die Endwandbedingung und erzeugt die Wirbelsingularität |
| D8 | **Drei** spannweitige Stützstellen statt zwei | zwei Stationen sind eine Konvexkombination und können den Höcker der realen Maschine grundsätzlich nicht abbilden |
| D9 | Belastung wird je Station **auf die Arbeit normiert** | Euler-Konsistenz strukturell erfüllt, keine Assertion nötig |
| D10 | Export in der **Konvention der Vorlagedatei** | MHN-1680 ist Drop-in-Ersatz; die Drehrichtung steht in `.rtzt` nicht drin |
| D11 | σ wird **nicht** aus der Schaufeldruckverteilung abgeleitet | 12 % mittlerer Fehler, kein Staupunkt, symmetrische Aufteilung zu grob |
| D12 | η_h = 0,92 als Auslegungsannahme | H ist Nettofallhöhe; mit η_h = 1 bräuchte die Maschine 5,65 m statt 5,2 m |

Vom Anwender ausdrücklich gesetzte Grenzen:

- **Kein Kontakt zum Autor** der Referenzarbeit wegen der Faktor-B-Frage.
- **Kavitationsbetrachtung vorerst zurückgestellt** (`Referenz/_mhn/kavitation.py` und
  `Referenz/_bilder/7_kavitation.png` liegen fertig, sind aber nirgends eingebunden).

## 4. Die Clean-Room-Regel

Die Referenzimplementierung steht unter **GPL-3.0**, der zugehörige Aufsatz unter
CC BY. Daraus folgt die Arbeitsregel, die das ganze Projekt trägt:

> Der MATLAB-Quelltext darf **ausgeführt** werden, um Vergleichszahlen zu erzeugen.
> Er darf beim Implementieren **nicht als Vorlage gelesen** werden.

Umgesetzt: `Referenz/_orakel/run_oracle.m` führt den Referenzkern in Octave aus und
legt `orakel_francis.mat` ab; die Ergebnisse stehen in
[`Referenz/ORAKELABGLEICH.md`](Referenz/ORAKELABGLEICH.md). Die eigene Bibliothek ist
aus den publizierten Gleichungen geschrieben.

**Wer hier weiterarbeitet, muss das einhalten.** Ein einziger Blick in den GPL-Code
als Implementierungsvorlage macht die eigene Bibliothek zu abgeleitetem Werk.

Octave liegt portabel unter `C:\Users\Mr.X\Tools\octave-11.3.0-w64\mingw64\bin\octave-cli.exe`.

## 5. Der wichtigste physikalische Befund

**Die entworfene Schaufel trifft die gebaute Maschine an Nabe und Kranz, nicht in
der Mitte — und das ist richtig so.**

Verglichen wurde MHN-1680 mit der bestehenden MHN-Schaufel, beide auf D_a = 1680 mm,
bei übernommener Kantenlage, Sehnenlänge und Dickenverteilung. Verglichen wird also
allein die Wölbung. Umschlingung an der Hinterkante:

| Station | Entwurf | bestehend | Differenz |
|---|---|---|---|
| Nabe | −67,2° | −64,9° | −2,3° |
| Mitte | −63,0° | −69,3° | **+6,3°** |
| Kranz | −57,1° | −56,7° | −0,4° |

Der Mittelschnittfehler ist **kein Mangel des Verfahrens, sondern der Unterschied
zweier Entwurfsphilosophien**: die bestehende Schaufel trägt eine empirische
Minderumlenkungs-Zugabe, wie sie ein direktes Verfahren braucht. Das Inversverfahren
erzwingt stattdessen, dass die Strömung der Schaufel folgt, und rechnet die Wirkung
der endlichen Schaufelzahl über den periodischen Anteil explizit aus. Eine Zugabe
wäre dort eine Doppelzählung.

Der Befund wird von zwei Seiten bestätigt. Rechnet man die Belastung der bestehenden
Schaufel aus ihrer Geometrie zurück (`Referenz/_bilder/plot_belastung_alt.py`), so
erfüllt sie die Euler-Bedingung an Nabe (+0,04 m²/s) und Kranz (−0,18) fast exakt,
verfehlt sie im Mittelschnitt aber um −1,56 m²/s. **Die Minderumlenkung der alten
Maschine sitzt konzentriert im Mittelschnitt** — genau dort, wo der Vergleich die
6,3° zeigt.

**Konsequenz, die festgehalten gehört:** eine Anpassung der Belastungsparameter an
die bestehende Schaufel wurde durchgeführt (`Referenz/_mhn/anpassung3.py`, neun
Parameter, Nelder-Mead) und endete bei 4,55° Restabweichung mit **fünf von neun
Parametern an ihren Grenzen** — extreme Vorderlastigkeit, die kein Auslegungsingenieur
wählen würde. Das Ergebnis wurde **verworfen**: die Optimierung versucht, die
empirische Zugabe nachzubilden, und das ist mit Belastungsparametern grundsätzlich
nicht möglich. Verwendet wird der begründete Entwurfssatz aus Abschnitt 2. Die
Anpassung geht nur als **Richtungsaussage** ein — die reale Maschine ist
vorderlastiger als der erste Ansatz.

Aus der zurückgerechneten Belastung folgt außerdem eine belastbare
Gestaltungsaussage: die bestehende Maschine ist **an der Nabe deutlich vorderlastig**
(Maximum bei m̂ ≈ 0,12) und **am Kranz ausgeprägt hinterlastig**. Unser Entwurfssatz
trifft den Kranz gut, ist an der Nabe aber zu hinterlastig. Der Hebel dafür wäre
N_C an der Nabe nach unten und SLOPE ins Negative — das wäre die erste Korrektur,
falls die CFD Anlass gibt.

## 6. Offene Punkte

### Blockierend

**Die CFD-Validierung.** Sie liegt beim Anwender. Bis dahin sind η_h und σ Annahmen,
und jede weitere Entwurfsarbeit baut auf unbestätigten Zahlen auf.

Auszuwerten ist **r·c_θ über den Radius, umfangsgemittelt, dicht hinter der
Hinterkante**, gegen `MHN1680_vorhersage.csv` — **nicht** Wirkungsgrad und Fallhöhe.
Die stimmen bei fast jedem vernünftigen Laufrad ungefähr und können das Verfahren
nicht widerlegen. Die Zuordnung möglicher Abweichungen steht in
[`CFD_UEBERGABE.md`](Referenz/_mhn/CFD_UEBERGABE.md), Abschnitt 5.

### Ungeklärt, aber nicht kritisch

**Faktor B im periodischen Anteil.** Die publizierten Gleichungen (Borges 10a/11a,
LA20 Gl. 11/30) und die eigene Fourier-Herleitung haben **keinen** Faktor 1/B; die
Referenzimplementierung hat ihn. Das Verhältnis ist exakt B.

Zwei Indizien widersprechen sich: die Drehmomentbilanz spricht für die
Referenzskalierung (−0,82 % gegen −4,84 %), das t/l-Verhalten für die publizierte
(0,09 % gegen 2,94 % Korrektur bei t/l = 2).

**Gemessene Auswirkung auf diesen Entwurf: 0,96° Effektivwert, maximal 2,09°** im
Umschlingungswinkel — an der Hinterkante 0,35° Nabe, 0,05° Mitte, 0,55° Kranz. Damit
ist die Frage für diese Maschine zweitrangig; bei kleinerer Schaufelzahl oder höherer
Belastung wäre sie es nicht. Umschaltbar über `reference_normalisation`;
ausgeliefert wird die publizierte Skalierung.

Der geplante Klärungsweg über AGARD-AG-220 ist damit **von blockierend auf nachrangig**
gestuft. Fehlend wären Gl. (4.75) in voller Form und Tafel 4.6
([`Referenz/AGARD_ABNAHME.md`](Referenz/AGARD_ABNAHME.md)).

**Anströmwinkel an der Vorderkante.** Der Schaufelwinkel liegt dort 3 bis 8° unter
dem Winkel der *mittleren* Strömung (Nabe 8,2° gegen 16,3°). Das ist erwartet — die
Schaufel richtet sich nach der örtlichen Strömung einschließlich des periodischen
Anteils. Trotzdem ist die Nabenvorderkante die Stelle mit der größten Spanne und
sollte in der CFD auf Ablösung und Druckminimum angesehen werden.

### Zurückgestellt

| Thema | Stand |
|---|---|
| Kavitation | fertig gerechnet, auf Wunsch nicht eingebunden |
| Leitapparat | nicht entworfen; als Eintrittsrandbedingung ausreichend abgebildet |
| Verlustmodell (Denton) | nicht begonnen, Phase 6 |
| Diagonalmaschine | nicht begonnen, Phase 8 |
| Optimierung | nicht begonnen, Phase 9 |
| Punktverdichtung im Export | angeboten, nicht umgesetzt — 120 gleichverteilte Punkte je Schnitt |

## 6a. Befund vom 14.08.2026 — Ordnungsverlust am Rand

Beim Nachrechnen für den Aufsatz (`Paper/`) gefunden und sonst nirgends
dokumentiert:

**Der krummlinige Laplace-Operator `Metric.laplacian` erreicht im Inneren die volle
zweite Ordnung (gemessen 2,02), an den Rändern aber nur erste (1,00).** Ursache ist
der gemischte Term `f_xieta = d1(d1(f, xi), eta)` — eine zweifach angewandte erste
Ableitung, die am Rand einseitige Stencils verkettet.

Der vorhandene Test `test_laplace_konvergenzordnung` misst nur `slice(2,-2)` und
sieht das deshalb nicht. **Der Test ist nicht falsch, aber seine Aussage ist enger
als sie wirkt.**

Betroffen ist der Quellterm ∇²(r·c̄_θ) in der rechten Seite des periodischen
Anteils, an Nabe und Kranz. Auf die integralen Größen wirkt es sich nicht sichtbar
aus — die Drehmomentabweichung liegt über drei Netzstufen stabil bei 0,34…0,50 %.
**Nachzuholen wäre eine kompakte Formulierung des gemischten Terms**, falls einmal
mit stark wandnah veränderlicher Belastung entworfen wird.

## 7. Fallstricke, die bereits Geld gekostet haben

Wer weiterarbeitet, sollte diese kennen — jeder Punkt hat in der Entwicklung Zeit
gekostet und äußerte sich **nicht** als Absturz:

1. **Vorzeichen**: µ trägt −(1/r)∂ξ/∂r, µ̃ trägt +(1/r)∂ξ/∂r. Ursache ist
   Stokes-Operator gegen Laplace-Operator. Nie den periodischen Koeffizientensatz aus
   dem gemittelten ableiten — beide sind in `operators.py` getrennt hergeleitet.
2. **Metrikkonvention**: LA20 verwendet die *inverse* Metrik, Zangeneh die direkte.
   Umrechnung: Faktor J², β-Vorzeichen gedreht. In `mesh.py` als Konventionsregister
   festgehalten. In Zangeneh 1991 steht zudem ein Tippfehler in β (`r r_η` statt
   `r_ξ r_η`).
3. **Ordnung der Randbehandlung**: ein Riemann-Summen-Randprofil drückt die Ordnung
   des *gesamten* Verfahrens. Nur die Ordnungsmessung zeigt das.
4. **Drehmomentvorzeichen**: die Kraft auf die Schaufel in +θ ist (p⁻−p⁺)dA = −Δp·dA,
   also T = −∫Δp·r·dA. Ohne das Minuszeichen stimmt der Betrag und das Vorzeichen
   widerspricht der Drallbilanz.
5. **`.rtzt` hält die Drehrichtung nicht fest.** Beim Drehen in unsere Achsenrichtung
   müssen z **und** θ gespiegelt werden (`flipped_axis`), sonst wechselt die
   Händigkeit. Danach zeigt die Maschinenachse nach −z, während der Löser ω > 0 um +z
   annimmt — der Umschlingungssinn ist deshalb **ein weiteres Mal** umzukehren.
   Empirisch: ohne diese Umkehr 68,8° Abweichung bei übereinstimmenden Beträgen, mit
   ihr 6,1°.
6. **Punktweise Inversion der Tangentialitätsbedingung nach r·c̄_θ ist schlecht
   gestellt** und divergiert (Werte ~1e20). Die Belastung einer gegebenen Schaufel ist
   so nicht rückrechenbar; der Weg über die Geometrie (schaufelkongruente Strömung)
   liefert dagegen einen belastbaren *Verlauf*, wenn auch keinen belastbaren
   Absolutwert.
7. **mplot3d hat keinen Tiefenpuffer** und schneidet Flächen nicht an den
   Achsengrenzen ab. Beides schlägt in der 3D-Ansicht durch; Umgehung in
   `app/oberflaeche.py` dokumentiert.
8. **PowerShell kennt keine Bash-Heredocs** (`<<'PY'`). Für mehrzeilige Eingaben
   `@'…'@` verwenden, schließendes `'@` in Spalte 0.

Die vollständige Liste der elf methodischen Fallstricke aus der Quellenauswertung
steht in [`Referenz/PHASE0_Referenzimplementierung.md`](Referenz/PHASE0_Referenzimplementierung.md).

## 8. Woran man anknüpft

**Wenn CFD-Ergebnisse vorliegen** — der Normalfall:

1. r·c_θ(r) hinter der Hinterkante gegen `MHN1680_vorhersage.csv` auftragen.
2. η_h aus der CFD ablesen. Weicht er von 0,92 ab: `ETA_H` in
   `Referenz/_mhn/auslegung.py` setzen und `entwurf_final.py` sowie `cfd_paket.py`
   neu laufen lassen. In der Oberfläche ist es ein Eingabefeld.
3. Zuordnung möglicher Abweichungen nach `CFD_UEBERGABE.md`, Abschnitt 5.

**Wenn kein CFD-Ergebnis vorliegt** und trotzdem weitergearbeitet werden soll, in
dieser Reihenfolge:

1. Punktverdichtung an Vorder- und Hinterkante im Export — kleine Änderung, hilft
   dem Vernetzer.
2. `FAHRPLAN.md` Phase 6 (Verlustmodell) — braucht Denton, noch nicht beschafft.
3. Leitapparat — erst sinnvoll, wenn der Laufraddrall bestätigt ist.

**Reproduzierbarkeit prüfen** (sollte nach jeder Pause laufen):

```
python -m pytest -q                    # 94 Tests
python Referenz\_mhn\entwurf_final.py  # Leistung 562,9 kW, Moment 26 879 Nm, Blockage 0,783
python Referenz\_mhn\cfd_paket.py      # vier CSV-Dateien (die .rtzt schreibt entwurf_final.py)
```

Zuletzt geprüft am 14.08.2026, alle drei Läufe wie angegeben. Die Oberfläche
schreibt über `kern.cfd_paket()` fünf Dateien — dort ist die `.rtzt` enthalten.
