# Befunde vom 29.08.2026 — erste Läufe der Kette (Q, H, n) → Geometrie

Kontext: [`vorauslegung.py`](vorauslegung.py) verdrahtet erstmals die volle
Kette aus der Lückenanalyse: D_a (de Siervo) → ν → B und Spannwinkelprofil
(c_L-Regel) → Kantenlage → `kern.entwerfen` → `.rtzt`. Erster Anwendungsfall
**H = 15 m, Q = 21 m³/s, n = 180 min⁻¹** (gebaute Vergleichsmaschine des
Anwenders: ν = 0,45). Dafür wurde `kern.Kanten` um ein spannweitiges
Spannwinkel-Tripel erweitert (glatte Überblendung wie bei der Belastung);
der Skalarpfad ist regressionsgeprüft (MHN-1680: 26 879 Nm, 0,37 %,
unverändert).

## Befund 1 — ν = 0,45 ist an diesem Betriebspunkt im Freiwirbel nicht rechenbar

`BackflowError` im Charakteristikenverfahren (C_ξ ≤ 0 an der VK-Linie),
**robust gegen alle numerischen Stellschrauben**:

| Versuch (ν = 0,45, B = 7…9) | Ergebnis |
|---|---|
| grob, Basis | Abbruch, C_ξ = −0,55 |
| grob, Glättung 0,3 / 0,6 | Abbruch |
| grob, 1 Harmonische | Abbruch |
| mittel, Basis / Glättung 0,4 | Abbruch |
| andere Schaufelzahl (7 → 9), andere c_L-Ziele | Abbruch |
| **Drall("exponent", 1,0)** | **konvergiert**, aber Momentbilanz 3,99 %, Versperrung 0,439 |
| **ν = 0,569 statt 0,45** | **konvergiert** (grob/mittel) |

Das reproduziert exakt den in `app/kern.py` (Drall-Docstring) dokumentierten
Schwesterfall (D_a = 2,4 m, n = 160, H = 14: „die Rechnung bricht ab").
Kennzahlen der Nabe hier: c_θ/u = 1,31, geforderte (l/t)·c_L = 3,91.

**Lesart:** Die gebaute ν-0,45-Maschine kann an der Nabe keine konstante
spezifische Arbeit haben — der Freiwirbel legt dort mehr Drallentnahme hin, als
das Gitter darstellen kann. Real wird die Nabe entlastet (spannweitig
veränderliche Arbeit), und genau das verlässt den belegten Modellbereich
(fehlende freie Wirbelstärke; die vier fehlenden Modellstücke stehen in
`Referenz/GLEICHUNGSABGLEICH.md`). `Drall("exponent")` bestätigt das als
Diagnose, taugt aber nicht als Auslegung (Bilanzriss ist der fehlende
Wirbelanteil, nicht Numerik).

**Empirische Ergänzung zur Solidity-Regel:** Formal ist β₁ > 90° zulässig und
wird nicht geprüft. Praktisch ist das Charakteristikenverfahren bisher in
**2 von 2** Fällen mit c_θ/u|Nabe > 1 (1,31 und 1,54) abgebrochen und in allen
Fällen ≤ 0,92 durchgelaufen. Für den Machbarkeitswächter heißt das: c_θ/u > 1
an der Nabe als **Warnschwelle** führen („Freiwirbel vermutlich nicht
konvergent, ν oder n erhöhen"), nicht als physikalisches Verbot.

> **Nachtrag 29.08.2026, Befund 2 GELÖST — Ursache gefunden und behoben.**
> Diagnoseweg und Ergebnis in Abschnitt „Auflösung von Befund 2" unten; die
> Tabellen hier bleiben als Symptomprotokoll stehen.

## Befund 2 — Gitterabhängiger Abbruch auch im gutmütigen Fall (Eskalation eines bekannten offenen Punkts)

ν = 0,569, B = 5, identische Vorgaben, nur die Auflösung variiert:

| Gitter (Sehne × Spannweite, Harmonische) | Ergebnis |
|---|---|
| 41×15, 2 | konvergiert, Momentabw. 3,66 % |
| 61×21, 2 | konvergiert, 3,55 % |
| 61×21, 3 | konvergiert, 4,00 % |
| 81×27, 2 | konvergiert, 2,88 % |
| **101×33, 2** | **Abbruch**, C_ξ ≤ 0 an Linie 63 |
| **101×33, 3** | **Abbruch**, Linie 64 |

Es ist die Gitterfeinheit, nicht die Harmonischenzahl; der Abbruchort wandert
mit der Auflösung (VK-Linie 21 / Mitte 63 / HK-nah 120 je nach Fall). Dazu
passt, dass die Momentbilanz nicht auf Hausniveau (< 0,5 %) fällt, sondern bei
3–4 % hängt. Das ist der offene Punkt **„Robustheit über der Sehne"**
(`ONBOARDING.md` §9.2: 151/201/251 Sehnenknoten nicht sauber gitterkonvergent;
Prüfspur Kantenindizes und Dickeninterpolation) — an diesem hochbelasteten
Betriebspunkt von „unschön" zu „abbrechend" eskaliert. **Damit existiert
erstmals ein harter, kleiner Reproduzierfall** für die Fehlersuche:
`Betriebspunkt(d_a=2.393, nu=0.569, n_rpm=180, h=15, q=21, b=5)`,
`Kanten("spannwinkel", (91.3, 70.7, 60.4), hk_anteil=0.42)`,
`Rechenoptionen(101, 33, 2)`.

## Auflösung von Befund 2 (29.08.2026) — harte Blocknähte im Gitter

**Diagnoseweg** (`debug_backflow.py`): Das Minimum von C_ξ sitzt in allen
Fällen an einer **Zonennaht** (VK- oder HK-Linie); die mittlere Strömung ist
gesund, der **periodische Anteil** liefert den negativen Beitrag und wächst
mit der Verfeinerung (−0,30 → −0,73 → −17,8). Der Quellterm ∇²(r·c̄_θ) ist
dabei gitterkonvergent (237/247/253) — also nicht die Quelle, sondern die
Antwort des Lösers. Ein f-freier Testfall (f ≡ 0, iterationsunabhängig)
zeigte dieselbe Divergenz: max|α·∂Φ/∂ξ| = 7,7 / 11,6 / **43** mit
Vorzeichenwechsel von Φ an der Naht.

**Ursache:** `bladed_mesh` setzte Vorlauf-, Schaufel- und Nachlaufzone als
harte `linspace`-Blöcke aneinander. Die physikalische Zellweite springt an
den Kanten (am Kranz des Reproduzierfalls ×9 bei 61, ×15 bei 101
Sehnenknoten — **wachsend mit der Verfeinerung**, weil die Zusatzknoten nur
in die Schaufelzone gehen). Die Metrik am Kantenknoten wird über diesen
Knick hinweg differenziert und degeneriert (α = 0,03 statt ≈ 2,2, Faktor
~30). Der periodische Helmholtz-Löser antwortet auf den entarteten Operator
mit wachsenden Störungen an der Naht, bis C_ξ das Vorzeichen wechselt und
das Charakteristikenverfahren zu Recht abbricht.

**Behebung:** Vor- und Nachlaufzone werden geometrisch gestuft
(`channel._graded_zone`): die Zellweite schließt an beiden Kanten stetig an
die Schaufelzone an (Stufungsfaktor typisch 1,1…1,3 statt Sprung ×15).
`axial_bladed_mesh` bleibt unverändert — die Bitidentität der ausgelieferten
MHN-Auslegung ist nicht berührt. Neuer Testwächter:
`test_schrittweite_schliesst_an_den_kanten_stetig_an`; der alte
Identitätstest Zylinderfall ↔ `axial_bladed_mesh` gilt jetzt für den
Schaufelbereich und die Gebietsränder. **153 Tests grün.**

**Wirkung, nachgemessen:**

| Prüfung | vorher | nachher |
|---|---|---|
| f-freier Periodik-Check (61/81/101) | 7,7 / 11,6 / 43 (divergent) | 8,0 / 9,5 / 10,7 |
| ν = 0,569: 101×33, 2 Harm. | Abbruch | konvergiert |
| ν = 0,569: 101×33, 3 Harm. | Abbruch | konvergiert |
| MHN Vorlagepfad grob | 26 879 Nm / 0,50 % | unverändert |
| MHN Spannwinkelpfad fein | 0,30 % | 0,57 % |

## Befund 4 (neu, 29.08.2026) — konvergierter Bilanz-Bias ~4 %: Verdacht Faktor B

Nach dem Gitterfix ist die Drehmomentbilanz des Falls ν = 0,569 über alle
Gitter **stabil, aber hoch**: 3,75 / 3,95 / 3,99 / 4,00 % (41→101 Knoten;
4,44 % mit 3 Harmonischen). Das ist kein Diskretisierungsfehler mehr,
sondern ein konvergierter systematischer Bias.

**Verdacht:** die offene **Faktor-B-Frage** (`periodic.py`,
`reference_normalisation`; PROJEKTSTAND Abschnitt 6). Bei MHN-1680 (B = 6,
mäßige Belastung) unterschieden sich die beiden Normierungen in genau dieser
Bilanz um −0,82 % gegen −4,84 %; die Frage wurde als „für diese Maschine
zweitrangig" eingestuft. Der neue Fall hat **B = 5 und die dreifache
Belastung** — der periodische Anteil wiegt entsprechend schwerer, und die
~4 % passen zur Signatur. **Damit ist die Faktor-B-Frage für diese
Maschinenklasse nicht mehr nachrangig.**

> **Messung vom 29.08.2026** (Flag `referenz_normierung` in `Rechenoptionen`
> durchgereicht):
>
> | Fall | publiziert | Referenz (1/B) |
> |---|---|---|
> | Repro 61×21, 2 H. | 3,95 % | 1,12 % |
> | Repro 101×33, 2 H. | 4,00 % | 1,15 % |
> | Repro 101×33, 3 H. | 4,44 % | 1,25 % |
> | MHN grob (B = 6) | 0,50 % | 0,26 % |
>
> Der konvergierte Bias folgt der Normierung — die Umschlingung ändert sich
> dabei nur um 0,8° (Mitte). Das Bilanz-Indiz spricht klar für die
> Referenzskalierung, **entscheidet die Frage aber nicht**: das
> t/l-Verhalten (AGARD_ABNAHME.md, zweiter Anlauf) spricht unverändert für
> die publizierte Fassung. Entschieden wird per AGARD-Abnahme; deren
> Materialfrage ist am 29.08.2026 geklärt — **alle Stücke (Gl. 4.75/4.76,
> Tafel 4.6, 4.7/4.8, 4.9) liegen lesbar in den hauseigenen Scans**,
> Fundstellenliste im Statusnachtrag von `Referenz/AGARD_ABNAHME.md`.

> **UMDEUTUNG nach dem Schiedsspruch (29.08.2026, noch am selben Tag):**
> Die AGARD-Abnahme ist durchgeführt und hat **gegen** die Richtung dieses
> Indizes entschieden — die publizierte Skalierung ist richtig
> (Umlenkungsresiduum +0,36 % gegen −20,8 %; `AGARD_ABNAHME.md`, Schritt 4).
> Befund 4 lautet damit neu: **Nicht die Normierung ist das Problem, sondern
> die Drehmomentbilanz-Diagnostik selbst.** Bei starkem periodischem Anteil
> (B = 5, dreifache MHN-Belastung) läuft das Druckintegral gegen die
> Drallbilanz um ~4 % auseinander, obwohl die Geometrie die richtige ist;
> dass die 1/B-Fassung die Bilanz scheinbar schließt, liegt daran, dass sie
> den periodischen Anteil fast abschaltet — sie behandelt das Symptom durch
> Amputation. **Offener Punkt (neu gefasst):** Herkunft der ~4 %-Lücke im
> Druckintegral bei starkem periodischem Anteil klären (Kandidaten:
> Kantenbeiträge des Druckintegrals an VK/HK, fehlende höhere Harmonische in
> der dp-Auswertung, Auswertung der Blattgrenzen). Bis dahin gilt die
> Bilanz als Konvergenz- und Plausibilitätswächter, an hochbelasteten
> Punkten aber nicht als Skalierungs-Schiedsrichter.

## Auflösung von Befund 4 (29.08.2026, dritte Fassung — abgeschlossen): die ~4 % sind der Linearisierungsrest des periodischen Anteils

**Diagnoseweg** (`debug_druckintegral.py`; Reproduzierfall, Geometrie nach
der Konvergenz eingefroren, nur die Auswertung variiert):

1. **Zerlegung.** dp ist linear in den Geschwindigkeiten, also
   T_druck = T_mittel + T_per. Ergebnis: T_mittel trifft die Drallbilanz auf
   **−0,03 %** (61×21) bzw. **−0,01 %** (101×33) — die gesamte Lücke sitzt im
   periodischen Anteil (**+3,98 % / +4,45 %**). Theoretischer Grund: mit der
   Stokes'schen Stromfunktion ist Bf·r·c̄·∇(rc̄θ) = J(Ψ, rc̄θ) eine
   Jacobi-Determinante; ihr Gebietsintegral ist ein Randintegral und ergibt
   exakt ρ·Q·Δ(rc̄θ) mit **dΨ-gewichteten** Mittelwerten. Alle drei
   Euler-Gewichtungen (kern `c_z·r`, dΨ an VK/HK, dΨ an den Gebietsrändern)
   stimmen auf 0,00 % überein — an der Drallseite ist nichts zu holen.
2. **Ausgeschlossen wurden der Reihe nach:**
   - *Kantenbeiträge VK/HK:* die VK+HK-Zellen tragen zusammen 0,03 %
     (mittel) bzw. 0,01 % (fein); der periodische Beitrag ist glatt über die
     Sehne verteilt (vorn +, hinten −, Netto +4 %).
   - *Fehlende höhere Harmonische in der dp-Auswertung:* N bis zur
     Phasengrenze erhöht (13 bzw. 17 statt 2/3): T_per plateaut bei
     +4,3 % / +4,65 % und fällt nicht gegen null.
   - *Deterministischer Spannungsfluss* ⟨c′_m·rc′_θ⟩ durch die
     VK/HK-Bilanzebenen (der Term, den ρQΔs formal unterschlägt):
     −0,5 % / −0,2 %, falsches Vorzeichen, zu klein.
   - *Dickenkopplung* (der periodische Löser sieht die Versperrung nicht):
     Entwurf mit t→0 (Bf ≡ 1) lässt die Lücke unverändert (+4,03 %).
3. **Positiver Befund — Skalierung:** Belastungsstudie mit λ·rcu_ein:
   Lücke/λ ≈ 6,5 % nahezu konstant für λ ≤ 0,75, d. h. **T_per ~ λ²** —
   ein Term zweiter Ordnung (bei λ = 1 drückt die Geometrieanpassung den
   Wert auf 4 %). Gegenprobe MHN-1680 (⅓ Belastung, B = 6): T_per = −0,25 %,
   T_mittel = −0,09 %. Passt zur Referenz, die am eigenen Fall 3 % misst
   (Modulkopf `loads.py`).

**Lesart:** Der periodische Anteil wird **linearisiert** gelöst. Im
Kontinuum verlangt die Sägezahn-Identität ⟨c′·∇(rc′_θ)⟩ = c′_bl·∇s̄, und der
Impulssatz erzwingt ∫ c′_bl·∇s̄ r dA = 0 — aber nur für die exakte,
nichtlineare Lösung. Die linearisierte Lösung lässt genau in diesem
Funktional einen Rest **zweiter Ordnung in der Belastung** stehen. Bei
mäßiger Belastung (MHN) ist er im Rauschen, an hochbelasteten Punkten trägt
er mehrere Prozent. Kein Implementierungsfehler, kein Geometriefehler
(AGARD-Abnahme bestätigt die Geometrie unabhängig).

**Umsetzung:**

- `kern.entwerfen` zerlegt das Druckintegral jetzt selbst; die Kennzahlen
  weisen **„Abweichung mittlerer Anteil [%]"** (der scharfe Wächter;
  beobachtet ≤ 0,2 %) und **„Linearisierungsrest [%]"** (Belastungs­indikator)
  getrennt aus. „Abweichung [%]" (gesamt) bleibt unverändert erhalten.
- `kern._mittel` (Euler-Seite) gewichtet jetzt mit **dΨ** statt `c_z·r` —
  die exakte Gewichtung des Randintegrals; beim Freiwirbel identisch
  (MHN-Zahlen bitgleich), beim Exponent-Drall fällt damit ein reiner
  Gewichtungsfehler von 0,6 % aus dem Wächter heraus.
- Testwächter: `tests/test_loads.py::test_mittlerer_anteil_trifft_die_drallbilanz`
  (mittlerer Anteil gegen dΨ-Bilanz < 0,5 %; Linearität der Zerlegung).
  **159 Tests grün**, MHN-Freigabe unverändert (26 879 Nm, gesamt 0,50 % =
  0,19 % Wächter − 0,31 % Rest; `entwurf_final.py` unverändert 0,37 %).
- **Gegenprobe am Schwesterfall** (D_a 2,4, ν 0,45, n 160, H 14, Q 17,
  B 7, `Drall("exponent", 1.0)`, mittel): gesamt 7,09 % = **0,05 % Wächter
  − 7,14 % Rest**. Der Riss durch die fehlende freie Wirbelstärke sitzt
  also vollständig und sauber getrennt im periodischen Anteil — genau dort
  misst die Modellerweiterung ihren Fortschritt.
- **Messlatte für die Modellerweiterung** (freie Wirbelstärke) präzisiert:
  „die Bilanz muss schließen" heißt fortan „der **mittlere Anteil** trifft
  die dΨ-gewichtete Drallbilanz"; der Linearisierungsrest wird getrennt
  ausgewiesen und ist kein Abnahmekriterium der Geometrie.
- Die Einstufung des H15-Exports als „nicht CFD-reif wegen ~4 %" ist damit
  hinfällig — die 4 % sind erklärt und kein Geometriemangel. Ob neu
  exportiert wird, ist Anwenderentscheidung.

## Befund 1, Nachprüfung nach dem Gitterfix — die Wand ist echt

ν = 0,45 bricht mit dem gestuften Gitter **unverändert** an der VK-Linie ab,
und C_ξ wird mit der Verfeinerung *negativer* (−0,51 / −2,49 / −4,12 bei
41/61/81): die Rückströmspitze an der Nabenvorderkante ist ein aufgelöstes
Strömungsmerkmal, kein Nahtartefakt. Die Schlussfolgerung aus Befund 1
steht damit auf festem Grund: **ν = 0,45 an diesem Betriebspunkt erfordert
spannweitig veränderliche Arbeit, also die Modellerweiterung um freie
Wirbelstärke** (Anforderungsliste in `Referenz/GLEICHUNGSABGLEICH.md`).
Anwenderentscheidung vom 29.08.2026: ν = 0,45 muss realisierbar werden, und
das Modell wird dafür nicht verbogen (kein Kalibrieren an der gebauten
Maschine) — der Weg führt über die Erweiterung, nicht über Parameter.

## Befund 3 — Der Winkelkonventions-Fallstrick hat wieder zugeschlagen

Die erste Fassung der HK-Platzierung rechnete l_m = φ·r·**w/c_m** statt
φ·r·**c_m/w** (tan β gegen die falsche Richtung) — Sehnen wuchsen zum Kranz
statt zur Nabe, Faktor tan² Fehler, genau wie im Modulkopf von
`preliminary.py` gewarnt. Behoben; der Fallstrick bestätigt seine Warnstufe.

## Stand des Ergebnisses

`ausgabe_vorauslegung_H15/` enthält den Export des konvergierten Falls
(ν = 0,569, B = 5, mittleres Gitter, vor dem Gitterfix). Nach dem Fix läuft
der Fall auch auf feinem Gitter; **CFD-reif ist er trotzdem noch nicht**,
weil die Momentbilanz bei ~4 % konvergiert (Befund 4) statt < 0,5 %. Erst
nach Klärung der Faktor-B-Frage neu exportieren.

> **Nachtrag nach der Auflösung von Befund 4:** Die 4 % sind als
> Linearisierungsrest erklärt; der maßgebliche Wächter (mittlerer Anteil
> gegen dΨ-Bilanz) schließt auf −0,01 % (fein). Der Export ist damit aus
> Bilanzsicht nicht mehr zu beanstanden — Neubewertung/Neuexport ist
> Anwenderentscheidung.

## Nächste Schritte, priorisiert (Stand nach Auflösung von Befund 2)

1. **Befund 4 klären:** `reference_normalisation` durch `kern.entwerfen`
   reichen, Reproduzierfall mit beiden Normierungen rechnen; falls die
   Referenzskalierung die Bilanz schließt, ist die AGARD-Abnahme
   (`Referenz/AGARD_ABNAHME.md`) von nachrangig wieder auf klärend zu stufen.
2. **Modellerweiterung freie Wirbelstärke** (Anwenderentscheidung: ν = 0,45
   muss realisierbar sein, ohne das Modell zu verbiegen). Anforderungsliste:
   die vier Punkte in `Referenz/GLEICHUNGSABGLEICH.md` — Wirbelterm in Ω,
   erweiterte Clebsch-Zerlegung, Wandbedingung HT84-II Gl. (22),
   Austrittsverlust-Aussage. Das ist ein eigenes Arbeitspaket in
   Phasengröße.
3. Der eskalierte offene Punkt „Robustheit über der Sehne" aus
   `ONBOARDING.md` §9.2 sollte nach dem Gitterfix an MHN neu vermessen werden
   (151/201/251 Sehnenknoten auf dem Spannwinkelpfad) — vermutlich war die
   dort beobachtete Nicht-Konvergenz dieselbe Naht in schwächerer Form.
