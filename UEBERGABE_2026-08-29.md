# Übergabe — Stand 29.08.2026

Schnittstellendokument für die nächste Sitzung. Es fasst die Arbeitstage
28./29.08.2026 zusammen: was entstanden ist, was entschieden wurde, was als
Nächstes ansteht und welche neuen Fallstricke gelten. Einstieg wie immer:
zuerst dieses Dokument, dann [`ONBOARDING.md`](ONBOARDING.md); die
Clean-Room-Regel (D4) gilt **vor dem ersten Codeblick** und wurde am
29.08.2026 ausdrücklich bestätigt.

---

## 1. In einem Absatz

Ziel dieser Tage war die Kette **(Q, H, n) → Meridianschnitt → 3D-Geometrie**
mit möglichst wenig Vorgaben. Sie existiert jetzt (`Referenz/_vorauslegung/`)
und hat für die neue Zielmaschine **H = 15 m, Q = 21 m³/s, n = 180 min⁻¹**
eine konvergierte Geometrie exportiert. Unterwegs wurden ein Gitterfehler
gefunden und behoben, die alte **Faktor-B-Frage per AGARD-Abnahme endgültig
entschieden** (publizierte Skalierung richtig) und eine echte Modellgrenze
belegt: das Nabenverhältnis 0,45, mit dem der Anwender baut, verlangt an
diesem Betriebspunkt **spannweitig veränderliche Arbeit** — die
Modellerweiterung um freie Wirbelstärke ist damit das nächste große Paket.
Teststand: **166 grün** (vorher 152); der MHN-1680-Freigabelauf reproduziert
unverändert. Nachträge vom selben Tag (Abendsitzung): **(i)** die
Druckintegral-Diagnostik (Punkt 1 der Arbeitsreihenfolge) ist erledigt —
die ~4 % sind der Linearisierungsrest des periodischen Anteils, die Bilanz
ist als Abnahmeinstrument per Zerlegung repariert (Abschnitt 4 und
`Referenz/_vorauslegung/BEFUNDE.md`); **(ii)** die Modellerweiterung freie
Wirbelstärke ist gestartet: Bestandssichtung, Abnahmekriterien, die
mittlere Strömung fertig hergeleitet, K2-Referenzlöser gebaut und der
erste Löser-Baustein implementiert und abgenommen
(`Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`).

## 2. Was entstanden ist

| Baustein | Ort | Stand |
|---|---|---|
| Lückenanalyse (Q,H,n)→Geometrie | [`LUECKENANALYSE_VORAUSLEGUNG.md`](LUECKENANALYSE_VORAUSLEGUNG.md) | Grundlage der Arbeitstage; Nachträge eingepflegt |
| Literaturbeschaffung Kaplan | [`Literatur/Kaplan_Auslegung/BESCHAFFUNGSLISTE.md`](Literatur/Kaplan_Auslegung/BESCHAFFUNGSLISTE.md) | de Siervo Teil 1+2 im Haus (waren TIB-Kopien von 2022, jetzt `93_/94_…pdf`); subito-Bestellung Schweiger/Gregori, Lugaresi/Massa, Thomann **läuft beim Anwender** |
| de-Siervo-Digitalisat, geprüft | [`Literatur/Kaplan_Auslegung/DESIERVO_GLEICHUNGEN.md`](Literatur/Kaplan_Auslegung/DESIERVO_GLEICHUNGEN.md) | alle Gleichungen mit r/s, Konventionen (n_s mit **P in kW**!), Errata der Quelle belegt; Bildausschnitte in `_digitalisat/` (Lesefassung als HTML noch offen) |
| Hauptabmessungen aus (Q,H,n) | `Referenz/_vorauslegung/desiervo.py` | D_a-Korrelation +1,1 % an MHN-1680; Nechleba-Tafel für ν/B; CLI: `python Referenz\_vorauslegung\desiervo.py H Q n` |
| Volle Kette bis zur Geometrie | `Referenz/_vorauslegung/vorauslegung.py` | B + Spannwinkel-Tripel aus c_L-Zielen, Newton auf Zielwerte, ruft `entwerfen`, Export. `kern.Kanten` kann jetzt spannweitige Tripel (glatt geblendet) |
| Befundprotokoll der ersten Läufe | [`Referenz/_vorauslegung/BEFUNDE.md`](Referenz/_vorauslegung/BEFUNDE.md) | Befunde 1–4 samt Auflösungen/Umdeutungen — **lesen, bevor an Löser oder Kette gearbeitet wird** |
| Gitterfix Blocknähte | `src/inverse_design/channel.py::_graded_zone` | Vor-/Nachlauf geometrisch gestuft; Wächtertest `test_schrittweite_schliesst_an_den_kanten_stetig_an`; `axial_bladed_mesh` (MHN-Pfad) unberührt |
| Schlichting-Gitteranalyse | `Referenz/_agard/schlichting.py` | dreistufig verifiziert (Matrix/Lösungen/Endgrößen); **sechs Errata in AGARD-AG-220 belegt** (Modulkopf) |
| Schiedsspruch Faktor B | `Referenz/_agard/schiedsspruch.py`, [`Referenz/AGARD_ABNAHME.md`](Referenz/AGARD_ABNAHME.md) | Abnahme vollständig; Dauertest in `tests/test_schlichting.py` |
| Normierungsschalter | `kern.Rechenoptionen.referenz_normierung` | nur noch Diagnose; Voreinstellung = publiziert = richtig |
| Export Zielmaschine | `ausgabe_vorauslegung_H15/` | ν = 0,569, B = 5, mittleres Gitter — Bilanzeinwand (~4 %) durch Auflösung von Befund 4 **ausgeräumt** (Linearisierungsrest, Wächter −0,01 %); Neuexport nach Gitterfix = Anwenderentscheidung |
| Druckintegral-Diagnose (Befund 4) | `Referenz/_vorauslegung/debug_druckintegral.py` | Zerlegung, Harmonischen-/Dicken-/Belastungsstudie, Korrelationsfluss; Auflösung in `BEFUNDE.md` |
| Bilanz-Zerlegung als Kennzahlen | `app/kern.py` (`Ergebnis.kennzahlen`) | „Abweichung mittlerer Anteil" (Wächter, ≤ 0,2 %) und „Linearisierungsrest" getrennt; `_mittel` jetzt dΨ-gewichtet (Freiwirbel bitgleich); Wächtertest `test_mittlerer_anteil_trifft_die_drallbilanz` |
| Herleitung freie Wirbelstärke | [`Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`](Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md) | Phase 0 (Bestandssichtung, 7 Codestellen, K1–K6) und Phase 2 Teil 1 (mittlere Strömung, Gl. 10.2/10.3) fertig; offen: periodischer Anteil (F1-Rest), K3 |
| K2-Referenzlöser Bragg-Hawthorne | `Referenz/_wirbel/bragg_hawthorne.py` | Newton-Löser, zwei geschlossene Ankerlösungen, Ordnung 2,00; Dauertest `tests/test_bragg_hawthorne.py`; Demo zeigt c_z-Umverteilung bei Nabenentlastung |
| Löser-Baustein mittlere Strömung | `src/inverse_design/meanflow.py::solve_mean_flow` | neue optionale Parameter `extra_vorticity`/`sheet_region`/`psi_inlet`/`psi_outlet`, Voreinstellung **bitidentisch** (Wächter); trifft K2-Referenz < 2e-4 (`tests/test_meanflow_wirbel.py`); noch **nicht** in `run_design`/`kern` verdrahtet |

## 3. Entscheidungen dieser Tage (Fortschreibung von D1–D12)

| # | Entscheidung | Begründung, kurz |
|---|---|---|
| D13 | **ν = 0,45 ist Eingabe (Hausstandard), keine Korrelationsausgabe** | beide gebauten Maschinen haben 0,45 unabhängig von n_s; Korrelationen (0,54–0,57) nur als Kontext ausweisen |
| D14 | **Weg zu ν = 0,45 ist die Modellerweiterung freie Wirbelstärke** — kein `Drall("exponent")` als Auslegung, keine Kalibrierung an der gebauten Maschine | Anwender: „ein fehlerhaftes Modell nicht verbiegen, damit singulär etwas Richtiges rauskommt" |
| D15 | **Faktor B: publizierte Skalierung** (`reference_normalisation=False`), Frage geschlossen | AGARD-Schiedsspruch +0,36 % gegen −20,8 %; Momentbilanz als Gegenindiz widerlegt (heilt per Amputation) |
| D16 | **Clean-Room (D4) bestätigt** | GPL-Wechsel brächte nichts (Engpass-Physik fehlt dort; Referenz nachweislich fehlerhaft) und kostete die Lizenzfreiheit unumkehrbar |

## 4. Vereinbarte Arbeitsreihenfolge

1. ~~**Druckintegral-Diagnostik** (Befund 4, umgedeutet)~~ — **ERLEDIGT
   (29.08.2026, noch am selben Tag).** Beide benannten Kandidaten
   (Kantenbeiträge, höhere Harmonische) sind ausgeschlossen; die ~4 % sind
   der **Linearisierungsrest zweiter Ordnung** des periodischen Anteils
   (Diagnoseprotokoll: `Referenz/_vorauslegung/BEFUNDE.md`, „Auflösung von
   Befund 4, dritte Fassung"; Werkzeug:
   `Referenz/_vorauslegung/debug_druckintegral.py`). Das Abnahmeinstrument
   für Schritt 2 ist geschärft: `kern`-Kennzahlen weisen jetzt „Abweichung
   mittlerer Anteil [%]" (Wächter, beobachtet ≤ 0,2 %) und
   „Linearisierungsrest [%]" getrennt aus; Testwächter
   `test_mittlerer_anteil_trifft_die_drallbilanz`. **159 Tests grün.**
2. **Modellerweiterung freie Wirbelstärke** (das Hauptpaket, Phasengröße).
   ~~Phase 0: Bestandssichtung …~~ — **Phase 0 ERLEDIGT (29.08.2026):**
   `Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md` liegt vor (Bestandssichtung
   aller Kandidaten inkl. Y91/57/11/12/76; Befund: keine fertige
   Formulierung im Bestand, aber Y91 Gl. (3.14) trägt beliebiges rV̄θ(r,z),
   die Löser-Gleichungen sind **im Blattbereich bereits allgemein**, die
   Freiwirbel-Annahme sitzt an sieben benannten Codestellen außerhalb;
   Abnahmekriterien K1–K6 festgelegt; zu beschaffen: Dang & McCune 1984,
   ICIDES-I — exakte Referenz im Dokument). **Phase 2 Teil 1 und die
   K2-Referenz ebenfalls ERLEDIGT (29.08.2026):** die mittlere Strömung ist
   vollständig hergeleitet — ω̄_θ = Schichtterm − r·dĪ/dψ, außerhalb
   Bragg-Hawthorne, an VK/HK stetig, Freiwirbel-Grenzfall exakt (Abschn. 10
   des Dokuments; Korrektur: auch bei drallfreiem Austritt ist die
   Abströmung rotationsbehaftet). K2-Referenzlöser
   `Referenz/_wirbel/bragg_hawthorne.py` verifiziert (Ordnung 2,00, zwei
   geschlossene Lösungen). **Auch der Löser-Baustein ist schon drin:**
   `solve_mean_flow` trägt jetzt `extra_vorticity`/`sheet_region`/
   `psi_inlet`/`psi_outlet` (Voreinstellung bitidentisch, eigener Wächter)
   und trifft die K2-Referenz auf < 2e-4 (`tests/test_meanflow_wirbel.py`;
   **166 Tests grün**). ~~Offen: … Verdrahtung in `run_design`/`kern`~~ —
   **Verdrahtung ERLEDIGT (30.08.2026, siehe Nachtrag unten und
   `Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md` Abschn. 12).** Offen
   bleiben: periodischer Anteil unter konvektierter Wirbelstärke (F1-Rest,
   dafür Dang & McCune beschaffen — jetzt **der** Engpass für K4/K5),
   K3-Referenz. Die vier fehlenden
   Modellstücke stehen in `Referenz/GLEICHUNGSABGLEICH.md`. Messlatte
   (präzisiert durch die Auflösung von Befund 4): bei r·c̄_θ ~ r muss der
   **Linearisierungsrest** (Kennzahl in `kern`) vom heutigen −7,1 %
   (Schwesterfall, mittel) auf das Niveau des reinen Linearisierungsrests
   fallen (Freiwirbel vergleichbarer Belastung: Betrag ≲ 1–2 %); der
   Wächter „Abweichung mittlerer Anteil" bleibt dabei < 0,1 % und die
   Freiwirbel-Fälle müssen bitgenau Grenzfall bleiben; am Ende muss der
   ν-0,45-Fall konvergieren.
3. **Dickenfamilie ohne Vorlage** (Lücke 2.2, parallelisierbar; NACA 824 als
   freie Quelle notiert). Dazu gehört, das Rechengebiet von der
   Vorlagensehne zu entkoppeln (`entwerfen` nutzt sie noch für z0/z1).
4. c_L-Ziele/B-Wahlregel härten (die verifizierte Schlichting-Analyse taugt
   jetzt als unabhängiges Bewertungsinstrument für Schnitte) und die Kette
   von `Referenz/_vorauslegung/` in `preliminary.py`/`kern.py`/Oberfläche
   überführen.
5. Bei Eintreffen der subito-Lieferungen: Beschaffungsliste abhaken,
   D_a-Korrelation ggf. härten.

## 5. Neue Fallstricke (Ergänzung zu PROJEKTSTAND Abschnitt 7)

1. **n_s-Konventionen:** de Siervo rechnet mit P in **kW**, Nechleba in
   **PS** — Faktor 1,166 in n_s, ~9 % in D_M. Exakte Umrechnung:
   n_s(kW) = n_q·√(g·η_h).
2. Der **tan-β-Fallstrick** aus `preliminary.py` hat wieder zugeschlagen
   (Sehnen wuchsen zum Kranz statt zur Nabe). Bei jeder neuen Formel mit
   Staffelungswinkeln: Konvention gegen Umfang oder Meridian explizit prüfen.
3. **c_θ/u > 1 an der Nabe** ist formal zulässig, empirisch bricht das
   Charakteristikenverfahren im Freiwirbel dort aber ab (2 von 2 Fällen) —
   als Warnschwelle führen, nicht als Verbot.
4. **Die Drehmomentbilanz ist kein Skalierungs-Schiedsrichter** — sie kann
   systematisch in die falsche Richtung zeigen (D15). Seit der Auflösung
   von Befund 4 gilt genauer: die **Gesamtabweichung** taugt an
   hochbelasteten Punkten überhaupt nicht als Gütemaß (sie enthält den
   belastungsquadratischen Linearisierungsrest); Wächter ist die Kennzahl
   „Abweichung mittlerer Anteil", Physik-Indikator der
   „Linearisierungsrest".
5. Der **symmetrische 2D-Grenzfall ist bei voller Iteration nicht
   normierungsinvariant** (die 9-Stellen-Identität gilt nur für die
   Einmalauswertung bei f = 0) — als Kalibrierfall untauglich.
6. archive.org-Hefte der WP&DC liegen nur in der Sammlung `printdisabled` —
   nicht allgemein leihbar; Beschaffung über subito (Nachweise in der
   Beschaffungsliste).
7. Die AGARD-Tafelseiten S231/S552 ff. sind **um 180° gedreht gesetzt**;
   Errata der Tafeln 4.6/4.8/4.9 im Modulkopf von `schlichting.py`.

## 6. Reproduzierbarkeit (geprüft 29.08.2026)

```
python -m pytest -q                                        # 166 Tests, ~15 s
python Referenz\_vorauslegung\debug_druckintegral.py       # Befund-4-Diagnose (mittel|fein|dicke|belastung|mhn)
python Referenz\_wirbel\bragg_hawthorne.py                 # K2-Referenz, Selbstverifikation + Stufe-A-Demo
python Referenz\_mhn\entwurf_final.py                      # MHN-Freigabe, unverändert
python Referenz\_vorauslegung\desiervo.py 15 21 180        # Hauptabmessungen
python Referenz\_vorauslegung\vorauslegung.py 15 21 180 --nu=0.569 --stufe=mittel
python Referenz\_agard\schlichting.py                      # AGARD-Verifikation (3 Ebenen)
python Referenz\_agard\schiedsspruch.py                    # Schiedsspruch, 161er-Gitter
```

Erwartung: Suite grün; MHN unverändert (26 879 Nm Drallbilanz, Abweichung
grob 0,50 % = 0,19 % Wächter − 0,31 % Rest); Schiedsspruch publiziert
≈ +0,4 %, Referenz ≈ −21 %; Bragg-Hawthorne-Verifikation Ordnung 2,00,
Demo-c_z Abströmung Nabe/Kranz ≈ 9,85/3,18 m/s.

## 7. Kleinkram / Hygiene

- `Literatur/Kaplan_Auslegung/OneDrive_1_28.8.2026(.zip)` sind Duplikate der
  eingepflegten PDFs — können weg (Anwenderentscheidung).
- Lesefassung des de-Siervo-Digitalisats (HTML mit Originalsatz + Bildern)
  ist vorbereitet (`_digitalisat/` enthält alle Ausschnitte), aber nicht
  gebaut — auf Wunsch nachholen.
- Dokumentationsdrift: `app/README.md` verneint noch die Meridianfähigkeit
  der Oberfläche (überholt). ~~ONBOARDING-Zahlen überholt~~ — behoben
  29.08.2026 (Nachtrag im Prüfprotokoll, Ordnerkarte auf 166).

---

## Nachtrag 30.08.2026 — Verdrahtung der Modellerweiterung (Phase 4, Stufe A)

Die Verdrahtung in `run_design`/`kern` ist **erledigt**; Details, Messungen
und drei neue Befunde in `Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`,
Abschnitt 12. Kurzfassung:

- **Neu:** `src/inverse_design/vortex.py` (konvektierter Wirbelterm,
  1D-Randprofile, Randabflachung); `run_design(free_vorticity=True)` mit
  Aufschaltrampe und ψ-Fixpunkt; `solve_periodic(source_region=…)`
  (Phantomquellen-Maske, Kandidatennäherung); `kern.Drall("nabenentlastung",
  entlastung=…)` als Entwurfspfad mit K6-Randabflachung (`"exponent"`
  bleibt Diagnose, bitgleich).
- **Teststand: 181 grün** (vorher 166); K1 bitgenau auf drei Ebenen;
  MHN-Freigabelauf reproduziert unverändert (26 878,5 Nm, 0,37 %).
- **Befund 5:** die Stufe-A-Abströmung hat eine harte Variationsgrenze
  (Rückströmung am Kranz im voll ausgebildeten Profil); Exponent-1 am
  Schwesterfall überschreitet sie — der Löser meldet das jetzt als
  Modellgrenze statt kommentarlos abzubrechen.
- **Befund 6:** die Momentbilanz sieht die Mittelströmungs-Erweiterung
  praktisch nicht (Rest −3,29 → −3,11 % bei MHN-exponent); der Wächter
  bleibt überall ≤ 0,2 % (erste K4-Hälfte erfüllt). Der Bilanzhebel liegt
  im **periodischen** Modellstück — Dang & McCune (L1/L2) ist damit der
  Engpass für K4 **und** K5.
- **Befund 7 (Zielfall):** H15 mit ν = 0,45 — die VK-Rückströmspitze fällt
  monoton mit der Entlastung (C_ξ −3,35 → −0,03); mit B = 8–10 und
  Entlastung 0,45–0,50 läuft der Fall auf grob erstmals **ohne Abbruch**
  durch (Grenzzyklus df ≈ 0,39° > Toleranz; Wächter 0,07 %); auf mittel
  bleibt die Spitze — sie ist periodisch (F1-Rest). K5 offen, aber messbar
  näher.
- Arbeitsreihenfolge unverändert, Dringlichkeit präzisiert: **(1)** L1/L2
  beschaffen (Anwender), **(2)** K3-Referenz, **(3)** Vorauslegungs-Kopplung
  (Entlastungsprofil + B-Wahl in `vorauslegung.py`).
- **Korrektur (30.08., später):** L1 (Dang & McCune, ICIDES-I) ist **nicht
  beschaffbar**. Ersatzweg festgelegt (Herleitung Abschn. 8,
  `BESORGUNGSLISTE.txt` 2c): **L3 verifiziert** — Zangeneh,
  „Inverse Design … Vaned Diffusers in Inlet Shear Flows",
  J. Turbomach. 118 (1996) 2, 385–393; laut Abstract exakt das fehlende
  Modellstück („Secondary Flow Approximation": Bernoulli-Flächen von der
  mittleren Strömung konvektiert), per subito bestellbar. F1-Weg: eigene
  Herleitung mit L3 als Prüfstein; K3-Referenz vorgezogen.
- **K3 ERFÜLLT (30.08., später):** Aktuatorkanal-Referenz
  `Referenz/_wirbel/aktuator_kanal.py` (HT84-II §3.1, verallgemeinert um
  Gl. 10.2; unabhängige Diskretisierung, Ordnung 2,0) und Dauertest
  `tests/test_aktuator_kanal.py`: `run_design` konvergiert mit wachsendem
  B gegen die Referenz (max|Δf| 2,6e-2 → 2,7e-3 rad, B = 8…64). Damit
  existiert das unabhängige Abnahmeinstrument für spannweitig
  veränderliche Arbeit, das die Bilanz nicht sein kann (Befund 6);
  Details Herleitung Abschn. 12.6. **Teststand: 183 grün.**
- **PHASE 2 TEIL 2 ABGESCHLOSSEN (30.08., abends):** L3 traf noch am
  selben Tag ein (`Literatur/95_Zangeneh_1996_…_JTM-118-385.pdf`) und ist
  eingearbeitet (Herleitung, **Abschn. 13**): Unsere Formulierung ist
  term für term die **Secondary-Flow-Approximation** von Z96 (Gl. 6/A9,
  Konsistenzbeweis im Appendix) — die θ-Komponente von ∇Ī×∇τ̄ ist exakt
  der Term −r·Ī′(ψ) aus Gl. 10.2 (nachgerechnet), und der konvektierte
  Anteil trägt **keine periodischen Quellen**: die „Kandidatennäherung"
  war die konsistente Näherung. **F1 und F6 geklärt (SFA-Niveau); K4
  revidiert** (die erwartete Rest-Verschiebung war eine
  Vor-SFA-Vermutung — Fortschrittsinstrument ist K3). Stufe A ist damit
  **vollständig formuliert**; offen: K5 als Entwurfsraum-/
  Konvergenzfrage (Vorauslegungs-Kopplung, B-Wahl, ggf. Stufe B),
  Ausbaustufen L4 (Bernoulli-Flächen-Verzerrung) und Stufe B.
- **K5 ERREICHT auf grob und mittel (30.08., nachts; Herleitung
  Abschn. 14):** Die Vorauslegungskette ist ans Wirbelmodell gekoppelt
  (`vorauslegung.py --entlastung`), und der Zielfall **H15 mit ν = 0,45
  konvergiert erstmals**: Entlastung 0,45, B = 7 (automatische Wahl),
  22 Durchläufe (mittel), Wächter 0,00 %, Leistung 2837 kW (Soll +0,16 %;
  Variante B = 8/c_L 1,0: exakt), c_θ/u Nabe 0,89 < 1, Export läuft
  durch, Austrittszustand ausgewiesen (kinetischer Mehrgehalt 17,8 % von
  g·H — der Preis der Entlastung; Stufe B bleibt der Weg, ihn zu
  senken). Dafür gebaut: Kettenkopplung mit radialem Gleichgewicht und
  Machbarkeitswächtern, Kappe an allen drei Stationen, B-Untergrenze =
  Nechleba-Anhalt, Grenzzyklus-Brecher in `run_design` (nur
  Wirbelmodell), iterative Leistungsnormierung in `kern`. **Feinstufe
  offen** — hängt an der Vorlagendicke (Lücke 2.2!) und der VK-Spitze,
  nicht an der Stufe-A-Formulierung. Entwurfsfenster: a ≈ 0,45…0,50,
  darunter VK, darüber Kranz (Befund 5). Export auf Anwenderwunsch
  erfolgt: `ausgabe_vorauslegung_H15_nu045/` (mittel, a = 0,45, B = 7,
  samt `PROTOKOLL.txt`) — als K5-Erstentwurf gekennzeichnet, nicht
  CFD-freigegeben.
- **REVISION B — K5 auf allen drei Stufen (30.08., spät; Herleitung
  Abschn. 14.4):** Der Anwender hat den Erstentwurf an der 3D-Ansicht
  zu Recht verworfen (invertierte Umschlingung, Kranz auf 117 %
  Freiwirbelniveau, 17,8 % g·H Austrittsscherung — die
  Vollspannweiten-Rampe beantwortet ein Nabenproblem mit einem
  Kranzproblem). `Drall("nabenentlastung")` hat jetzt den Parameter
  **`breite`** (Entlastungszone nabenseitig; 1,0 = alte Rampe,
  bitgleich; Kette: `--breite`). Mit a = 0,40 in Zone 0,3, B = 7:
  Kranz ≈ 107 % Freiwirbel nach Normierung (Vorgabeform 99 %; Vollrampe:
  117 %), Umschlingung 21/56/47°, Austritts-Mehrgehalt 3,7 % g·H,
  **fein konvergiert** (22 Dl., Wächter 0,01 %, P 2841,8 kW = Soll
  exakt) — der Feinstufen-Blocker ist damit weg. **Teststand: 184
  grün.**
- **REVISION C (31.08.; Herleitung Abschn. 14.5):** Zweiter
  Anwenderbefund an der 3D-Ansicht — Revision B hatte eine unruhige
  Mittelfläche (Umschlingung 21/56/47°, 9,5°-Sprung am Zonenrand), weil
  die entlastete Nabe bei cl_Nabe = 1,2 auch noch die kürzeste Sehne
  bekam. Hebel ist das **Naben-c_L-Ziel** (0,65 statt 1,2 → Nabensehne
  0,86 m, Solidity 2,0): Umschlingung jetzt **38 → 58 → 47° als glatter
  Bogen** (max. 3,9°/Schnitt), fein konvergent (17 Dl., Wächter 0,00 %,
  P 2845,5 kW, c_θ/u 0,84). Export auf **fein** ersetzt (Revision C).
  Merksatz: **Entlastung, Zonenbreite und Naben-c_L sind ein Tripel** —
  wer der Nabe Drall nimmt, muss ihr Sehne zurückgeben.

---

## Sitzungsende 31.08.2026 — Stand und Einstieg für die nächste Sitzung

**Wo wir stehen:** Die Modellerweiterung freie Wirbelstärke (Stufe A =
Secondary-Flow-Approximation, per Zangeneh 1996 bestätigt) ist fertig
verdrahtet und abgenommen (K1–K4, K6; K3 mit eigenem Aktuatorkanal-
Referenzlöser). Der ν-0,45-Zielfall rechnet auf allen drei Gitterstufen
durch — **K5 ist formal erfüllt, aber die Blattform ist vom Anwender
dreimal verworfen worden** (A: Vollrampe → Kranz-Überlast, Umschlingung
invertiert; B: Zonenknick, Nabensehne zu kurz; C: „immer noch nicht
gut", Beanstandung noch nicht weiter präzisiert). Die K5-Kriterien
messen Rechenbarkeit, nicht Blattgüte — **die Entwurfsabnahme ist der
offene Punkt.** Details und Kandidatenliste: Herleitung, Abschn. 14.6.

**Artefakte:** gültiger Entwurf = Revision C in
`ausgabe_vorauslegung_H15_nu045/` (fein, samt `PROTOKOLL.txt` mit
Revisionshistorie; NICHT CFD-freigegeben, NICHT formabgenommen);
3D-Ansicht als Claude-Artefakt „Laufrad H15 · ν 0,45" (im Terminal:
`/artifacts`). Teststand: **184 grün**; MHN-Freigabepfad bitgleich.

**Einstieg morgen (Vorschlag, Reihenfolge mit dem Anwender klären):**

1. **Beanstandung präzisieren + Formreferenz:** Was genau stört an
   Revision C (Mittenbuckel der Umschlingung? Nabenpartie? Verwindung?
   Sehnenverlauf?) — und die **gebaute ν-0,45-Maschine als
   Blattform-Referenz** daneben legen (kein D14-Verstoß: das Modell
   bleibt unangetastet, nur das Entwurfsziel wird präzisiert; ggf.
   deren .rtzt/Zeichnung beschaffen).
2. **Stufe B** (Restdrall an der Nabe): weniger Entlastung nötig →
   monotonere, klassischere Blattform + mildere Austrittsscherung —
   der seit Phase 0 vorgesehene Weg (Herleitung Abschn. 5, F5).
3. Glatte c_L-/Belastungs-Spannweitenprofile statt Dreipunkt-Tripel.
4. Dickenfamilie (Lücke 2.2).

**Neue Fallstricke aus diesen zwei Tagen:** (i) Momentbilanz sieht die
Mittelströmungs-Erweiterung nicht — Abnahmeinstrument ist K3, nicht die
Bilanz (Befund 6); (ii) Stufe-A-Abströmgrenze: Rückströmung am Kranz
begrenzt die Entlastung (Befund 5); (iii) Entlastung/Zone/Naben-c_L als
Tripel behandeln (14.4/14.5); (iv) Kranz-FW-Prozente immer **nach** der
Leistungsnormierung angeben; (v) `np.gradient` an Rändern nur 1. Ordnung
(edge_order=2) und f-Ableitungen nie zentral über Blattkanten bilden.
