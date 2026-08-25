# Beschaffung der Kernliteratur (Phase 0) — bibliografische Verifikation und OA-Recherche

Stand 13.08.2026. Geprüft über Crossref-API, OpenAlex-API, Unpaywall-API, Semantic-Scholar-API,
CORE-API v3, OpenAIRE-API, NASA NTRS-API, MIT DSpace-REST, Cambridge Apollo-REST
(`api.repository.cam.ac.uk`), Repositório da Universidade de Lisboa (DSpace-REST),
UCL Discovery (Jahresbrowse + OAI-PMH), ZDB-SRU und K10plus-SRU.

**Kurzbefund: Keine der sechs Arbeiten ist in irgendeiner legalen Open-Access-Fassung
verfügbar.** Alle sechs sind in Unpaywall, OpenAlex und Semantic Scholar übereinstimmend als
`closed` geführt, ohne Repositoriumsfundstelle. Dafür sind drei **frei zugängliche,
inhaltlich tragende Ersatzquellen** aus derselben Arbeitsgruppe (MIT Gas Turbine Laboratory)
gefunden und geladen worden — darunter eine 195-seitige MIT-Dissertation, die die vollständige
Herleitung (Clebsch-Ansatz, Mittel- und Periodenanteil, Randbedingungen, Blockage,
Kutta-Bedingung) enthält und Borges wie Zangeneh zitiert. Zusätzlich ist Zangenehs
Cambridge-Dissertation von 1989 katalogseitig nachgewiesen worden — sie ist gesperrt und für
kommerzielle Nutzung nicht freigegeben (Einzelheiten unter Punkt 1).

---

## 1. Zangeneh 1991 — IJNMF 13 (1991) 599–624

**Verifiziert (Crossref + OpenAlex, übereinstimmend):**

| Feld | Wert |
|---|---|
| Titel | A compressible three‐dimensional design method for radial and mixed flow turbomachinery blades |
| Autor | Zangeneh, M. (Mehrdad) |
| Zeitschrift | International Journal for Numerical Methods in Fluids |
| Band/Heft/Seiten | **13** (5), 599–624 |
| Erscheinungsdatum | 05.09.1991 |
| Verlag / ISSN | Wiley; 0271-2091 (print), 1097-0363 (online) |
| DOI | 10.1002/fld.1650130505 |
| OpenAlex | W2097950224, `is_oa=false`, `oa_status=closed`, `best_oa_location=null` |

Die Angaben in `FAHRPLAN.md` und `references.bib` sind korrekt; ergänzt werden kann die
Heftnummer 5.

**OA-Status: keine freie Fassung.**
- **UCL Discovery negativ geprüft** (Zangeneh ist seit 1988/90 am UCL): Die vollständigen
  Jahres-Browselisten `discovery.ucl.ac.uk/view/year/{1988,1989,1990,1991}.html` (bis 800 kB
  HTML, alle Datensätze des Jahrgangs) enthalten **keinen einzigen Zangeneh-Eintrag**. Die
  UCL-OA-Pflicht greift erst ab 2013; deponiert sind dort nur Zangenehs Arbeiten ab ca. 2010
  (z. B. Accepted Manuscripts unter `discovery.ucl.ac.uk/id/eprint/10109462`, `10174679`,
  `10174680`). Die Volltextsuche von UCL Discovery ist für Skripte durch Cloudflare gesperrt
  (HTTP 403), die Jahresbrowse-Seiten und OAI-PMH sind offen — daher ist der Negativbefund
  belastbar.
- CORE, OpenAIRE, BASE, Semantic Scholar: kein Repositoriumsvolltext, nur der Crossref-Metadatensatz.
- Wiley-Landing-Page antwortet auf automatisierte Zugriffe mit **HTTP 402 Payment Required**.

**Beschaffungsweg:** TIB Hannover (DE-89) hält die Zeitschrift gedruckt, Signatur
**`ZO 858`** (über K10plus-SRU verifiziert, Bestandsnachweise der Sonderhefte belegen die
laufende Reihe). Damit Aufsatzkopie über subito/Fernleihe. Alternativ Wiley-Einzelkauf
(Preis nicht verifizierbar, Seite blockiert automatisierte Abfragen).

**Zusatzbefund — die zugrunde liegende Dissertation ist katalogseitig verifiziert, aber
gesperrt.** In Cambridge Apollo liegt der Datensatz

> **Zangeneh-Kazemi, Mehrdad: „Three-dimensional design of radial-inflow turbines."**
> PhD thesis, University of Cambridge, Department of Engineering, eingereicht **21.02.1989**,
> Kennung **PhD.15514**, Handle **1810/250944**, `dc.rights = All Rights Reserved`.

Zwei Dinge folgen daraus. Erstens: **Zangeneh publizierte bis etwa 1990 unter
„Zangeneh-Kazemi"** — wer in Katalogen und Metadaten-APIs nur „Zangeneh" sucht, verliert die
frühen Arbeiten (auch ASME 88-GT-103 mit Dawes und Hawthorne läuft unter diesem Namen).
Zweitens: Der Apollo-Datensatz ist **reiner Metadatensatz ohne Volltext** — Sperrvermerk
`thesis_access_historical_dcu`, „not available on this repository until the author agrees to
make it public". Die Cambridge University Library fertigt auf Antrag über
<https://imagingservices.lib.cam.ac.uk/> eine Kopie an, aber ausdrücklich **nur „for the
purposes of private study and non-commercial research"**, ohne Weitergabe, und Zitieren
erfordert die Zustimmung des Autors (Dissertationen gelten in UK-Recht als unveröffentlicht).
→ Für ein kommerzielles Entwicklungsprojekt ist dieser Weg **rechtlich nicht tragfähig**;
er bleibt eine Option für rein private Einarbeitung. Der schnellere und saubere Weg ist die
Aufsatzkopie über die TIB.

---

## 2. Zangeneh & Hawthorne 1990 — ASME 90-GT-198

**Verifiziert (Crossref):**

| Feld | Wert |
|---|---|
| Titel | A Fully Compressible Three Dimensional Inverse Design Method Applicable to Radial and Mixed Flow Turbomachines |
| Autoren | Zangeneh, M.; Hawthorne, W. R. |
| Konferenz | ASME 1990 International Gas Turbine and Aeroengine Congress and Exposition, **Brüssel, 11.–14.06.1990** |
| Band | Volume 1: Turbomachinery |
| Paper-Locator | V001T01A059 (ASME Digital Collection, Proceedings-ID 79047) |
| DOI | 10.1115/90-GT-198 |
| OpenAlex | W2028274894, `closed` |

**Achtung — Fehler im Crossref-Datensatz:** Der zweite Autor ist dort als
„**Hawthrone**, W. R." erfasst (Tippfehler des Verlags-Deposits). Korrekt ist
**Hawthorne**. Dieser Fehler wandert über OpenAlex und CORE weiter; wer nach „Hawthorne"
sucht, findet das Paper in Metadaten-APIs nicht.

**OA-Status: keine freie Fassung** (Unpaywall/OpenAlex/S2 `closed`; keine Deposition in UCL
Discovery, siehe Punkt 1).

**Beschaffungsweg:** TIB Hannover führt die losen ASME-GT-Konferenzpapiere als eigene
Sammlung unter der Signaturreihe **`Z 457(<Jahr>-GT-…)`** (über K10plus für die Jahrgänge
1997–2001 direkt belegt: `Z 457(97-GT-1/GT-535)` … `Z 457(2001-GT-1/GT-597)`). Ein
Katalogsatz speziell für den Jahrgang 1990 war über K10plus-SRU **nicht** auffindbar — vor der
Bestellung mit der TIB abklären, ob `Z 457(90-GT-…)` vorhanden ist. Sicherer Alternativweg:
ASME Digital Collection, Einzelkauf des Proceedings-Beitrags.

---

## 3./4. Hawthorne u. a. 1984, Teile I und II — J. Eng. Gas Turbines Power 106

**Verifiziert (Crossref + OpenAlex, übereinstimmend):**

| | Teil I | Teil II |
|---|---|---|
| Titel | Theory of Blade Design for Large Deflections: Part I—Two-Dimensional Cascade | Theory of Blade Design for Large Deflections: Part II—Annular Cascades |
| Autoren | Hawthorne, W. R.; Wang, C.; Tan, C. S.; McCune, J. E. | Tan, C. S.; Hawthorne, W. R.; McCune, J. E.; Wang, C. |
| Band/Heft/Seiten | **106** (2), 346–353 | **106** (2), 354–365 |
| Datum | 01.04.1984 | 01.04.1984 |
| DOI | 10.1115/1.3239571 | 10.1115/1.3239572 |
| OpenAlex | W2047516567, `closed`, 85 Zitationen | W2028921686, `closed`, 65 Zitationen |
| ISSN | 0742-4795 / 1528-8919 | dito |

Die Angaben in `FAHRPLAN.md`/`references.bib` sind korrekt; ergänzt werden kann die
Heftnummer 2. Die abweichende Autorenreihenfolge zwischen Teil I und Teil II ist bestätigt
und **kein** Fehler.

**OA-Status: keine freie Fassung.**
- **MIT DSpace systematisch geprüft** (Tan, McCune, Hawthorne waren am MIT GTL): Die Sammlung
  „Gas Turbine Laboratory Reports" (Handle `1721.1/104382`) wurde **vollständig ausgelesen —
  123 Datensätze**. Ein GTL-Report mit dem Titel „Theory of Blade Design for Large Deflections"
  existiert dort **nicht**. Die Volltextsuche über MIT DSpace findet den Titel nur in
  Literaturverzeichnissen anderer Arbeiten.
- Cambridge Apollo (`api.repository.cam.ac.uk`): keine Treffer zu Hawthorne/Blade Design;
  der Dienst antwortete zeitweise mit Verbindungs-Timeouts, die erfolgreichen Abfragen lieferten
  0 Treffer.
- NASA NTRS: die beiden Aufsätze selbst sind nicht enthalten (siehe aber Ersatzquellen unten).
- CORE: nur ein CiteSeerX-**Zitations**datensatz zu Teil II (kein Volltext).
- Auf CiteSeerX liegt eine PDF-Kopie des verwandten ASME-Papers 92-GT-74 (Yang/Tan/Hawthorne)
  im CORE-Index (`core.ac.uk/download/357620390.pdf`). Herkunft und Rechtsstatus dieser Kopie
  sind ungeklärt (kein Repositorium, kein Autorendeposit) — **nicht geladen**.

**Beschaffungsweg:** TIB Hannover (DE-89), *Journal of Engineering for Gas Turbines and Power*,
Signatur **`ZS 4835/A [Haus2]`** (K10plus-SRU, PPN 12938187X). Beide Aufsätze stehen im selben
Heft 106(2) — eine Fernleih-/subito-Bestellung deckt S. 346–365 komplett ab. Alternativ
ASME-Einzelkauf.

---

## 5. Borges 1990, Teile I und II — J. Turbomach. 112

**Verifiziert (Crossref + OpenAlex, übereinstimmend):**

| | Teil I | Teil II |
|---|---|---|
| Titel (Journal) | **A Three-Dimensional Inverse Method for Turbomachinery: Part I—Theory** | **A Three-Dimensional Inverse Method for Turbomachinery: Part II—Experimental Verification** |
| Autor | Borges, João Eduardo | Borges, João Eduardo |
| Band/Heft/Seiten | **112** (3), 346–354 | **112** (3), 355–361 |
| Datum | 01.07.1990 | 01.07.1990 |
| DOI | 10.1115/1.2927666 | 10.1115/1.2927667 |
| OpenAlex | W2061344492, `closed`, 88 Zitationen | W2085857363, `closed`, 14 Zitationen |
| ISSN | 0889-504X / 1528-8900 | dito |

**Titelkorrektur — wichtig für `references.bib`:** In `FAHRPLAN.md` (und ebenso im
Literaturverzeichnis von Leguizamón & Avellan 2020, aus dem die Angabe stammt) steht
„A three-dimensional inverse **design** method for turbomachinery". Der bei Crossref und ASME
hinterlegte Titel lautet ohne „design": **„A Three-Dimensional Inverse Method for
Turbomachinery"**. Der Vorname des Autors ist **João Eduardo** (Crossref, Konferenzfassung).

**Zusätzlich verifiziert — die Konferenz-Erstfassungen** (nicht in `references.bib`):
ASME 1989 International Gas Turbine and Aeroengine Congress and Exposition, Toronto,
04.–08.06.1989, Volume 1: Turbomachinery —
- **89-GT-136**, DOI 10.1115/89-gt-136, „A Three Dimensional Inverse Method **in**
  Turbomachinery: Part I — Theory"
- **89-GT-137**, DOI 10.1115/89-gt-137, Part II — Experimental Verification

Beachten: In der Konferenzfassung heißt es „**in** Turbomachinery", in der Journalfassung
„**for** Turbomachinery". Beide Fassungen sind kostenpflichtig.

**OA-Status: keine freie Fassung.**
- Instituto Superior Técnico / Universidade de Lisboa: `repositorio.ulisboa.pt` (DSpace-REST)
  liefert für „Borges turbomachinery inverse" und „three-dimensional inverse design
  turbomachinery" **0 Treffer**; `scholar.tecnico.ulisboa.pt` ist erreichbar, führt aber keine
  Volltexte aus 1989/90. Das ist erwartbar: portugiesische Repositorien beginnen inhaltlich
  Ende der 1990er.
- Cambridge Apollo: 0 Treffer zu Borges (Borges' Promotionsumfeld war Cambridge/Whittle Lab).
- CORE/OpenAIRE: nur Crossref- und CiteSeerX-Zitationsdatensätze, kein Volltext. OpenAIRE führt
  Journal- und Konferenzfassung als zwei Datensätze, beide mit `bestaccessright = UNKNOWN`.

**Beschaffungsweg:** TIB Hannover (DE-89), *Journal of Turbomachinery*, Signatur
**`ZO 4532 [Haus2]`** (K10plus-SRU, PPN 129220361). Beide Teile stehen in Heft 112(3),
S. 346–361 — eine Bestellung genügt. Alternativ ASME-Einzelkauf.
**Priorität: hoch** (Teil I ist laut Leguizamón & Avellan der dem inkompressiblen Fall nähere
Ansatz und eine Hälfte des dokumentierten Widerspruchs zu Zangeneh).

---

## Was frei geladen werden konnte (Ersatz- und Stützquellen)

Da die Primärarbeiten geschlossen sind, wurde gezielt nach frei zugänglichen Arbeiten
**derselben Autoren und derselben Methodenlinie** gesucht. Drei Treffer, alle als echtes PDF
verifiziert (`%PDF`-Signatur, Seitenzahl, Titel im Text):

| Datei | Inhalt | Rechtsstatus |
|---|---|---|
| `Literatur/57_TanHawthorne_1993_NASA-CR-192957_3D-Flow-Radial-Turbomachinery.pdf` | **Tan, C. S.; Hawthorne, W. R.: „Three-Dimensional Flow in Radial Turbomachinery and Its Impact on Design", NASA-CR-192957 / NAS 1.26:192957**, Final Report zu Grant NAG3-772, MIT Gas Turbine Laboratory, Mai 1993, 15 S. Zusammenfassung der Methode: bezieht sich ausdrücklich auf „the two papers on the *Theory of Blade Design for Large Deflections* published in 1984" und begründet die Vorgabe von r·c̄_θ statt einer Druck-/Geschwindigkeitsverteilung. Enthält die **Begründung und den Anwendungsstand**, nicht die vollständige Herleitung. | NASA NTRS, `GOV_PUBLIC_USE_PERMITTED` |
| `Literatur/58_Dang_1983_MIT-GTL-173_2D-Design-Method-Highly-Loaded-Blades.pdf` | **Dang, T. Q.; McCune, J. E.: „A Two-Dimensional Design Method for Highly-Loaded Blades in Turbomachines", GT & PDL Report No. 173**, MIT, April 1983, 126 S. Nichtlineare 2D-Entwurfstheorie derselben Gruppe, ausdrücklich als auf 3D erweiterbar angelegt — das inhaltliche Gegenstück zu Teil I (ebenes Gitter). | MIT DSpace, Handle 1721.1/104697, ohne Nutzungsbeschränkung im Datensatz |
| `Literatur/59_Yang_1991_MIT-PhD_Radial-Inflow-Turbines-3D-Inverse-Design.pdf` | **Yang, Yi-Lung: „A Design Study of Radial Inflow Turbines in Three-Dimensional Flow", Ph.D. Thesis, MIT, Dept. of Aeronautics and Astronautics, 1991** (Betreuer **Choon S. Tan**), 195 S. **Die wichtigste Ersatzquelle.** Kapitel 3 enthält die vollständige Theorie: Grundgleichungen, **Clebsch-Ansatz**, Gleichungen des **umfangsgemittelten** und des **periodischen** Anteils, Schaufel-Randbedingung, Stromfunktion und Geschwindigkeitspotential, Anfangsbedingungen, **Kutta-Joukowski-Bedingung**, **Blockagekorrektur**. Kapitel 4 behandelt die **mean swirl schedule** (= Belastungsvorgabe r·c̄_θ), Kapitel 5 die Numerik, Kapitel 6 eine Parameterstudie über Belastungsverteilung, Stapelposition, Lean, Schaufelzahl, Austrittsdrall und Blockage. Zitiert Borges und Zangeneh (S. 29, 31, 61, 104). | MIT DSpace, Handle 1721.1/33811. Rechtevermerk: Ansicht und Download von dieser Quelle erlaubt, Weiterverbreitung nur mit Genehmigung — für den internen Projektgebrauch unproblematisch, **nicht** weiterverteilen. |

**Hinweis zur Nummerierung:** Der Block 5x war zum Zeitpunkt des Ablegens durch eine parallel
laufende Beschaffung bereits mit 50–52 und 54–56 belegt (Bovet, Daneshkah/Zangeneh, Wang,
Francis-99). Die drei Dateien liegen deshalb auf **57–59**.

**Nicht geladen, bewusst:** Kopien der Primärarbeiten auf ResearchGate, Academia.edu und in
CiteSeerX-Caches. Das sind keine Institutionsrepositorien und keine Verlagsfreigaben; der
Rechtsstatus ist ungeklärt.

---

## Geprüfte und ergebnislose Wege (damit sie nicht zweimal gegangen werden)

| Weg | Ergebnis |
|---|---|
| Unpaywall, OpenAlex `best_oa_location`, Semantic Scholar `openAccessPdf` | alle sechs DOIs `closed`, kein `oa_url` |
| UCL Discovery, Jahrgänge 1988–1991 (vollständige Browselisten) | kein Zangeneh-Eintrag; Volltextsuche per Skript durch Cloudflare gesperrt (403), OAI-PMH offen aber ohne Suchfunktion |
| MIT DSpace, Sammlung „Gas Turbine Laboratory Reports" (123 Datensätze, vollständig gelesen) | kein Report „Theory of Blade Design for Large Deflections" |
| Cambridge Apollo (`api.repository.cam.ac.uk/server/api`; der Dienst antwortet nur über den API-Host, `www.repository.cam.ac.uk/server/api` liefert 404, und neigt zu Timeouts — Wiederholung nötig) | **Zangenehs Dissertation gefunden** (Handle 1810/250944, unter dem Namen *Zangeneh-Kazemi*), aber ohne Volltext und mit Sperrvermerk, siehe Punkt 1. **Keine** Borges-Dissertation im Bestand: Abfragen nach „Borges thesis turbomachinery", „Borges, Joao" und Themenformulierungen liefern nur Fachfremdes. Auch kein Hawthorne-Blade-Design-Eintrag |
| Repositório da Universidade de Lisboa, scholar.tecnico.ulisboa.pt | keine Borges-Volltexte aus 1989/90 |
| NASA NTRS | Primärarbeiten nicht enthalten; gefunden: NASA-CR-192957 (geladen) sowie zwei Zitationssätze ohne PDF — Hawthorne & Tan, „Design of Turbomachinery Blading in Three-Dimensional Flow by the Circulation Method: A Progress Report", ICIDES-II, 1987 (NTRS 19930074230) und Yang/Tan/Hawthorne, ASME 92-GT-74 (NTRS 19930035327). Der ICIDES-II-Tagungsband liegt bei NTRS **nicht** als Volltext vor (nur vier Einzelsätze, davon einer mit PDF); der ICIDES-III-Band 1991 ist vollständig frei (NTRS 19920004710), enthält aber keinen Beitrag dieser Gruppe |
| CORE-API v3 (harvestet u. a. UCL Discovery) | kein Volltext zu den sechs Titeln, nur Crossref-/CiteSeerX-Zitationssätze |
| OpenAIRE-API | Datensätze vorhanden, `bestaccessright = UNKNOWN`, keine Instanz mit Volltext |
| BASE (`base-search.net`) | Bot-Sperre, nicht skriptbar |
| DTIC | nicht geprüft — die 1984er Arbeiten tragen keine erkennbare DoD-Reportnummer; die belegte Förderlinie ist NASA/Army (NAG3-772), und die läuft über NTRS |
| Wiley-Landing-Page zu 10.1002/fld.1650130505 | HTTP 402 Payment Required |
| ASME-Preisliste (`asmedigitalcollection.asme.org/DocumentLibrary/Pricing.pdf`) | HTTP 403, Einzelpreis **nicht verifiziert** |
| subito-Preisliste | Seite `subito-doc.de/preise` liefert 404; die im Netz auffindbaren Zahlen stammen aus 2002 und sind wertlos. **Aktuelle Preise nicht verifiziert** |

---

## Empfohlenes Vorgehen

1. **Eine einzige subito-/Fernleihbestellung an die TIB Hannover** deckt vier der sechs
   Arbeiten ab, weil sie paarweise im selben Heft stehen:
   - `ZO 4532` → J. Turbomach. **112(3)**, S. 346–361 → Borges Teil I **und** Teil II
   - `ZS 4835/A` → J. Eng. Gas Turbines Power **106(2)**, S. 346–365 → Hawthorne Teil I **und**
     Tan Teil II
   - `ZO 858` → IJNMF **13(5)**, S. 599–624 → Zangeneh 1991
   Das ist derselbe Weg wie bei Czibere 1964 und den VDI-Forschungsheften (siehe
   `Literatur/README.md`). Kostenrahmen vor der Bestellung im aktuellen subito-Tarif prüfen;
   für eine gewerbliche Bestelladresse (dive turbine GmbH) fällt die höhere Nutzergruppe mit
   Urheberrechtsabgabe an — das bleibt in aller Regel deutlich unter dem Verlagseinzelpreis.
2. **90-GT-198** ist der einzige Titel ohne gesicherten Bibliotheksweg: vorab bei der TIB
   klären, ob die ASME-GT-Papiersammlung `Z 457` den Jahrgang 1990 abdeckt. Sonst
   ASME-Einzelkauf.
3. **Bis die Originale da sind** kann inhaltlich mit `59_Yang_1991_MIT-PhD` weitergearbeitet
   werden: die Herleitung dort ist vollständig, aus der Quellgruppe und frei. Zusammen mit
   Leguizamón & Avellan 2020 (bereits vorhanden, CC BY) ergibt das eine belastbare
   Doppelbasis, um die von den Autoren gemeldeten Inkonsistenzen zwischen Borges und Zangeneh
   nachzuvollziehen — sobald Borges Teil I vorliegt.

---

## BibTeX (verifiziert; nicht in `references.bib` eingetragen — Zusammenführung durch den Nutzer)

```bibtex
% ---------------------------------------------------------------------------
% Kernliteratur 3D-Inversdesign -- alle Angaben ueber Crossref und OpenAlex
% verifiziert (13.08.2026). Alle sechs Arbeiten kostenpflichtig, kein OA.
% ---------------------------------------------------------------------------

@article{Zangeneh1991,
  author  = {Zangeneh, Mehrdad},
  title   = {A Compressible Three-Dimensional Design Method for Radial and Mixed Flow
             Turbomachinery Blades},
  journal = {International Journal for Numerical Methods in Fluids},
  volume  = {13},
  number  = {5},
  pages   = {599--624},
  year    = {1991},
  month   = sep,
  issn    = {0271-2091},
  doi     = {10.1002/fld.1650130505},
  note    = {Kostenpflichtig (Wiley), kein OA. TIB Hannover DE-89, Sign. ZO 858}
}

@inproceedings{ZangenehHawthorne1990,
  author       = {Zangeneh, Mehrdad and Hawthorne, William R.},
  title        = {A Fully Compressible Three Dimensional Inverse Design Method Applicable to
                  Radial and Mixed Flow Turbomachines},
  booktitle    = {ASME 1990 International Gas Turbine and Aeroengine Congress and Exposition,
                  Volume 1: Turbomachinery},
  eventdate    = {1990-06-11/1990-06-14},
  venue        = {Brussels, Belgium},
  pages        = {V001T01A059},
  number       = {90-GT-198},
  publisher    = {American Society of Mechanical Engineers},
  year         = {1990},
  doi          = {10.1115/90-GT-198},
  note         = {Crossref fuehrt den zweiten Autor faelschlich als ``Hawthrone''.
                  Kostenpflichtig, kein OA}
}

@article{Hawthorne1984PartI,
  author  = {Hawthorne, William R. and Wang, C. and Tan, Choon S. and McCune, James E.},
  title   = {Theory of Blade Design for Large Deflections: Part {I}---Two-Dimensional Cascade},
  journal = {Journal of Engineering for Gas Turbines and Power},
  volume  = {106},
  number  = {2},
  pages   = {346--353},
  year    = {1984},
  month   = apr,
  issn    = {0742-4795},
  doi     = {10.1115/1.3239571},
  note    = {Kostenpflichtig (ASME), kein OA. TIB Hannover DE-89, Sign. ZS 4835/A}
}

@article{Tan1984PartII,
  author  = {Tan, Choon S. and Hawthorne, William R. and McCune, James E. and Wang, C.},
  title   = {Theory of Blade Design for Large Deflections: Part {II}---Annular Cascades},
  journal = {Journal of Engineering for Gas Turbines and Power},
  volume  = {106},
  number  = {2},
  pages   = {354--365},
  year    = {1984},
  month   = apr,
  issn    = {0742-4795},
  doi     = {10.1115/1.3239572},
  note    = {Abweichende Autorenreihenfolge gegenueber Teil I ist korrekt.
             Kostenpflichtig (ASME), kein OA}
}

@article{Borges1990PartI,
  author  = {Borges, Jo{\~a}o Eduardo},
  title   = {A Three-Dimensional Inverse Method for Turbomachinery: Part {I}---Theory},
  journal = {Journal of Turbomachinery},
  volume  = {112},
  number  = {3},
  pages   = {346--354},
  year    = {1990},
  month   = jul,
  issn    = {0889-504X},
  doi     = {10.1115/1.2927666},
  note    = {Titel ohne ``design'' -- die verbreitete Form ``inverse design method''
             (u.a. bei Leguizamon \& Avellan 2020) weicht vom Verlagstitel ab.
             Kostenpflichtig (ASME), kein OA. TIB Hannover DE-89, Sign. ZO 4532}
}

@article{Borges1990PartII,
  author  = {Borges, Jo{\~a}o Eduardo},
  title   = {A Three-Dimensional Inverse Method for Turbomachinery: Part
             {II}---Experimental Verification},
  journal = {Journal of Turbomachinery},
  volume  = {112},
  number  = {3},
  pages   = {355--361},
  year    = {1990},
  month   = jul,
  issn    = {0889-504X},
  doi     = {10.1115/1.2927667},
  note    = {Kostenpflichtig (ASME), kein OA}
}

% --- Konferenz-Erstfassungen der Borges-Arbeiten (Titel mit ``in'' statt ``for'') ---

@inproceedings{Borges1989GT136,
  author    = {Borges, Jo{\~a}o Eduardo},
  title     = {A Three Dimensional Inverse Method in Turbomachinery: Part {I} --- Theory},
  booktitle = {ASME 1989 International Gas Turbine and Aeroengine Congress and Exposition,
               Volume 1: Turbomachinery},
  eventdate = {1989-06-04/1989-06-08},
  venue     = {Toronto, Ontario, Canada},
  number    = {89-GT-136},
  publisher = {American Society of Mechanical Engineers},
  year      = {1989},
  doi       = {10.1115/89-gt-136}
}

@inproceedings{Borges1989GT137,
  author    = {Borges, Jo{\~a}o Eduardo},
  title     = {A Three Dimensional Inverse Method in Turbomachinery: Part {II} ---
               Experimental Verification},
  booktitle = {ASME 1989 International Gas Turbine and Aeroengine Congress and Exposition,
               Volume 1: Turbomachinery},
  eventdate = {1989-06-04/1989-06-08},
  venue     = {Toronto, Ontario, Canada},
  number    = {89-GT-137},
  publisher = {American Society of Mechanical Engineers},
  year      = {1989},
  doi       = {10.1115/89-gt-137}
}

% --- Dissertation hinter Zangeneh 1991: katalogisiert, aber gesperrt ---

@phdthesis{ZangenehKazemi1989,
  author  = {Zangeneh-Kazemi, Mehrdad},
  title   = {Three-Dimensional Design of Radial-Inflow Turbines},
  school  = {University of Cambridge, Department of Engineering},
  address = {Cambridge, UK},
  year    = {1989},
  month   = feb,
  type    = {Ph.{D}. thesis},
  url     = {https://www.repository.cam.ac.uk/handle/1810/250944},
  note    = {Kennung PhD.15514. Kein Volltext im Repositorium (Sperrvermerk
             thesis\_access\_historical\_dcu, All Rights Reserved). Kopie nur ueber
             Cambridge University Library Imaging Services und ausdruecklich nur fuer
             ``private study and non-commercial research''. Fruehe Arbeiten Zangenehs
             erscheinen unter dem Namen Zangeneh-Kazemi}
}

% ---------------------------------------------------------------------------
% Frei zugaengliche Ersatz- und Stuetzquellen (geladen, Block 57--59)
% ---------------------------------------------------------------------------

@techreport{TanHawthorne1993NASA,
  author      = {Tan, Choon S. and Hawthorne, William R.},
  title       = {Three-Dimensional Flow in Radial Turbomachinery and Its Impact on Design},
  institution = {Massachusetts Institute of Technology, Gas Turbine Laboratory},
  type        = {Final Report on Grant NAG3-772, NASA Contractor Report},
  number      = {NASA-CR-192957},
  address     = {Cambridge, MA},
  year        = {1993},
  month       = may,
  pages       = {15},
  url         = {https://ntrs.nasa.gov/citations/19930016479},
  note        = {Frei ueber NASA NTRS. Datei
                 Literatur/57_TanHawthorne_1993_NASA-CR-192957_3D-Flow-Radial-Turbomachinery.pdf}
}

@techreport{Dang1983GTL173,
  author      = {Dang, Thong Quoc and McCune, James E.},
  title       = {A Two-Dimensional Design Method for Highly-Loaded Blades in Turbomachines},
  institution = {Massachusetts Institute of Technology, Gas Turbine \& Plasma Dynamics
                 Laboratory},
  type        = {GT \& PDL Report},
  number      = {173},
  address     = {Cambridge, MA},
  year        = {1983},
  month       = apr,
  pages       = {126},
  url         = {https://hdl.handle.net/1721.1/104697},
  note        = {Zugleich M.S. thesis, MIT Dept. of Aeronautics and Astronautics, 1983.
                 Frei ueber MIT DSpace. Datei
                 Literatur/58_Dang_1983_MIT-GTL-173_2D-Design-Method-Highly-Loaded-Blades.pdf}
}

@phdthesis{Yang1991MIT,
  author  = {Yang, Yi-Lung},
  title   = {A Design Study of Radial Inflow Turbines in Three-Dimensional Flow},
  school  = {Massachusetts Institute of Technology, Department of Aeronautics and
             Astronautics},
  address = {Cambridge, MA},
  year    = {1991},
  pages   = {195},
  url     = {https://hdl.handle.net/1721.1/33811},
  note    = {Betreuer Choon S. Tan. Enthaelt die vollstaendige Herleitung des Verfahrens
             (Clebsch-Ansatz, mittlerer und periodischer Anteil, Kutta-Bedingung,
             Blockage) sowie eine Parameterstudie zur Belastungsverteilung.
             Frei ueber MIT DSpace, Weiterverbreitung nicht gestattet. Datei
             Literatur/59_Yang_1991_MIT-PhD_Radial-Inflow-Turbines-3D-Inverse-Design.pdf}
}
```

## Ausdrücklich nicht verifiziert

- **Einzelpreise** bei ASME und Wiley sowie die **aktuellen subito-Tarife** — alle drei Seiten
  blockieren automatisierte Abfragen bzw. liefern 404. Vor der Bestellung selbst nachsehen.
- **TIB-Bestand der ASME-GT-Papiere für den Jahrgang 1990** (`Z 457(90-GT-…)`) — für die
  Jahrgänge 1997–2001 katalogseitig belegt, für 1990 kein Katalogsatz gefunden.
- **Ob Borges überhaupt in Cambridge promoviert hat** — in Apollo ist keine Dissertation von
  ihm nachgewiesen. Seine Institutszugehörigkeit 1989/90 (Instituto Superior Técnico, Lissabon)
  ist dagegen über die ASME-Angaben belegt.
- **Das Jahr der Zangeneh-Dissertation**: Sekundärquellen nennen 1988, der Apollo-Datensatz
  führt `dc.date.issued = 1989-02-21` (Einreichungs-/Verleihungsdatum). Im BibTeX-Eintrag
  unten steht 1989 nach Katalogangabe.
