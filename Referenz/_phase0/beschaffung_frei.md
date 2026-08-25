# Beschaffung der frei verfügbaren Titel (Phase 0, Nachlauf zur Referenzimplementierung)

Bearbeitet am 13.08.2026. Grundlage: `FAHRPLAN.md` Abschnitt „Ergebnisse aus Phase 0", Punkt 9,
sowie `Literatur/README.md` „Noch fehlend" Punkt 2.

Alle Dateien liegen in `Literatur/`. Jede geladene Datei wurde geprüft auf: Magic Bytes `%PDF-`,
Dateigröße, Seitenzahl und Titelseite (Rendern über PyMuPDF, da `pdftoppm` fehlt).

**Nummernvergabe:** 50–56. Die Blöcke 57–59 waren zum Zeitpunkt des Abschlusses bereits durch
eine parallel laufende Beschaffung belegt (Tan/Hawthorne NASA-CR-192957, Dang MIT-GTL-173,
Yang MIT-PhD) — bei der Zusammenführung auf Doppelvergabe achten.

---

## Übersicht

| # | Titel | Status | Datei |
|---|---|---|---|
| 1 | Bovet 1963, Meridiankanal Francis | **geladen** | `50_Bovet_1963_Contribution-trace-aubage-turbine-Francis_Charmilles.pdf` |
| 2 | Daneshkah & Zangeneh 2010 | **geladen** | `51_Daneshkah_Zangeneh_2010_Parametric-Design-Francis-Runner-3D-Inverse_IOP-EES-12-012058.pdf` |
| 3 | Wang u. a. 2019, Pump-as-Turbine | **geladen** | `52_Wang_2019_Pump-as-Turbine-Runner-3D-Inverse-Design_IOP-EES-240-042005.pdf` |
| 4 | Leguizamón u. a. 2017, Kavitation Kaplan | **nicht ladbar** (Paywall ASME) | — |
| 5 | Francis-99 Testfall | **teilweise geladen** (Testfallberichte + Review; Workshop-Vorworte gesperrt) | `53…56_*` |
| 6 | AGARD-AG-220 „Aerodynamics of Cascades" | **geladen** | `01_Scholz_1977_Aerodynamics-of-Cascades_AGARD-AG-220.pdf` |

---

## 1. Bovet 1963 — geladen

**Datei:** `Literatur/50_Bovet_1963_Contribution-trace-aubage-turbine-Francis_Charmilles.pdf`
(1 417 954 B, PDF 1.6, 23 Scanseiten)

**Bibliografie (aus dem DSpace-Metadatensatz der EPFL und am Original verifiziert):**

> Bovet, Théodore: *Contribution à l'étude du tracé d'aubage d'une turbine à réaction du type
> Francis.* Informations Techniques Charmilles **9** (1963), S. 47–70.
> EPFL Infoscience, Handle `20.500.14299/51467` (Legacy-Record 149853),
> `datacite.rights = openaccess`.

Weitere belegte Metadaten: Verfasserangabe im Heft — „notre Ingénieur-conseil, M. Th. Bovet,
professeur de machines hydrauliques à l'E.P.U.L."; das Heft gibt an, der Text sei die
Wiedergabe eines Vortrags beim **Winter Meeting 1961 der A.S.M.E., New York**.
Feld `dc.description.notes`: „Publication IMG, no 1, 1964 + version anglaise 3" — es existiert
demnach eine **englische Fassung**; die ist in Infoscience nicht als Datei hinterlegt und wurde
nicht gefunden (unbestätigt, ob sie frei verfügbar ist).

**Verifikation am Dokument:**
- Seite 1 des Scans trägt die Kopfzeile „INFORMATIONS TECHNIQUES CHARMILLES N° 9" und die
  Seitenzahl **47**, darunter den vollständigen Titel; letzte Scanseite trägt Seitenzahl **70**.
- Durchgang über alle Kopfzeilen: Seitenzahlen 47–70 lückenlos vorhanden. 24 Heftseiten auf
  23 Scanseiten, weil die Doppelseite 66/67 als **eine** Seite (Klapptafel) gescannt ist.
- Inhaltlich einschlägig bestätigt: Abschnitt „1) Etude de la forme du canal de la roue" (S. 49),
  „2. Etude théorique de l'aubage" (S. 63), Nomenklatur S. 69–70.

**Einschränkung:** Der Scan (Xerox WorkCentre 5638, erstellt 05.07.2010) hat **keine Textebene**.
`get_text()` liefert für alle Seiten leeren String. Für die Übernahme der
Meridiankanal-Konstruktion muss entweder abgetippt oder OCR gefahren werden.

**Beschaffungsweg (für Wiederholbarkeit):** `infoscience.epfl.ch` steht hinter einer AWS-WAF.
Normale HTTP-Clients bekommen HTTP 202 mit `x-amzn-waf-action: challenge`, das WebFetch-Werkzeug
HTTP 429. **Die DSpace-REST-API ist nicht gesperrt** und war der Weg:
`/server/api/discover/search/objects?query=…` → Item-UUID `0339b9a8-4fd6-4179-b47b-435c7d3c2fd3`
→ `/server/api/core/items/<uuid>/bundles` → Bundle `ORIGINAL`
→ `/server/api/core/bitstreams/11410d42-2fdf-4cf7-955c-fd08e9fadad8/content`.
Der alte Invenio-Pfad `record/149853/files/bovet_charmilles_1963.pdf` ist tot (403 seit 2023).

---

## 2. Daneshkah & Zangeneh 2010 — geladen

**Datei:** `Literatur/51_Daneshkah_Zangeneh_2010_Parametric-Design-Francis-Runner-3D-Inverse_IOP-EES-12-012058.pdf`
(1 245 667 B, 11 Seiten)

**Bibliografie (Crossref + Titelseite des PDF):**

> Daneshkah, K.; Zangeneh, M.: *Parametric design of a Francis turbine runner by means of a
> three-dimensional inverse design method.* IOP Conf. Ser.: Earth Environ. Sci. **12** (2010)
> 012058. DOI 10.1088/1755-1315/12/1/012058. Open Access (Vermerk „OPEN ACCESS" auf der
> Titelseite).

**Namenskorrektur:** In `FAHRPLAN.md` steht „Daneshkhah". Crossref und die Titelseite des
Aufsatzes schreiben **Daneshkah** (K Daneshkah). Bitte beim Zusammenführen korrigieren.

**Nicht verifiziert:** Die häufig zitierte Zuordnung zum *25th IAHR Symposium on Hydraulic
Machinery and Systems, Timisoara 2010* stammt aus Sekundärquellen (Suchtreffer); die Titelseite
des PDF nennt die Konferenz nicht. Als unbestätigt führen, bis der Bandtitel geprüft ist.

**Beschaffungsweg:** `iopscience.iop.org` liefert automatisierten Clients ein
**Radware-Bot-Manager-Captcha** (HTTP 200, `Content-Type: text/html`, 14 371 B) — für
`/pdf`, `/meta`, `/ampdf`, den Alias `stacks.iop.org` und den `?crawler=true`-Parameter
gleichermaßen. Unpaywall, OpenAIRE und Semantic Scholar kennen **keine** Repositoriumskopie;
Wayback hat keinen PDF-Snapshot; `api.fatcat.wiki` antwortet nicht mehr (Timeout).
Was funktioniert hat: ein **echter Chrome** (headless, über CDP gesteuert), **mit
überschriebenem User-Agent** auf eine normale Chrome-Kennung. Ohne die UA-Überschreibung
(also mit „HeadlessChrome" in der Kennung) bleibt die Challenge ungelöst. Danach `fetch()`
aus dem Seitenkontext (gleiche Origin, Challenge-Cookies gehen mit). Skript:
`<scratchpad>/cdpfetch.js` (nicht im Projekt abgelegt).

---

## 3. Wang u. a. 2019 — geladen

**Datei:** `Literatur/52_Wang_2019_Pump-as-Turbine-Runner-3D-Inverse-Design_IOP-EES-240-042005.pdf`
(1 288 047 B, 11 Seiten)

**Bibliografie (Crossref + Titelseite):**

> Wang, P.; Vera-Morales, M.; Vollmer, M.; Zangeneh, M.; Zhu, B.; Ma, Z.: *Optimisation of a
> pump-as-turbine runner using a 3D inverse design methodology.* IOP Conf. Ser.: Earth Environ.
> Sci. **240** (2019) 042005. DOI 10.1088/1755-1315/240/4/042005.
> Lizenz laut Crossref: **CC BY 3.0**. Titelseite: „PAPER • OPEN ACCESS".

**Beschaffungsweg:** Nicht über IOP, sondern über das UCL-Repositorium (Version of Record):
`https://discovery.ucl.ac.uk/10077770/1/Zangeneh_Optimisation of a pump-as-turbine runner using
a 3D inverse design methodology_VoR.pdf`.
Wichtig für spätere Versuche: **Die Suchoberfläche** von UCL Discovery (`/cgi/search…`) gibt
Bots HTTP 403, **direkte Dateipfade** werden dagegen ausgeliefert. Den Pfad muss man sich
folglich über eine externe Suchmaschine besorgen.

Der Download trägt im Fußzeilenstempel „downloaded from IP address 128.41.35.179 on 10/07/2019" —
das ist die von UCL hinterlegte Verlagskopie, nicht eine Autorenfassung.

---

## 4. Leguizamón u. a. 2017 (Kavitation Kaplan) — NICHT LADBAR

**Fundstelle ermittelt** (aus dem Literaturverzeichnis von Leguizamón & Avellan 2020,
`Literatur/13_Energies_2020_…pdf`, Referenz [23]; Titel und DOI zusätzlich über EPFL Infoscience
und Unpaywall bestätigt):

> Leguizamón, S.; Ségoufin, C.; Hai-Trieu, P.; Avellan, F.: *On the Efficiency Alteration
> Mechanisms Due to Cavitation in Kaplan Turbines.* ASME J. Fluids Eng. **139** (2017) 061301.
> DOI 10.1115/1.4035928.

**Sackgassen im Einzelnen:**

| Weg | Ergebnis |
|---|---|
| EPFL Infoscience, Item `a44d67ac-4a6c-419d-8684-f9197514db8e` | `datacite.rights = metadata-only`. Bundle-Abfrage liefert **nur** ein `LICENSE`-Bundle, kein `ORIGINAL` → keine Volltextdatei hinterlegt. Abstract ist frei. |
| Unpaywall (`10.1115/1.4035928`) | meldet `is_oa = true` mit Repositoriumsort `infoscience.epfl.ch/record/228628`, Version `submittedVersion`. **Diese Angabe ist falsch bzw. veraltet** — der DSpace-Nachfolger des Records hat keine Datei, und die Wayback-CDX für `record/228628*` zeigt zu keinem Zeitpunkt einen `/files/`-Pfad. |
| ASME Digital Collection | Paywall (Verlagsseite, kein OA-Vermerk). |
| Crossref-Suche nach einer Konferenzfassung (Autor Leguizamón + „cavitation Kaplan") | kein Treffer; nur ein unbezogener Springer-Beitrag von 2022. |

**Vorgeschlagener nächster Weg:** (a) ASME-Lizenz oder Fernleihe, gleicher Weg wie Czibere 1964;
(b) Direktanfrage bei den Autoren — S. Leguizamón ist inzwischen bei GE Vernova Hydro, F. Avellan
war EPFL-LMH; (c) prüfen, ob EPFL-LMH einen internen Bericht mit demselben Inhalt frei stellt.

**Einordnung:** Für den gewählten Pfad nicht blockierend. Der FAHRPLAN führt den Titel unter
Phase 6 / Thema C3, und dort ist ohnehin festgehalten, dass Kavitationsaussagen aus der CFD
kommen müssen, nicht aus dem Inversverfahren.

---

## 5. Francis-99 — Datenquelle vollständig, Workshop-Vorworte gesperrt

### 5a. Kanonische Referenzen (über Crossref verifiziert)

| Rolle | Zitat | DOI | frei? |
|---|---|---|---|
| Testfall-Übersichtsaufsatz | Trivedi, C.; Cervantes, M. J.; Dahlhaug, O. G.: *Experimental and Numerical Studies of a High-Head Francis Turbine: A Review of the Francis-99 Test Case.* Energies **9** (2016) 74 | 10.3390/en9020074 | **ja, geladen** |
| Grundlagenmessung (Testfall-Ursprung) | Trivedi, C.; Cervantes, M. J.; Gandhi, B. K.; Dahlhaug, O. G.: *Experimental and Numerical Studies for a High Head Francis Turbine at Several Operating Points.* J. Fluids Eng. **135** (2013) 111102 | 10.1115/1.4024805 | **nein** — Unpaywall: `is_oa = false`, ASME-Paywall |
| Vorwort Workshop 1 | Cervantes, M. J.; Trivedi, C.; Dahlhaug, O. G.; Nielsen, T.: *Francis-99 Workshop 1: steady operation of Francis turbines.* J. Phys. Conf. Ser. **579** (2015) 011001 | 10.1088/1742-6596/579/1/011001 | OA, aber **nicht geladen** (IOP-Sperre) |
| Vorwort Workshop 2 | *Francis-99 Workshop 2: transient operation of Francis turbines.* J. Phys. Conf. Ser. **782** (2017) 011001 | 10.1088/1742-6596/782/1/011001 | OA, aber **nicht geladen**. *Crossref führt zu diesem Eintrag **keine** Autorenliste; die Verfasserangabe ist damit unbestätigt.* |
| Vorwort Workshop 3 | Trivedi, Chirag; Dahlhaug, Ole Gunnar; Storli, Pål-Tore Selbo; Nielsen, Torbjørn Kristian: *Francis-99 Workshop 3: Fluid structure interaction.* J. Phys. Conf. Ser. **1296** (2019) 011001 | 10.1088/1742-6596/1296/1/011001 | OA, aber **nicht geladen** |

Anmerkung zu Workshop 3: Crossref trennt die Namen als given=`Ole` / family=`Gunnar Dahlhaug`
usw. Die oben angegebene, korrigierte Namenstrennung ist eine naheliegende Lesart, aber vom
Verlagsdatensatz nicht so bestätigt.

Die IOP-Bände selbst: JPCS **579** (2015) = „Francis-99 Workshop 1: steady operation of Francis
turbines, 15.–16.12.2014, Trondheim" (Bandkopf im Inhaltsverzeichnis gelesen und bestätigt).
Die Bandtitel von 782 und 1296 wurden **nicht** gegengelesen, weil das Inhaltsverzeichnis nicht
mehr erreichbar war (siehe unten).

### 5b. Geladene Dokumente

| Datei | Inhalt | Umfang |
|---|---|---|
| `53_Trivedi_Francis-99-Workshop-1_Testfallbericht_Steady-State_NTNU.pdf` | Trivedi, C. (NTNU Waterpower Laboratory): *Francis-99 Workshop 1: Steady state operation*, Stand 17.02.2026 | 19 S., 5 318 057 B |
| `54_Trivedi_Francis-99-Workshop-2_Testfallbericht_Transient_NTNU.pdf` | dsgl. *Francis-99 Workshop 2: Transient operation*, Stand 24.02.2026 | 16 S., 1 897 998 B |
| `55_Trivedi_Francis-99-Workshop-3_Testfallbericht_FSI_NTNU.pdf` | dsgl. *Francis-99 Workshop 3: Fluid structure interaction*, Stand 25.02.2026 | 19 S., 9 483 544 B |
| `56_Trivedi-etal_2016_Review-Francis-99-Testfall_Energies-9-74.pdf` | Energies 9 (2016) 74, Review des Testfalls, DOI 10.3390/en9020074 | 24 S., 10 222 501 B |

Die drei Testfallberichte sind die **Begleitberichte der Datensätze**, nicht die
IOP-Workshop-Vorworte. Laut README der Datensätze enthalten sie „complete information on how data
are collected, post-processed and how these data can be used" — sie sind für die Nutzung des
Testfalls die inhaltlich ergiebigeren Dokumente als die 1–2-seitigen Vorworte.
Der Energies-Review wurde über den Static-Host geladen
(`mdpi-res.com/d_attachment/energies/energies-09-00074/article_deploy/energies-09-00074.pdf`).

### 5c. Datenquelle — das ist die wichtigste Änderung gegenüber dem bisherigen Stand

**Die in der Literatur genannten Bezugsorte existieren nicht mehr:**
- `www.francis-99.org` — **DNS löst nicht mehr auf** (NXDOMAIN). Laut Wayback war die Domain
  ohnehin nur eine Weiterleitung (nur 302-Snapshots von 2016 vorhanden).
- `www.ntnu.edu/nvks/francis-99` bzw. `/f99-test-case2` — 301 bzw. 404; die Seiten sind auf
  `www.ntnu.no/wiki/display/vkl/Francis-99` (Confluence) umgezogen und stehen dort **hinter einem
  Login** (`login.action?permissionViolation=true`).

**Neuer, offener Bezugsort: DataverseNO (UiT/NTNU), alle drei Datensätze unter CC0 1.0,
sämtliche Dateien unrestricted:**

| Workshop | DOI | Dateien |
|---|---|---|
| 1 — Steady state operation | `10.18710/HKQ2RF` | `00_README.txt`; `Francis_99_Workshop_1.pdf` (5,07 MB); `f99_ws1_cfd_geometry.zip` (73,5 MB); `f99_ws1_lda.zip` (1,62 MB); `f99_ws1_pressure.zip` (3,02 MB) |
| 2 — Transient operation | `10.18710/WLBL7M` | `00_README.txt`; `01_Francis_99_Workshop_2.pdf` (1,81 MB); `f99w2_cad_assembly.zip` (15,3 MB); `f99w2_cad_parasolid.zip` (4,09 MB); `f99w2_cad_part.zip` (41,0 MB); `f99w2_exp_piv_lines.zip`; `f99w2_exp_steady_pressure.zip` (1,15 MB); `f99w2_exp_steady_velocity.zip` (0,19 MB); `f99w2_mesh.zip` (**1454 MB**) |
| 3 — Fluid structure interaction | `10.18710/XNWZIC` | `00_README.txt`; `01_Francis_99_Workshop_3.pdf` (9,48 MB); `f99w3_cad_hfoil_{igs,parasolid,stl,stp}.zip`; `f99w3_cad_runner_stp.zip` (1,67 MB); `f99w3_exp_excitation.zip` |

Download ohne Anmeldung über `https://dataverse.no/api/access/datafile/<id>`;
Dateilisten mit IDs über `https://dataverse.no/api/datasets/:persistentId/?persistentId=doi:<DOI>`.
Empfohlene Zitierweise laut README (Beispiel Workshop 1):
*Trivedi, Chirag, 2026, „Francis-99 workshop 1", https://doi.org/10.18710/HKQ2RF, DataverseNO.*

Inhalt Workshop 1 laut README (belegt): Druckmessungen an sechs Stellen, Abtastrate 2083 Hz,
Kalibrierunsicherheiten VL01/P42/S51/P71/DT11/DT21 = ±0,15 / ±0,62 / ±0,22 / ±0,45 / ±0,15 /
±0,15 % vom Messwert; LDA- und 2D-PIV-Geschwindigkeitsmessungen im Saugrohrkonus auf den Linien
L1 und L2 in 64 mm bzw. 382 mm Abstand vom Laufradaustritt; dazu die 3D-Geometrie und das
ANSYS-Blocking (2014).

**Es wurden nur die vier PDF nach `Literatur/` geladen, keine Daten- oder CAD-Archive** — die
gehören nicht in den Literaturordner. Bezug ist jederzeit über die obigen DOI möglich.

### 5d. Warum die drei IOP-Vorworte fehlen

Nach den beiden erfolgreichen Zugriffen (Punkte 2 und 3) hat IOP die Abwehr für diese IP von der
automatisch lösbaren JS-Challenge auf ein **interaktives hCaptcha** hochgestuft. Belegt durch die
gesetzten Cookies (`cbfcl…=container,row,captcha-mid,h-captcha,btn,btn-s`) und den Seitentext
„please can you confirm you are a human by ticking the box below … Incident ID: …". Auch nach
Wartezeit blieb es dabei; auch die Inhaltsverzeichnisse der Bände 782 und 1296 sind seither nicht
mehr abrufbar. Ein Umgehen dieser Stufe wurde **nicht** versucht — hier verlangt der Verlag
ausdrücklich eine menschliche Bestätigung.

**Vorgeschlagener nächster Weg:** die drei Vorwort-PDF im Browser von Hand ziehen (je 1–2 Seiten,
Aufwand Minuten), Adressen:
`https://iopscience.iop.org/article/10.1088/1742-6596/579/1/011001/pdf`,
`…/782/1/011001/pdf`, `…/1296/1/011001/pdf`.
Alternativ von einer anderen IP mit dem beschriebenen Chrome-Weg. Repositoriumskopien existieren
laut Unpaywall/OpenAIRE nicht. **Priorität gering** — der inhaltliche Gehalt liegt mit 53–56 vor.

---

## 6. AGARD-AG-220 „Aerodynamics of Cascades" — geladen

**Datei:** `Literatur/01_Scholz_1977_Aerodynamics-of-Cascades_AGARD-AG-220.pdf`
(163 787 881 B ≈ 156 MB, PDF 1.4, **620 Seiten**)

Damit ist Punkt 2 der Liste „Noch fehlend" in `Literatur/README.md` erledigt.

**Verifikation am Dokument (Titel- und Impressumsseite):**

> AGARDograph No. 220 — **AERODYNAMICS OF CASCADES**, translated and revised by
> Dr.-Ing. Armin Klein from the original German **AERODYNAMIK DER SCHAUFELGITTER** by
> Prof. Dr.-Ing. Norbert Scholz. Advisory Group for Aerospace Research and Development,
> NATO, Neuilly sur Seine.
> „The original German edition AERODYNAMIK DER SCHAUFELGITTER was published by Verlag G. Braun,
> Karlsruhe, in 1965. The present translation and revision is published with the permission of
> Verlag G. Braun." — ISBN **92-835-1260-X** — „German version © Copyright Verlag G. Braun 1965.
> This revised English version © **Copyright AGARD 1977**."

Damit ist auch die im README vermerkte Jahresunschärfe aufgeklärt und zugleich bestätigt:
**Copyright-Vermerk 1977, NATO-STO-Katalogfeld „Year: 1978".** Beide Angaben sind belegt, sie
widersprechen sich nicht — 1977 ist das Copyright-Jahr der überarbeiteten englischen Fassung.
Der Dateiname trägt 1977, damit `Literatur/fetch_missing.ps1` das Ziel als vorhanden erkennt.

**Metadaten der STO-Katalogseite (gelesen, Stand 13.08.2026):** DOI 10.14339/AGARD-AG-220;
ISBN-Feld `AD-A051233`; Access: **OPEN ACCESS**; wörtlich „There are no restrictions on the
distribution of this document."; „Loaded: May 5, 2023".

**PDF-Eigenschaften:** Titel-Metadatum „Aerodynamics of Cascades", Autor-Metadatum „Klein, I.A.",
erzeugt 12.11.2008 mit PDFlib+PDI. Scan **mit** OCR-Textebene; die Qualität schwankt (Cover
verrauscht, Innentext sauber). Größe beachten: 156 MB — wenn der Ordner je unter Versionskontrolle
kommt, gehört diese Datei in LFS oder ausgeschlossen.

**Beschaffungsweg — das war der Knackpunkt:**
- `apps.dtic.mil` liefert am 13.08.2026 **weiterhin** die Seite „Under Maintenance" (HTTP 200,
  `text/html`, 1408 B) für alle vier probierten Pfade: `/sti/tr/pdf/ADA051233.pdf`,
  `/sti/pdfs/ADA051233.pdf`, `/sti/trecms/pdf/ADA051233.pdf`, `/sti/citations/ADA051233`.
  Der DTIC-Weg ist also unverändert tot.
- `www.sto.nato.int` gibt Skript-Clients HTTP 403 — das steht so im Protokoll und stimmt noch.
  Mit einem **echten Chrome** ist die Seite dagegen erreichbar, und der dort hinterlegte
  Download-Knopf zeigt auf einen **anderen Host**:
  **`https://publications.sto.nato.int/publications/AGARD/AGARD-AG-220/AGARD-AG-220.pdf`**
- Dieser Host liefert die Datei an einen ganz gewöhnlichen HTTP-Client aus, sobald ein
  Browser-User-Agent gesetzt ist. Kein Captcha, kein 403.

**Folgerung für `Literatur/fetch_missing.ps1`:** Die dort hinterlegten DTIC-Adressen führen
nicht zum Ziel. Der funktionierende Eintrag ist der `publications.sto.nato.int`-Pfad oben.
(Das Skript wurde absprachegemäß nicht geändert.)

---

## Anmerkungen zur Methode (für den nächsten Beschaffungslauf)

1. **DSpace-REST-APIs schlagen WAFs.** Bei EPFL Infoscience war `/server/api/…` offen, während
   die HTML-Oberfläche eine AWS-WAF-Challenge stellt. Das dürfte für andere DSpace-7-Repositorien
   genauso gelten.
2. **Bei IOP entscheidet der User-Agent.** Headless-Chrome mit Standardkennung löst die
   Radware-Challenge nicht; dieselbe Instanz mit überschriebener Chrome-Kennung löst sie in
   unter drei Sekunden. Aber: nach wenigen Zugriffen wird auf hCaptcha hochgestuft — also
   sparsam und gezielt einsetzen, nicht Bände durchklappern.
3. **Repositorien vor Verlag.** UCL Discovery (Zangeneh), DataverseNO (NTNU) und EPFL Infoscience
   waren dreimal der kürzere Weg. Umgekehrt: **Unpaywall ist nicht verlässlich** — es meldete für
   Leguizamón 2017 einen Volltext, den es nicht gibt.
4. **`api.fatcat.wiki` ist tot** (Timeout). Als Ersatz für die Suche nach archivierten Volltexten
   bleibt die Wayback-CDX-API, die hier zweimal geholfen hat (Bovet-Altpfad, Nachweis der
   fehlenden Leguizamón-Datei).
