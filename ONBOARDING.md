# Onboarding und Bestandsanalyse

Verifiziert am **16.08.2026** auf Windows mit Python 3.14.3. Dieses Dokument ist
der operative Einstieg in den Ordner. Es konsolidiert den Quellcode, die älteren
Statusdokumente und das neuere CFD-Ergebnis.

## 1. Das Projekt in zwei Minuten

Das Projekt implementiert ein **dreidimensionales inverses Entwurfsverfahren für
Wasserturbinen-Laufschaufeln vom Zangeneh-Typ**. Vorgegeben wird die Verteilung der
Schaufelbelastung beziehungsweise von `r * c_theta`; gesucht wird die
Schaufelmittelfläche. Der Fachkern ist eine eigenständige Python-Bibliothek, darüber
liegen eine Desktop-Oberfläche, eine konkrete Auslegung der Maschine MHN-1680 und
eine OpenFOAM-basierte CFD-Validierung.

Der wichtigste aktuelle Befund ist differenziert: Die korrigierte,
zellflächengewichtete CFD-Auswertung findet auf dem feinsten Netz einen
Restdrall von 4,1 % des Eintrittsdralls. Die formale GCI-Unsicherheit beträgt
±0,4 %, die Richardson-Extrapolation 3,79 %. Der Restdrall ist damit klein,
aber nicht numerisch null. Das CFD-Drehmoment liegt 3,2 % unter dem
Entwurfswert. Die ältere Auswertung ohne lokale Zellflächen hatte 2,6 % und
eine deutlich größere Unsicherheit ausgewiesen.

Der Ordner enthält nicht nur Quellcode, sondern den vollständigen Forschungsweg:
Literatur, Gleichungsabgleiche, Referenzdaten, Geometrieartefakte, CFD-Netze und
-Läufe sowie einen Paper-Entwurf. Das macht ihn fachlich wertvoll, aber auch groß
und stellenweise historisch geschichtet.

## 2. Die wichtigste Arbeitsregel

`Referenz/Leguizamon2020_MATLAB/` enthält eine GPL-3.0-Referenzimplementierung.
Der Python-Code unter `src/inverse_design/` ist als **Clean-Room-Implementierung**
aus publizierten Gleichungen angelegt.

Für jede Weiterentwicklung gilt daher:

- Den MATLAB-Code nur als ausführbares Vergleichsorakel verwenden.
- Ihn nicht als Vorlage für Python-Implementierungen lesen oder übertragen.
- Herleitungen aus den publizierten Quellen und den eigenen Dokumenten unter
  `Referenz/` verwenden.

Die Hintergründe stehen in
[`Referenz/PHASE0_Referenzimplementierung.md`](Referenz/PHASE0_Referenzimplementierung.md)
und [`Referenz/ORAKELABGLEICH.md`](Referenz/ORAKELABGLEICH.md).

## 3. Was aktuell verifiziert ist

### Python-Kern

Am 16.08.2026 ausgeführt:

```powershell
python --version
python -m pytest -q
```

Ergebnis:

- Python 3.14.3
- NumPy 2.4.3
- SciPy 1.17.1
- matplotlib 3.10.8
- **152 Tests bestanden in 10,21 s**

> Nachtrag 29.08.2026: inzwischen **166 Tests, ~15 s** (Gitterfix,
> AGARD-/Schlichting-Dauertests, Bilanz-Zerlegung, Bragg-Hawthorne-Referenz
> und K2-Abnahme der erweiterten mittleren Strömung); MHN-Freigabelauf
> unverändert. Stand: [`UEBERGABE_2026-08-29.md`](UEBERGABE_2026-08-29.md).
>
> Nachtrag 30.08.2026: **184 Tests, ~25 s** — die Modellerweiterung freie
> Wirbelstärke (Stufe A) ist in `run_design`/`kern` verdrahtet
> (`src/inverse_design/vortex.py`, `Drall("nabenentlastung")`); der
> Freiwirbel-Standardpfad ist bitgenau unverändert, MHN-Freigabelauf
> reproduziert. Abnahme K3 (Aktuatorkanal B→∞) ist erfüllt
> (`Referenz/_wirbel/aktuator_kanal.py`). Details und neue Befunde:
> `Referenz/HERLEITUNG_FREIE_WIRBELSTAERKE.md`, Abschnitt 12.

Ein Standardentwurf auf grobem Gitter wurde zusätzlich ohne Dateiausgabe als
Smoke-Test gerechnet:

- 17 Iterationen, konvergiert
- minimaler Versperrungsfaktor 0,7777
- Drehmoment Druckintegral 26.744 Nm
- Drehmoment Drallbilanz 26.879 Nm
- Abweichung 0,50 %
- Leistung 562,94 kW
- maximale Druckdifferenz 58,02 kPa
- Austrittsdrall numerisch null

Die Werte hängen von der Gitterstufe ab. Für die freigegebene Feinauslegung und
den CFD-Vergleich gelten die Zahlen in
[`Referenz/_mhn/CFD_UEBERGABE.md`](Referenz/_mhn/CFD_UEBERGABE.md) und
[`CFD/CFD_ERGEBNIS.md`](CFD/CFD_ERGEBNIS.md).

### CFD

Die älteren Dokumente `PROJEKTSTAND.md` und `FAHRPLAN.md` bezeichnen die
CFD-Validierung noch als offen. Das ist überholt. Maßgeblich ist
[`CFD/CFD_ERGEBNIS.md`](CFD/CFD_ERGEBNIS.md) vom 16.08.2026:

| Aussage | Aktueller Befund |
|---|---:|
| Restdrall innen, feines Netz | 4,1 % des Eintrittsdralls |
| formale GCI-Unsicherheit | ±0,4 % |
| Richardson-Extrapolation | 3,79 % |
| CFD-Leistung | 545,0 kW |
| Entwurfsleistung | 562,9 kW |
| Abweichung Drehmoment/Leistung | -3,2 % |
| Laufradwirkungsgrad, mittleres Netz, drehmomentbasiert | 93,5 % |

Der Laufradwirkungsgrad ist **nicht** der hydraulische Wirkungsgrad der gesamten
Maschine. Eine erste parametrische Erweiterungsrechnung mit Nabenkonus und
konischem Saugrohr ist in
[`CFD/SAUGROHR_VALIDIERUNG.md`](CFD/SAUGROHR_VALIDIERUNG.md) dokumentiert; für
eine Anlagenaussage fehlt weiterhin die reale Saugrohrkontur.

## 4. Ordnerkarte

| Pfad | Rolle | Einstieg |
|---|---|---|
| `src/inverse_design/` | Fachbibliothek, 16 Module | [`__init__.py`](src/inverse_design/__init__.py), [`iterate.py`](src/inverse_design/iterate.py) |
| `tests/` | 184 Unit-, Bilanz- und Konvergenztests | [`test_iterate.py`](tests/test_iterate.py), [`test_loads.py`](tests/test_loads.py) |
| `app/` | Rechenkern und tkinter-Oberfläche | [`README.md`](app/README.md), [`kern.py`](app/kern.py) |
| `Referenz/_mhn/` | freigegebene Auslegung MHN-1680 und Exportdaten | [`CFD_UEBERGABE.md`](Referenz/_mhn/CFD_UEBERGABE.md) |
| `CFD/` | Netze, OpenFOAM-Fälle, Auswertung und Ergebnisse | [`CFD_ERGEBNIS.md`](CFD/CFD_ERGEBNIS.md) |
| `Referenz/` | Herleitungen, Abgleiche, Orakel- und Verifikationsdaten | [`ARCHITEKTUR.md`](Referenz/ARCHITEKTUR.md) |
| `Literatur/` | Primärquellen und Rechercheprotokolle | [`README.md`](Literatur/README.md) |
| `Paper/` | LaTeX-Aufsatz und ein gebautes PDF | [`README.md`](Paper/README.md) |
| `ALT/` | verworfene oder zurückgestellte Ansätze | nur gezielt verwenden |
| `UEBERGABE_2026-08-29.md` | **jüngster Stand**: Vorauslegungskette, Faktor B entschieden, D13–D16, nächste Schritte | Übergabe vom 29.08.2026 — vor allem anderen lesen |
| `LUECKENANALYSE_VORAUSLEGUNG.md` | was für „(Q, H, n) → Geometrie" noch fehlt | Analyse vom 28.08.2026 |
| `FAHRPLAN.md` | ursprünglicher Phasenplan | historischer Planungsstand |
| `PROJEKTSTAND.md` | ausführlicher Stand vom 14.08.2026 | historischer Zwischenstand |

Größenordnung des Bestands: rund **3,4 GiB**. Davon entfallen etwa 2,86 GiB und
mehr als 4.300 Dateien auf `CFD/`. `Literatur/`, `Referenz/` und `ALT/` enthalten
jeweils weitere 145 bis 295 MiB.

## 5. Mentales Modell des Rechenwegs

Die Bibliothek ist in acht fachlich prüfbare Schichten geschnitten:

1. `channel.py`: Meridiankanal, Kantenlage und strukturiertes Rechengebiet.
2. `mesh.py`, `fd.py`: Gittermetrik und Differenzenoperatoren.
3. `fields.py`, `loading.py`: Belastung, Drall, Dicke und Versperrung.
4. `operators.py`: dünnbesetzte elliptische Operatoren und Randbedingungen.
5. `meanflow.py`, `periodic.py`, `camber.py`: mittlere Strömung, periodischer
   Anteil und Schaufelmittelfläche.
6. `iterate.py`: äußere Iteration, Relaxation, Glättung und Konvergenzprotokoll.
7. `loads.py`: Druckdifferenz und Drehmoment über zwei unabhängige Wege.
8. `geometry.py`, `draft_tube.py`, `rtzt.py`: Druck-/Saugseite,
   Saugrohrparametrisierung und Dateiexport.

Der vollständige Standardpfad in `app/kern.py` ist:

```text
Betriebspunkt + Belastung + Optionen
                 |
Vorlageschaufel -> Kanal, Kanten und Dicke
                 |
Belastung -> Drallfeld -> äußere Iteration
                         |
                         +-> Versperrung
                         +-> mittlere Strömung
                         +-> periodischer Anteil
                         +-> Mittelfläche
                 |
Druck, Drehmoment, Leistung und Konvergenz
                 |
.rtzt + CFD-CSV-Dateien + Visualisierung
```

Die zwei Drehmomentwege sind ein besonders wichtiger Selbsttest: Ein plausibel
aussehendes Schaufelbild genügt bei diesem Verfahren nicht als Korrektheitsbeleg.

## 6. Eingaben und Modellgrenzen

`app/kern.py` bündelt die nutzerseitigen Eingaben:

- `Betriebspunkt`: Durchmesser, Nabenverhältnis, Drehzahl, Fallhöhe,
  Volumenstrom, Schaufelzahl und angenommener hydraulischer Wirkungsgrad.
- `Belastung`: `N_C`, `N_D` und `SLOPE` an Nabe, Mitte und Kranz.
- `Rechenoptionen`: Gitterauflösung, Harmonische und maximale Iterationen.
- `Meridian`: Vorlage, zylindrisch, konisch, Kugelnabe oder Stützpunkte.
- `Kanten`: Lage aus Vorlage oder Abschätzung über den Spannwinkel.
- `Drall`: Freiwirbel oder experimentelle Exponentenverteilung.

Wichtige Grenzen:

- Der Default `Drall("freiwirbel")` ist der fachlich belegte Pfad.
  Spannweitig veränderlicher Drall verlässt das zugrunde liegende Modell, weil
  die freie Wirbelstärke nicht enthalten ist. Die Option dient der Diagnose,
  nicht einer freigegebenen Auslegung.
- Das Verfahren erzeugt die Wölbung, nicht automatisch eine belastbare
  Meridiankontur oder Dickenfamilie. Der Standard übernimmt beides aus
  `Referenz/_mhn/vorlage_MHN1550.rtzt`.
- Reibungsverluste, Gesamtwirkungsgrad und Kavitation sind keine belastbaren
  Ausgaben des reibungsfreien Inversverfahrens.
- Das `.rtzt`-Format speichert die Drehrichtung nicht. Die Exportkonvention ist
  absichtlich an die MHN-Vorlage gekoppelt; Details stehen in der CFD-Übergabe.

## 7. Schnellstart

### Tests

```powershell
python -m pytest -q
```

`pytest.ini` begrenzt die Sammlung auf `tests/`. Das ist wichtig, weil die
OpenFOAM-Prozessorverzeichnisse unter Windows sonst Probleme verursachen.

### Desktop-Oberfläche

```powershell
python app\oberflaeche.py
```

Für interaktives Arbeiten zuerst `grob`, für einen Export `fein` verwenden. Die
Oberfläche rechnet in einem Hintergrundfaden. Ihr fachlicher Kern liegt in
`app/kern.py`, nicht im tkinter-Code.

### Ohne Oberfläche

```python
import sys

sys.path.insert(0, "app")
from kern import Betriebspunkt, Belastung, Rechenoptionen, entwerfen

ergebnis = entwerfen(
    Betriebspunkt(),
    Belastung(),
    Rechenoptionen.stufe("grob"),
)
print(ergebnis.kennzahlen)
```

Dateien werden erst durch `cfd_paket(ergebnis, zielordner)` geschrieben.

### CFD

Die CFD-Skripte sind Bash-/OpenFOAM-Workflows und nicht als nativer
PowerShell-Pfad gedacht. Der ausgewertete Hauptlauf verwendet
**SRFSimpleFoam aus ESI-OpenFOAM v2406** und cfMesh. In einem vollständig
rotierenden Gebiet ist SRF maßgeblich; der ältere MRF-Pfad erzeugte eine
unphysikalische Energiezufuhr und darf nicht als Ergebnis gelesen werden.

Die Reproduktionsbefehle stehen in
[`CFD/CFD_ERGEBNIS.md`](CFD/CFD_ERGEBNIS.md), Abschnitt 10. Für
ParaView gilt bei SRF: Gespeichert ist `Urel`; absolute Vergleichsgrößen müssen
um `omega x r` ergänzt werden. Siehe [`CFD/PARAVIEW.md`](CFD/PARAVIEW.md).

## 8. Teststrategie

Die Teststärke liegt weniger in der Anzahl als in den unabhängigen
physikalischen und numerischen Prüfungen:

- Konvergenzordnung der Differenzen und Operatoren.
- Skaleninvarianz und analytische Metriktests.
- Massenbilanz der mittleren Strömung.
- Nyquist-/Phasenwächter des periodischen Anteils.
- Erhaltung der Stapelbedingung und protokollierte Begrenzer.
- Druckintegral gegen Euler-/Drallbilanz für das Drehmoment.
- Geometrie-, Händigkeit- und `.rtzt`-Roundtrip-Prüfungen.
- Vorauslegungs- und Kanalformtests für die neueren Geometriepfade.

Bei Änderungen am Solver sollte mindestens der betroffene Modultest und danach
die gesamte Suite laufen. Für numerische Änderungen ist zusätzlich eine
Gitterstudie oder Ordnungsmessung sinnvoll; ein einzelnes feines Gitter kann
einen systematischen Fehler verdecken.

## 9. Aktuelle offene Punkte, priorisiert

### Fachlich zuerst

1. **Kranzband und Faktor B:** Im reibungsfreien CFD-Lauf bleibt im äußersten
   Kranzband lokal `r*c_theta = +0,670 m^2/s`. Ein sinnvoller nächster Versuch
   ist derselbe CFD-Fall mit `reference_normalisation=True`.
   > **Überholt (29.08.2026):** Die Faktor-B-Frage ist per AGARD-Abnahme
   > **entschieden** — die publizierte Skalierung ist richtig, der Versuch mit
   > `reference_normalisation=True` gegenstandslos
   > (`Referenz/AGARD_ABNAHME.md`, Schritt 4). Das Kranzband-Residuum braucht
   > eine andere Erklärung.
2. **Robustheit über der Sehne:** Die Auslegung reagiert bei 151/201/251
   Sehnenknoten nicht sauber gitterkonvergent. Kantenindizes und
   Dickeninterpolation sind die erste Prüfspur.
3. **Randordnung des Laplace-Operators:** Im Inneren wird Ordnung zwei erreicht,
   an Nabe und Kranz nur Ordnung eins. Ursache ist der gemischte Term als
   verkettete erste Ableitung.
4. **Schärfere CFD-Netzstudie:** Das Verfeinerungsverhältnis 1,20 ist kleiner als
   die empfohlene Größenordnung 1,3; die Drehmomentordnung ist nicht auswertbar.
5. **Gesamtwirkungsgrad:** Der parametrische erweiterte CFD-Fall grenzt ihn für
   die angenommene Kontur ein. Für die reale Maschine werden die tatsächliche
   Saugrohrgeometrie und eine eigene Netzstudie benötigt.

### Ausbaupfade

- Vorauslegung „(Q, H, n) → Geometrie": Hauptabmessungen aus n_q,
  vorlagenfreie Dickenfamilie, φ_r-Wahlregel und Machbarkeitswächter —
  Lückenanalyse und Reihenfolge in
  [`LUECKENANALYSE_VORAUSLEGUNG.md`](LUECKENANALYSE_VORAUSLEGUNG.md).
- Phase 6: Verlustmodell, Kavitation und Kennfeld.
- Leitapparat und gegebenenfalls Saugrohr.
- Diagonale Maschinengeometrie.
- Optimierung der Belastungsparameter.
- Aktualisierung des Papers um die CFD-Ergebnisse.

## 10. Dokumentationsdrift und technische Hygiene

Bei der Analyse wurden folgende Unterschiede zwischen Bestand und Dokumentation
gefunden:

- Ältere Stände in `PROJEKTSTAND.md`, `FAHRPLAN.md` und
  `Referenz/ARCHITEKTUR.md` nennen noch 94 Tests; tatsächlich sind es 166
  (Stand 29.08.2026).
- `PROJEKTSTAND.md` und `FAHRPLAN.md` nennen die CFD-Validierung noch offen.
- `Paper/README.md` sagt, der Aufsatz sei nicht kompiliert. Im Ordner liegen aber
  ein erfolgreiches LaTeX-Log und ein achtseitiges PDF vom 14.08.2026.
- Der Paper-Inhalt stammt zeitlich vor der CFD-Validierung und bildet deren
  Ergebnisse noch nicht ab.

Für reproduzierbare Softwareentwicklung fehlen derzeit im Wurzelordner:

- `pyproject.toml` oder eine andere Installations-/Paketdefinition,
- eine gepinnte Abhängigkeitsdatei,
- eine sichtbare Lizenz für den eigenen Python-Code,
- `.gitignore` und CI-Konfiguration.

Der Import funktioniert aktuell über manuelle `sys.path`-Erweiterungen in
`app/kern.py` und `tests/conftest.py`. Außerdem liegen `__pycache__`, pytest-
Cache, LaTeX-Buildprodukte und umfangreiche CFD-Ergebnisse direkt im Bestand.
Vor einer Veröffentlichung oder Übergabe als Softwarepaket sollte zwischen
Quellbestand, reproduzierbaren Eingaben und generierten Großartefakten getrennt
werden.

Der vorliegende Ordner wird an diesem Pfad außerdem **nicht als Git-Repository
erkannt**. Es ist deshalb nicht feststellbar, welche Dateien versioniert oder
lokal verändert sind. Vor größeren Umbauten sollte zuerst geklärt werden, ob
`.git` beim Kopieren des Ordners verloren ging oder ob dies bewusst ein
Arbeitsabzug ist.

## 11. Empfohlener Einstieg nach Rolle

### Solver und Numerik

1. `Referenz/ARCHITEKTUR.md`
2. `src/inverse_design/iterate.py`
3. `tests/test_operators.py`, `tests/test_iterate.py`, `tests/test_loads.py`
4. `PROJEKTSTAND.md`, Abschnitte 6a und 7

### Anwendung und Oberfläche

1. `app/README.md`
2. `app/kern.py`, insbesondere die Dataclasses und `entwerfen()`
3. Grobgitter-Smoke-Test
4. Erst danach `app/oberflaeche.py`

### CFD

1. `Referenz/_mhn/CFD_UEBERGABE.md`
2. `CFD/CFD_ERGEBNIS.md`
3. `CFD/PARAVIEW.md`
4. `CFD/CFD_PLAN.md` nur als Herleitung und Fehlerprotokoll

### Forschung und Paper

1. `Referenz/GLEICHUNGSABGLEICH.md`
2. `Referenz/PHASE0_Referenzimplementierung.md`
3. `Literatur/README.md`
4. `Paper/inversentwurf.tex`

## 12. Ein guter erster Beitrag

Für einen neuen Entwickler ist eine Aktualisierung der Projektmetadaten der
risikoärmste Einstieg: Paketdefinition und Abhängigkeiten ergänzen, generierte
Artefakte sauber abgrenzen und die veralteten Statuszahlen konsolidieren. Danach
ist die Randordnungs- oder Sehnenknoten-Robustheitslücke ein gut abgegrenzter
numerischer Beitrag, weil beide bereits durch konkrete Messungen beschrieben
sind und sich mit Tests absichern lassen.
