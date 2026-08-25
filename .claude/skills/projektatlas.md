# Projektatlas: Inverses 3D-Designverfahren Scholz_Czibere

> Nutzung: `/projektatlas` — Projektstruktur, Phasenstand, Einstiegspunkte und Fallstricke im Überblick.

---

## 1. Projektessenz

**Was:** 3D-Inversdesign für axiale und diagonale Wasserturbinen nach dem Zangeneh-Typ.

**Vorgegeben:** Schaufelbelastung (Drehimpulsdichte r·c̄_θ über Meridian und Spannweite).  
**Gesucht:** Schaufelmittelfläche (Umschlingungswinkel φ).

**Status (17.08.2026):** Bibliothek läuft, Desktop-Oberfläche funktioniert, konkrete Maschine (MHN-1680) ausgelegt, CFD-Ergebnisse liegen vor und bestätigen das Verfahren.

---

## 2. Wo was liegt

| Ordner/Datei | Aufgabe | Status |
|---|---|---|
| `src/inverse_design/` | Bibliothek: 15 Module, 8 Schichten, 152 Tests ✓ | fertig |
| `app/` | Desktop-Oberfläche (tkinter), Rechenkern | fertig |
| `tests/` | Ordnungsmessungen, Systemtests | grün |
| `Referenz/` | Gleichungsabgleich, Architektur, Orakelvergleich | dokum. |
| `Referenz/_mhn/` | Auslegung MHN-1680 (1,68 m, 6 Schaufeln, 200 min⁻¹) | fertig |
| `CFD/` | CFD-Validierungsergebnisse und Saugrohrstudie | fertig |
| `FAHRPLAN.md` | Phasenplan (0–9), Abnahmekriterien | Ref. |
| **`ONBOARDING.md`** | **Einstieg nach Pause — Start hier** | aktuell |
| `PROJEKTSTAND.md` | Historischer Entwicklungsstand (14.08.2026) | Kontext |
| `README.md` | Schnellstart und Überblick | knapp |

---

## 3. Phasensituation (17.08.2026)

| Phase | Inhalt | Stand | Nächster Schritt |
|---|---|---|---|
| **0** | Literatur, Referenzcode | ✓ abg. | — |
| **1** | Meridiankontur | ⊙ teilw. | Bovet abtippen (optional) |
| **2** | Umfangsgemittelte Strömung | ✓ abg. | — |
| **3** | Periodischer Anteil | ⊙ abg. m. Vorbehalt | AGARD-Abnahme nachrangig |
| **4** | Inverse Iteration | ✓ abg. (Roundtrip läuft) | — |
| **5** | Belastungsparametrisierung | ✓ abg. | — |
| **6** | Verluste, Kavitation | ⋗ zurückgestellt | Denton beschaffen |
| **7** | CFD-Export und Validierung | ✓ Export / ✓ Val. | — |
| **8** | Axial + Diagonal | ⊙ axial fertig | Diagonal später |
| **9** | Optimierung | ⋗ nicht begonnen | Phase 6 voraus |

**Legende:** ✓ = fertig, ⊙ = teilweise, ⋗ = zurückgestellt/offen.

---

## 4. Die vier wichtigsten Dateien zum Einstieg

### a) [`ONBOARDING.md`](../../ONBOARDING.md) — **START HIER**
- Aktueller, verifizierter Projektstand
- Schnellstart (Code-Beispiele)
- CFD-Validierungsergebnisse
- Wo man anknüpft

### b) [`FAHRPLAN.md`](../../FAHRPLAN.md) — Wohin es geht
- Alle neun Phasen im Detail
- Abnahmekriterien pro Phase
- Risiken und Gegenmaßnahmen
- Zu beschaffende Literatur

### c) [`Referenz/ARCHITEKTUR.md`](../../Referenz/ARCHITEKTUR.md) — Wie es gebaut ist
- 8-Schichten-Aufbau
- Datenmodell (4 Objektarten)
- Konventionsregister (Metrik, Vorzeichen, Achsen)
- Assemblierer und Operatoren

### d) [`Referenz/_mhn/CFD_UEBERGABE.md`](../../Referenz/_mhn/CFD_UEBERGABE.md) — CFD-Schnittstelle
- Randbedingungen und Vorhersagen
- Was man von der CFD abliest
- Wie Abweichungen zuzuordnen sind
- Wie η_h und σ nachträglich angepasst werden

---

## 5. Clean-Room-Regel — Pflicht beim Weitermachen

Die Referenzimplementierung (Leguizamón & Avellan 2020) steht unter **GPL-3.0**.

**Was gilt:**
- ✓ Den GPL-Code **ausführen**, um Vergleichszahlen zu erzeugen
- ✓ Den Aufsatz **zitieren und verwenden** (CC BY)
- ✓ Aus publizierten Gleichungen **neu implementieren**

**Was nicht:**
- ✗ Den MATLAB-Quelltext **als Vorlage lesen**

**Folge:** Ein einziger Blick in `Referenz/Leguizamon2020_MATLAB/` zur Implementierung macht die eigene Bibliothek zu abgeleitetem Werk und zieht GPL-3.0 auf alles nach.

**Octave-Orakel:** `C:\Users\Mr.X\Tools\octave-11.3.0-w64\mingw64\bin\octave-cli.exe`  
**Orakelvergleich:** `Referenz/ORAKELABGLEICH.md`

---

## 6. Sieben echte Fallstricke — die Geld gekostet haben

Alle zeigen sich **nicht** als Absturz, sondern als plausibel aussehende falsche Geometrie.

1. **Vorzeichen der Wirbelbeläge** — µ vs. µ̃ haben entgegengesetzte Vorzeichen (Stokes- vs. Laplace-Operator). Nicht nachleiten!
2. **Metrikkonvention** — LA20 nutzt inverse Metrik, Zangeneh die direkte. Umrechnung über Faktor J², Vorzeichendrehung von β. In `mesh.py` als Register dokumentiert.
3. **Randbehandlung der Diskretisierung** — Ein Riemann-Summen-Randprofil drückt die Ordnung des **gesamten Verfahrens** (sichtbar nur in Ordnungsmessungen).
4. **Drehmomentvorzeichen** — T = −∫Δp·r·dA (Minuszeichen!), sonst widersprechen Betrag und Vorzeichen der Drallbilanz.
5. **RTZT-Drehrichtung** — Die Datei hält Drehrichtung nicht fest. Beim Drehen in Achsenrichtung **beide** z und θ spiegeln (Händigkeit); dann ein weiteres Mal den Umschlingungssinn umkehren.
6. **Punktweise Inversion divergiert** — Belastung aus Geometrie nur über schaufelkongruente Strömung rückrechenbar, nicht punktweise.
7. **mplot3d ohne Tiefenpuffer** — 3D-Ansicht schneidet Flächen nicht an den Achsengrenzen. Workaround in `app/oberflaeche.py`.

Ausführliche Analyse: `Referenz/PHASE0_Referenzimplementierung.md`, Abschnitt 7.

---

## 7. Reproduzierbarkeit (immer prüfen nach Pause)

```bash
python -m pytest -q                    # 152 Tests
python Referenz\_mhn\entwurf_final.py  # Power 562,9 kW, Moment 26 879 Nm, Blockage 0,783
python Referenz\_mhn\cfd_paket.py      # vier CSV-Dateien
```

**Zuletzt verifiziert am 17.08.2026** — alle grün.

---

## 8. Literatur und Beschaffungsstand

**Kern (beschafft):**
- Leguizamón & Avellan 2020 (CC BY) — Referenzimplementierung
- Borges I+II (DOI 10.1115/1.2927666, .2927667)
- Tan/Hawthorne I+II 1984 (Ringgitter und ebenes Gitter)
- Zangeneh 1991 (DOI 10.1002/fld.1650130505)
- Yang 1991 (MIT-Dissertation, unabhängige Herleitung)
- AGARD-AG-220 (Scholz 1977, **mit Bild 4.13 und Tafel 4.8**)
- Bovet 1963 (Meridiankanal-Konstruktion, liegt vor, keine Textebene)

**Verifikation:**
- Schlichting VDI-FH 447 (Abwindtafeln) — nachrangig, da in AGARD vorhanden
- Krüger 1958 (Druckverteilung, gerade + radiale Gitter)

Beschaffungsstand: `Literatur/README.md`.

---

## 9. Schnelle Kommandos

```bash
# Oberfläche starten
python app/oberflaeche.py

# Tests laufen
python -m pytest -q -x               # stoppe beim ersten Fehler
python -m pytest tests/test_mesh.py  # nur ein Modul

# Auslegung MHN-1680 nachrechnen
cd Referenz\_mhn
python entwurf_final.py             # erzeugt MHN1680_inverse.rtzt
python cfd_paket.py                 # erzeugt CSV-Dateien

# Orakelvergleich neu laufen (braucht Octave)
cd Referenz\_orakel
octave-cli.exe run_oracle.m
```

---

## 10. Entscheidungen, die gelten

| ID | Entscheidung | Begründung |
|---|---|---|
| **D4** | **Clean-Room** gegenüber dem GPL-Code | Darauf beruht die Lizenzierbarkeit der eigenen Bibliothek |
| **D6** | Versperrungsfaktor auf der **rechten Seite** der Ψ-Gleichung | Orakel: 0 Abweichung damit, 0,158 ohne |
| **D7** | Spannweitige Überblendung **glatt** (3s²−2s³) | lineare Überblendung verletzt Endwandbedingung |
| **D8** | **Drei** Stützstellen statt zwei | zwei sind eine Konvexkombination, können Höcker nicht abbilden |
| **D11** | σ wird **nicht** aus Schaufeldruckverteilung abgeleitet | 12 % Fehler, Staupunkt fehlt → CFD |

Vollständige Liste mit Begründungen: `PROJEKTSTAND.md`, Abschnitt 3, und `FAHRPLAN.md`.

---

## 11. Wie man anknüpft

**Wenn CFD-Ergebnisse für MHN-1680 vorliegen:**
1. r·c_θ(r) hinter Hinterkante gegen `_vorhersage.csv` auftragen
2. η_h ablesen; wenn abweichend: `ETA_H` in `auslegung.py` setzen, neu laufen
3. Abweichungen nach `CFD_UEBERGABE.md`, Abschnitt 5 zuordnen

**Wenn weitergearbeitet werden soll (CFD offen):**
1. Punktverdichtung an Kanten im Export — kleine Änderung, hilft dem Vernetzer
2. Phase 6 (Verlustmodell) — braucht Denton, noch nicht beschafft
3. Leitapparat — erst sinnvoll wenn Laufraddrall bestätigt

---

## 12. Kontakt und Status

**Anwender:** anton.fella@dive-turbine.de

**Aktuell bekannt:** CFD-Validierung für MHN-1680 bestätigt das Verfahren. Nächste Ziele sind Nabenkonus und Saugguide (siehe `CFD/SAUGROHR_VALIDIERUNG.md`).

**Wenn du in diesem Projekt arbeiten wirst:** Lies zuerst `ONBOARDING.md`, dann `FAHRPLAN.md`. Das spart Zeit.

---

**Generated:** 2026-08-25 | Skill-Version: 1.0
