# Phase 3 — Verifikationsdaten für den 2D-Grenzfall

Stand 13.08.2026. Anlass: der MATEC-Aufsatz 2022 ist als axialer Verifikationsfall ausgefallen
(`_phase0/auswertung_matec2022_axial.md`), womit die 2D-Gitterverifikation allein auf Schlichtings
Abwindtafeln (VDI-FH 447) ruhte — einem Print-Titel, der noch zu beschaffen war.

**Ergebnis: Schlichting wird nicht mehr gebraucht.** Die Daten stehen in
`Literatur/01_Scholz_1977_Aerodynamics-of-Cascades_AGARD-AG-220.pdf`, das seit dem 13.08.2026
vorliegt — auf Englisch, Open Access, im selben Ordner.

---

## 1. Was in AGARD-AG-220 steht

| Fundstelle | Inhalt |
|---|---|
| Abschnitt **4.1.6.1**, ab S. 225 (PDF-Seite 225) | „The SCHLICHTING-Method" — vollständige Darstellung: Glauert-Reihe für die Wirbelverteilung (Gl. 4.66), Quellverteilung für die Dicke, 2n lineare Gleichungen aus der Tangentialbedingung an n Aufpunkten. Beschränkt auf **n = 3**, „since the downwash functions have been tabulated for this value" |
| Gl. **(4.87)**, S. 232 | Konturgeschwindigkeit w_K |
| Gl. **(4.88)**, S. 232 | Konturgeschwindigkeit an der Nase, mit Vorzeichenregel für die Lage des Staupunkts (+ Saugseite, − Druckseite) |
| Abschnitt **4.1.6.2**, S. 232–234 | **durchgerechnetes Beispiel** — siehe Abschnitt 2 |
| Abschnitt **4.1.6.4** | „complete results for two NACA-profiles" |
| **Anhang, Tafel I**, S. 552–560 | **„Cascade-Downwash Functions"** — die tabellierten Abwindfunktionen |
| Anhang, Tafel II, ab S. 561 | Beiwerte zweier NACA-Profilserien |

Scholz stellt den Zusammenhang selbst her (S. 212): die Funktionen seien „tabulated for particular
values of t/l and λ **in the same way as the coefficients A in Reference 4.9**" — Referenz 4.9 ist
Schlichting. Es ist dieselbe Datenbasis.

---

## 2. Der Verifikationsfall — vollständig und geschlossen

**Das ist der eigentliche Gewinn:** für die Abnahme von Phase 3 brauchen wir keine rohen
Zahlentafeln, sondern einen Fall mit vorgegebener Geometrie und bekanntem Ergebnis. Genau das
liefert Abschnitt 4.1.6.2 — **einschließlich der bereits ausgewerteten Abwindfunktionen**, so dass
für diesen Test Tafel I gar nicht digitalisiert werden muss.

### 2.1 Fallbeschreibung

- Profil **NACA 8410** (Vierziffernserie: f/l = 0,08 ; x_f/l = −0,1 ; d/l = 0,10)
- Teilungsverhältnis **t/l = 0,75**
- Staffelung **β_s = 60°**, entsprechend **λ = 30°**
- Drei Aufpunkte bei x_ν/l = −3/12, +1/12, +5/12, entsprechend ϑ = 60,0° / 99,6° / 146,4°

### 2.2 Eingangsdaten (Tafel 4.8, S. 234)

**Skelettlinie:**

| ν | x_ν/l | ϑ [°] | dy_f/dx | w*_γy0 | w*_γy1 | w*_γy2 | w*_γx0 | w*_γx1 | w*_γx2 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | −3/12 | 60,0 | 0,1500 | 0,005 | 0,199 | −0,1?8 | −0,037 | 0,239 | −0,223 |
| 2 | +1/12 | 99,6 | −0,0815 | −0,536 | −0,067 | −0,198 | −0,629 | −0,084 | −0,276 |
| 3 | +5/12 | 146,4 | −0,2296 | −0,982 | −0,324 | −0,188 | −0,931 | −0,363 | −0,155 |

**Dickenverteilung (fairing):**

| ν | x_ν/l | ϑ [°] | dy_d/dx | w*_qy0 | w*_qy2 | w*_qy3 | w*_qx0 | w*_qx2 | w*_qx3 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | −3/12 | 60,0 | 0,0210 | −0,516 | −0,223 | −0,0494 | 0,393 | 0,195 | 0,0008 |
| 2 | +1/12 | 99,6 | −0,0661 | −0,461 | −0,267 | 0,0193 | 0,403 | 0,194 | −0,0027 |
| 3 | +5/12 | 146,4 | −0,1058 | −0,205 | −0,155 | 0,0586 | 0,333 | 0,186 | 0,0128 |

**Ein Wert ist im Scan nicht eindeutig:** w*_γy2 bei ν = 1 liest sich als `−0,1?8` (−0,158 oder
−0,198). Vor der Verwendung am Faksimile prüfen: `Referenz/_phase3/AGARD220_S234.png`.

Ergänzend Tafel 4.7 (S. 234): Konturneigungen an den drei Aufpunkten für zwei Profilserien
(NACA 65-…A₁₀ und NACA-Vierziffern), womit sich weitere Fälle aufsetzen lassen.

### 2.3 Sollwerte

Aus S. 233:

| Größe | Wert | Quelle |
|---|---|---|
| Auftriebsbeiwert | **c_A = 2π (0,0798 cos α_∞ + 0,4917 sin α_∞)** | Gl. (4.78) |
| Inzidenz für stoßfreien Eintritt | **α* = 5,4°** | Gl. (4.83) |
| Auftriebsbeiwert dabei | **c*_A = 0,793** | Gl. (4.85) |
| Nullauftriebsinzidenz | **α₀ = −9,3°** | Gl. (4.86) |
| Saugseiten-Geschwindigkeitsverteilung | **Bild 4.13**, für α_∞ = −10°, −5°, 0°, +5°, +10° | S. 233 |
| Ein- und Austrittswinkel | Gl. (4.82), über die Inzidenz | S. 233 |

Damit sind **zwei unabhängige Abnahmen** möglich: die integralen Größen (c_A(α), α*, α₀) und die
Verteilung über die Sehne (Bild 4.13, abzulesen).

### 2.4 Anschluss an unser Verfahren

Der Fall prüft den **2D-Grenzfall des periodischen Anteils**: gerades Gitter, keine
Meridiankrümmung, keine Kanalaufweitung. In dieser Grenze muss unser Löser die Umlenkung und die
Konturgeschwindigkeit dieses Gitters treffen. Zusätzlich verwendbar:

- **α₀ und α\*** prüfen die Vorderkantenbehandlung — dieselbe Größe, die Czibere über Gl. (5.19)/(5.20)
  liefert (`_phase0/auswertung_czibere_kennlinie.md`). Zwei unabhängige Quellen für dieselbe Aussage.
- **Gl. (4.88)** mit der Staupunkt-Vorzeichenregel ist die 2D-Entsprechung dessen, was das
  Inversverfahren wegen unendlich dünner Schaufeln **nicht** kann.

---

## 3. Tafel I — Zustand und Digitalisierungsweg

**Umfang:** PDF-Seiten 552–560, neun Seiten. Spalten w*_γx0, w*_γx1, w*_γx2, w*_γy0, w*_γy1,
w*_γy2, w*_qx3, w*_qy3; Zeilen x/l von −0,50 bis +0,50 in Schritten von 0,05, dazu die drei
Aufpunkte −3/12, 1/12, 5/12. Blockweise nach λ und t/l.
Gesichtet: **λ = 0° und 15°**, **t/l = 0,50 / 0,75 / 1,00 / 1,25 / 1,50 / 2,00**. Die vollständige
λ-Abdeckung ist noch nicht durchgezählt.

**Die eingebettete Textebene ist unbrauchbar.** Die Tafelseiten sind um 180° gedreht gesetzt, und
die OCR wurde auf dem ungedrehten Bild erzeugt: Ziffernfolgen erscheinen rückwärts, das Dezimalkomma
als Stern — aus `0,0424` wird `4 2 4 0 * 0`. Umkehren stellt die Struktur wieder her, aber die
Zeichenerkennung ist zu fehlerhaft (`o` für `0`, `i` für `1`, `(` für Ziffern), um daraus zu
digitalisieren.

**Weg, falls Tafel I vollständig gebraucht wird:**
1. Renderings liegen bereits vor: `Referenz/_phase3/TafelI_S552…560_gedreht.png`, 300 dpi, korrekt
   gedreht, gut lesbar.
2. Tesseract ist auf dem System **nicht installiert**. Entweder nachinstallieren und auf die
   Renderings anwenden, oder die neun Seiten von Hand erfassen.
3. In jedem Fall mit Stichprobenkontrolle gegen Tafel 4.8, deren Werte für t/l = 0,75, λ = 30°
   bereits ausgewertet vorliegen.

**Vorerst nicht nötig:** für den Verifikationsfall aus Abschnitt 2 reichen die Werte in Tafel 4.8.

---

## 4. Konsequenz für die Beschaffung

| Titel | vorher | jetzt |
|---|---|---|
| **Schlichting, VDI-FH 447** (TIB `ZS 1750(447)`) | **hoch** — einziger Verifikationsdatensatz | **nachrangig** — Inhalt über AGARD-AG-220 verfügbar. Nur beschaffen, wenn Tafel I in feinerer Auflösung oder das deutsche Original als Beleg gebraucht wird |
| **Scholz, VDI-FH 442**, Teil II (TIB `ZS 1750(442)`) | mittel | **nachrangig** — unverändert Quervergleich |

Damit ist **die Beschaffung für Phase 3 abgeschlossen**. Offen bleiben nur noch Titel, die für
keine Abnahme gebraucht werden.

---

## 5. Arbeitsdateien

| Pfad | Inhalt |
|---|---|
| `_phase3/TafelI_S552…560_gedreht.png` | Tafel I, 300 dpi, 180° korrigiert — Grundlage einer späteren Digitalisierung |
| `_phase3/AGARD220_S225…240.png` | Abschnitt 4.1.6, Methode und Rechenbeispiel |
| `_phase3/AGARD220_S551…561.png` | Anhang ungedreht, zur Kontrolle der Seitenzuordnung |

---

## 6. Offene Punkte

1. **w*_γy2 bei ν = 1** in Tafel 4.8 am Faksimile klären (−0,158 oder −0,198).
2. **Vollständige λ-Abdeckung von Tafel I** durchzählen, sobald die Tafeln digitalisiert werden.
3. **Bild 4.13** (Saugseitenverteilung) abgreifen, falls die Verteilung und nicht nur die
   Integralwerte als Abnahmekriterium dienen soll.
4. **Weinig-Faktoren** als zweiter analytischer Grenzfall bleiben unabhängig davon auf dem Plan
   (Phase 3 des Fahrplans).
