# Auswertung: Bodner 2013 — Multidisziplinäres Auslegungstool für Francis-Turbinen (TU Graz / HFM)

**Quelle.** Bodner, C.: *Entwicklung eines multidisziplinären Auslegungstools für Francis-Turbinen.*
Diplomarbeit, Technische Universität Graz, Institut für Hydraulische Strömungsmaschinen (HFM),
16.12.2013. Institutsvorstand H. Jaberg, Betreuer J. Schiffer, Begutachter H. Benigni.
Datei: `Literatur/30_Bodner_2013_Multidisziplinaeres-Auslegungstool-Francis-Turbinen_TU-Graz.pdf`
(= `Referenz/_phase0/30_Bodner_…pdf`), 122 PDF-Seiten.

**Textauszug.** `Referenz/_phase0/_bodner2013_text.txt` (PyMuPDF, Seitenmarken `=== S<PDF-Seite> ===`).

**Seitenkonvention in diesem Bericht.** Angegeben ist die **gedruckte** Seitenzahl, in Klammern die
PDF-Seite. Offset: PDF = gedruckt + 16 (Kap. 3 beginnt gedruckt S. 25 = PDF S41).

**Legende.** „**[T]**" = steht so im Text. „**[F]**" = meine Folgerung / Rechnung / Bewertung.

**Vorbemerkung zur Erwartungshaltung.** Die Arbeit ist **kein Strömungsverfahren**. Sie ist ein
Parametrisierungs- und Automatisierungsprojekt: empirische Anhalte → Excel → ANSYS Workbench →
CFX. Es gibt kein Auslegungsverfahren im Sinne einer Schaufelberechnung; die Schaufelwinkel werden
aus einer bestehenden Institutsserie **interpoliert**. Mehrere Punkte des Auftrags (Verlustmodell,
Profildickenverhältnisse, DOE/Surrogat) werden deshalb schlicht nicht behandelt — das ist unten
jeweils ausdrücklich vermerkt.

---

## 1. Vorauslegung und Hauptabmessungen

### 1.1 Welche Anhalte verwendet werden

**[T]** Vier Anhalte gehen in die Vorauslegung ein (Kap. 3.1, S. 25–39 / PDF 41–55):

| Anhalt | Quelle | Umfang | Bezugsdurchmesser |
|---|---|---|---|
| **Siervo & Leva 1976** | Water Power & Dam Construction, Ref. [10] | Laufrad, Spirale, Saugrohr — **Hauptanhalt** (S. 26 / PDF 42) | D3 = Laufrad**austritt** |
| **Thomann** | über Jaberg-Skriptum HFM, Ref. [11] | nur Laufrad, aber detaillierter (S. 30 / PDF 46) | D2a = Schaufel**eintritt am Kranz** |
| **Akgün 1981** | Diplomarbeit TU Graz/HFM, Ref. [12] | nur Laufrad, knüpft an Thomann an (S. 33 / PDF 49) | D2a |
| **Giesecke & Mosonyi** | *Wasserkraftanlagen*, 5. Aufl., Ref. [5] | Laufrad, Spirale, Saugrohr (S. 37 / PDF 53) | D3 = **Außenkranz am Austritt** |

**[T]** Zusätzlich archiviert, aber **nicht** in der Vorauslegung verwendet (Tab. 2, S. 40 / PDF 56):
Lugaresi & Massa 1987 [29] (Spirale/Laufrad/Saugrohr/Parameter), Schweiger & Gregori 1985 [31],
1989 [32], 1990 [33], Gordon 1989 [34], sowie „HFM-Team TU Graz" (institutsintern, keine Referenz).

**[F] Korrektur zur Aufgabenstellung.** Siervo/Leva werden **verwendet**; Schweiger/Gregori,
Lugaresi/Massa und Gordon werden nur **erwähnt und archiviert**. Lugaresi wird ein einziges Mal
inhaltlich benutzt — zur Gegenprüfung der ns↔nq-Umrechnung (S. 28 / PDF 44). Für Phase 1 heißt das:
die eigentlich interessanten Streuband-Anhalte (Schweiger/Gregori für Kleinwasserkraft) sind hier
**nicht** aufgeschlossen; wer sie will, muss die Originale beschaffen.

### 1.2 Durchmesser (die verwertbaren Formeln)

**[T] Siervo & Leva** (Gl. 3.2, S. 29 / PDF 45), Bezugsdurchmesser = Laufradaustritt D3:

```
Ku = 0.31 + 2.5e-3 · ns
D3 = 60·sqrt(2·g·H) / (pi·n_sync) · Ku          [n_sync in U/min, H in m, D3 in m]
```
mit der Definition `Ku = u/sqrt(2gH) = pi·D3·n_sync/(60·sqrt(2gH))`.
**[T]** Alternativform, ebenfalls S. 29: `D3 = 84.5 · Ku · sqrt(Hn)/n`.
**[T]** Alle weiteren Siervo-Abmessungen sind Verhältnisse zu D3 als Funktion von ns.

**[T] Thomann** (Gl. 3.4, S. 31 / PDF 47), Bezugsdurchmesser = D2a:

```
D2a = 60/(pi·n_sync) · sqrt(2·g·H / psi)        mit psi = f(ns)
```
aus `psi = 2gH/u2a^2`, `u2a = pi·D2a·n_sync`.

**[T] Akgün** (Gl. 3.6, S. 34 / PDF 50): **identische Formel** wie Thomann, mit
`psi = 1/Ku^2`. Akgüns eigene ψ-Ausgleichskurve (S. 35 / PDF 51):

```
psi(ns) = 1.386 + 0.029107·ns - 3.4529e-4·ns^2 + 1.5921e-6·ns^3
                 - 3.592e-9·ns^4 + 3.2277e-12·ns^5
```
**[T]** Bei der Datenauswertung wurde ein Ausreißer (ψ ≈ 2.75) über eine σ = 1,5-Schranke
ausgeschlossen (S. 34 / PDF 50).

**[T] Giesecke** (Gl. 3.7, S. 37 / PDF 53), Bezugsdurchmesser = D3 am Außenkranz, **direkt in nq**:

```
Ku = 0.293 + 0.0081 · nq
D3 = 60·sqrt(2·g·H)/(pi·n_sync) · (0.293 + 0.0081·nq)
```

**[F]** Das ist die einzige der vier Beziehungen, die **ohne** ns-Umrechnung und damit ohne
Wirkungsgradannahme auskommt. Für unsere Phase 1 ist Giesecke deshalb der bevorzugte Einstieg, wenn
nur eine Zahl gebraucht wird; Siervo/Leva ist der vollständigste, aber mit η = 0,90 vorbelastet
(siehe 1.4).

### 1.3 Verhältnis-Polynome (vollständig, so wie im Text)

**[T] Thomann** (Matrixschreibweise, S. 31 / PDF 47). Zeilenweise
`Wert = a0 + a1·x + a2·x^2 + a3·x^3 + a4·x^4`:

| Größe | a0 | a1 | a2 | a3 | a4 |
|---|---|---|---|---|---|
| ψ | 2,12 | 5,34e-3 | −7,51e-5 | 2,03e-7 | −1,77e-10 |
| Ds/D2a | 0,151 | 8,51e-3 | −2,91e-5 | 5,41e-8 | −4,88e-11 |
| D4/D2a | 1,054 | −6,48e-5 | −4,66e-7 | 0 | 0 |
| D2i/D2a | 0,926 | 2,30e-3 | −1,88e-5 | 2,70e-8 | 0 |
| b4/D2a | −0,062 | 2,42e-3 | −3,64e-6 | 0 | 0 |
| la/D2a | 0,413 | −3,87e-3 | 1,89e-5 | −4,01e-8 | 3,28e-11 |
| li/D2a | 0,387 | −2,05e-3 | 8,5e-6 | −1,37e-8 | 8,9e-12 |
| ρa/D2a | 1,071 | −1,57e-2 | 9,05e-5 | −2,31e-7 | 2,19e-10 |

**[T] Akgün** (S. 36 / PDF 52), `Wert = a0 + a1·x + a2·x^2`:

| Größe | a0 | a1 | a2 |
|---|---|---|---|
| D2i/D2a | 1,004 | 4,78e-4 | −5,295e-6 |
| Ds/D2a | 0,239 | 6,25e-3 | −1,27e-5 |
| b4/D2a | −0,078 | 2,46e-3 | −4,31e-6 |
| li/D2a | 0,363 | −1,32e-3 | 2,98e-6 |
| la/D2a | 0,338 | −1,73e-3 | 3,62e-6 |
| ρa/D2a | 0,514 | −3,83e-3 | 7,36e-6 |

**[T] Giesecke** (S. 38 / PDF 54), `Wert = a0 + a1·nq + a2·nq^2 + a3·nq^3 + a4·nq^4`:

| Größe | a0 | a1 | a2 | a3 | a4 |
|---|---|---|---|---|---|
| Ku | 0,293 | 8,10e-3 | 0 | 0 | 0 |
| D3/D2a | 0,341 | 1,68e-2 | −1,17e-4 | 2,12e-7 | 0 |
| D2i/D2a | 1,24 | −5,25e-3 | 0 | 0 | 0 |
| D3i/D2a | 0,248 | 1,60e-2 | −2,78e-4 | 1,88e-6 | −4,98e-9 |
| la/D2a | 0,249 | 1,33e-3 | 5,46e-5 | −5,33e-7 | −5,66e-10 |
| li/D2a | 0,313 | 4,87e-3 | −1,48e-4 | 1,92e-6 | −9,77e-9 |
| b0/D2a | −0,136 | 1,07e-2 | −7,57e-5 | 1,71e-7 | 0 |

> **[F] WICHTIGER FEHLER IM TEXT — muss beim Übernehmen korrigiert werden.**
> Die Spaltenvektoren der Thomann- und der Akgün-Matrix sind mit `[1, nq, nq², nq³, nq⁴]`
> beschriftet, die zugehörigen Diagramme (Abb. 22, S. 32; Abb. 25/26, S. 35/36) tragen aber
> **ns** als Abszisse. Zahlenprobe: Thomann-ψ mit x = ns = 50 liefert 2,22 (Diagramm: ≈ 2,2), mit
> x = ns = 400 liefert 0,70 (Diagramm: ≈ 0,7). Mit x = nq (17…120) wäre ψ praktisch konstant ≈ 2,1
> und die Polynome vierter Ordnung sinnlos. **Für Thomann und Akgün ist die Variable ns, nicht nq.**
> Die Giesecke-Matrix ist dagegen tatsächlich in nq (ihre Ku-Zeile 0,293 + 8,10e-3·nq deckt sich
> exakt mit Gl. 3.7). Wer die Tabellen ohne diese Prüfung übernimmt, baut ein um Faktor ≈ 3 falsch
> skaliertes Laufrad.

**[T] Nomenklatur der Abmessungen** (einheitliche Benennung, Abb. 30 + Liste, S. 40–41 / PDF 56–57):
Ds Laufradaustritt/Saugrohreintritt · D1a, D1i Austrittskante außen/innen · D2as kleinster
Außenkonturdurchmesser · D2a, D2i Eintrittskante außen/innen · D2m Eintrittskante bei b4/2 ·
D3 Außenkranz · D4 Leitschaufelaustrittskante · D5 Leitschaufelzapfen · D6 Leitschaufelspitze ·
D7/D8 Stützschaufel · la/li meridionale Schaufellänge außen/innen · b4 Leitschaufelhöhe ·
ρa Radius am Außenkranz · H1/H2 Laufradhöhe über/unter der Ebene b4/2.
**[T]** Tab. 3 (S. 41 / PDF 57) zeigt, welcher Anhalt welche Abmessung liefert; Fazit im Text:
„für eine vollständige Parametrisierung … ist eine **Vernetzung der Anhalte** notwendig."

### 1.4 Gültigkeitsbereiche und Streubänder

**[T] Gültigkeit.**
- Siervo/Leva: Datenbasis ausgeführte Hydrauliken **1960–1975**, **nur vertikale Bauweise**, keine
  Sonderfälle (z. B. Pumpe an der Turbinenhauptwelle) — S. 26 / PDF 42.
- Thomann-Diagramme: ns ≈ 50…400 (Abb. 22, S. 32 / PDF 48) → **[F]** nq ≈ 14…110.
- Akgün-Diagramme: ns ≈ 50…350 (Abb. 25/26, S. 35/36) → **[F]** nq ≈ 16…112.
- Giesecke-Diagramm: nq = 10…130 (Abb. 29, S. 39 / PDF 55).
- **Schaufelwinkel-Korrelationen: nur nq = 26…80** (S. 54, 56–57 / PDF 70, 72–73), darüber
  ausdrücklich unbrauchbar (die Polynome fallen bei nq > 80 zu steil ab).
- **[T] Warnung des Autors** (S. 26 / PDF 42): die Anhalte sind Jahrzehnte alt und nicht Stand der
  Technik; wer sich nur auf sie stützt, entwickelt den Meridianschnitt niemals weiter.

**[T] Streuband — der belastbarste Teil der Arbeit** (Tab. 14, S. 91 / PDF 107). Referenzhydraulik
Qopt = 750 l/s, Hnenn = 110 m, n_sync = 1500 U/min → **nq = 38,25**:

| Größe | Siervo | Thomann | Akgün | Giesecke | Referenz | Spanne |
|---|---|---|---|---|---|---|
| Ds | 351,0 | 388,2 | 336,8 | 365,5 | **340,0** | +15,3 % |
| D2a | — | 430,6 | 418,5 | 432,8 | **456,0** | +9,0 % |
| D2i | — | 410,9 | 412,5 | 449,8 | **403,0** | +11,6 % |
| b4 | 61,0 | 88,3 | 64,5 | 74,2 | **70,0** | **+44,8 %** |
| la | — | 62,4 | 76,7 | 151,1 | — | Faktor 2,4 |
| li | — | 100,4 | 103,6 | 159,8 | — | Faktor 1,6 |
| ρa | — | 42,5 | 54,2 | — | — | +27 % |

(alle in mm)

**[T]** Größte Streuung: die Leitschaufel-/Schaufeleintrittshöhe b4 mit 44,75 % zwischen Maximum und
Minimum. (Der Text vertauscht dabei die Zuordnung: er schreibt „88,3 mm (Siervo) … 61,0 mm
(Thomann)", laut Tabelle ist es umgekehrt — 88,3 mm ist Thomann, 61,0 mm ist Siervo. **[F]** Tippfehler.)

**[F] Konsequenz für Phase 1.** Das ist genau das Zahlenmaterial, das das Abnahmekriterium der
Phase 1 („Hauptabmessungen einer Referenzmaschine innerhalb der Streubänder reproduziert") operabel
macht: Bei nq ≈ 38 ist ein Streuband von ±10 % auf die Durchmesser und ±25 % auf b4 und die
meridionalen Längen **normal**. Eine Bovet-Konstruktion, die innerhalb dieser Spanne landet, ist
nicht „bestätigt", sondern lediglich nicht widerlegt. Für die Gegenüberstellung mit Bovet ist
zusätzlich zu beachten, dass Bodners Konturen keine Bovet-Konturen sind (siehe 1.6).

### 1.5 Drehzahl und Schaufelzahl

**[T] Drehzahl:** n_sync ist **Eingabegröße** (neben Q und H), keine Auswahlformel (S. 43–44 / PDF
59–60, Abb. 34 Flussdiagramm; S. 90 / PDF 106). Erwähnt, aber nicht als Auslegungsregel verwendet,
sind die Fallhöhengrenzen (S. 28 / PDF 44):
```
Lugaresi:  nq = 1168 / Hn^0.625
Siervo:    ns = 3470 / Hn^0.625
```
**[F]** Diese beiden dienen im Text nur der Gegenprüfung des ns/nq-Faktors (3470/1168 = 2,9709).
Sachlich sind sie brauchbare **obere Schnellläufigkeitsgrenzen** über der Fallhöhe und damit für
Phase 1 als Plausibilitätsschranke verwendbar. Zur Synchrondrehzahl selbst nur die qualitative
Bemerkung über Polpaarzahl/Netzfrequenz und drehzahlvariablen Betrieb (S. 23 / PDF 39).

**[T] Schaufelzahl: es gibt keine Korrelation.** z_Laufschaufel = 15 und z_Leitschaufel = 18 werden
für den Verifikationsfall **von Hand** vorgegeben (S. 91 / PDF 107); die Schaufelzahl steht im Fazit
auf der Liste der noch nicht erschlossenen Optimierungsparameter (S. 102 / PDF 118).
**[F] Das ist eine Lücke, nicht ein Ergebnis.** Für Phase 1 liefert Bodner **keinen** Anhalt
z = f(nq). Dieser Punkt der Aufgabenstellung ist in der Arbeit nicht behandelt.

**[T] Nabe:** D_Nabe = 0,3 · Ds, automatisch; AbstandNabe = 1 mm (S. 91 / PDF 107).

### 1.6 Meridiankontur — Konstruktionsprinzip

**[T]** (Kap. 4.1.2, S. 47–51 / PDF 63–67)
- **Hub-Kontur: eine Ellipse.** „dies stellt im gesamten nq-Bereich von Francis-Turbinen eine sehr
  gute Näherung dar." Mittelpunkt aus M_El_h/M_El_d, Halbachsen über D_Nabe und die
  Leitschaufel-Innenkontur. Parameterform Gl. 4.2; Ein-/Austrittspunkt über Gl. 4.3, wobei ϕ_ein
  gesetzt und ϕ_aus per Excel-Zielwertsuche aus der vorgegebenen meridionalen Länge li bestimmt wird.
- **Shroud-Kontur: ein Spline** mit 2 Fit Points und 3 Control Points; Eintrittspunkt im Abstand ρa
  vom Ellipsenmittelpunkt der Innenkontur, Austrittspunkt über eine Hilfsgerade im Abstand la
  (S. 49–50 / PDF 65–66).
- **Ein-/Austrittskante**: Splines mit 4 bzw. 7 Optimierungsparametern, Grundzuweisungen in Tab. 4
  und Tab. 5 (S. 52–53 / PDF 68–69), z. B. H125 = 0,3·b4/2, A99 = A115 = 80°.

**[F] Gegenüberstellung mit Bovet.** Bodner konstruiert **rein geometrisch** (Ellipse + Spline,
Stützpunkte aus Anhalten), Bovet konstruiert **kinematisch** (Konturen so, dass eine vorgegebene
Meridiangeschwindigkeitsverteilung entsteht). Beide sind für Phase 1 gültige Startlösungen, aber
nicht ineinander überführbar. Was aus Bodner **direkt** in unsere Phase 1 übernehmbar ist:
(a) die drei Verhältnis-Polynomsätze (nach der ns/nq-Korrektur), (b) das Streuband aus Tab. 14 als
Abnahmemaßstab, (c) D_Nabe = 0,3·Ds, (d) die Ellipse als analytische Nabenkontur-Näherung über den
ganzen Francis-nq-Bereich. Was **nicht** übernehmbar ist: Schaufelzahl, Dicke, Belastungsverteilung.

### 1.7 Schaufelwinkel — der eigentliche „Graz-Anhalt"

**[T]** (Kap. 4.2.2, S. 54–57 / PDF 70–73) Die 1D-Auslegung wird **verworfen**. Begründung im Text:
βe ließe sich aus der Hauptgleichung berechnen
```
ue = pi · n_sync · De ;   cme = Qopt/Ae ;   cue = Hopt·etaT·g/ue ;   beta_e = arctan( cme/(ue - cue) )
```
(Ae = Kegelstumpf-Mantelfläche, mittlerer Stromfaden bei 50 % Schaufelhöhe), βa aber wurde „nicht in
der Vorauslegung berechnet", und die reine Vorgabe von Ein-/Austrittswinkel liefert „eine sehr grobe
Annäherung an eine 3D-Laufschaufelkontur".

**[T] Stattdessen: Regression über eine bestehende Institutsserie.** Die am HFM entwickelte
Francis-Turbinenserie mit sechs Entwürfen nq = 26/32/42/50/66/80 wurde aus den vorhandenen
ANSYS-Workbench-Modellen ausgelesen (Tab. 6, S. 55 / PDF 71):

| | nq=26 | 32 | 42 | 50 | 66 | 80 |
|---|---|---|---|---|---|---|
| βe Hub / Mitte / Shroud | 89,7 / 92,0 / 95,7 | 85,2 / 87,1 / 89,1 | 73,3 / 74,3 / 77,1 | 73,5 / 72,8 / 73,7 | 65,0 / 67,0 / 69,3 | 57,5 / 56,9 / 56,9 |
| βa Hub / Mitte / Shroud | 22,6 / 17,5 / 10,9 | 19,9 / 17,0 / 11,7 | 22,0 / 17,6 / 14,6 | 31,0 / 22,5 / 14,9 | 23,9 / 19,1 / 15,6 | 29,8 / 21,6 / 17,4 |

**[T]** Daraus **25 Polynomgleichungen** (5 Stromfäden × 5 Stationen bei 0 %, 22,5 %, 50 %, 77,5 %,
100 % relativer Schaufellänge), β(nq) je Station. Beispiel Vorderkante L = 0 % (S. 57 / PDF 73):
```
Span 0,00 (Shroud): beta = 150.53 - 3.5813·nq + 0.056401·nq^2 - 3.2746e-4·nq^3   R^2=0.9878
Span 0,25        : beta = 158.44 - 4.0961·nq + 0.066982·nq^2 - 3.9502e-4·nq^3   R^2=0.9858
Span 0,50        : beta = 173.67 - 4.9021·nq + 0.081427·nq^2 - 4.7974e-4·nq^3   R^2=0.9900
Span 0,75        : beta = 192.04 - 5.9846·nq + 0.10233·nq^2  - 6.0891e-4·nq^3   R^2=0.9910
Span 1,00 (Hub)  : beta = 189.38 - 5.6837·nq + 0.096295·nq^2 - 5.7406e-4·nq^3   R^2=0.9947
```
**[T]** Der β-Verlauf wird im DesignModeler als Spline über 5 Fit Points hinterlegt; der
Umschlingungswinkel θ **kann bei dieser Definition nicht vorgegeben werden** (S. 55–56 / PDF 71–72).
**[T]** Ergebnis für den Verifikationsfall (nq = 38,25), Tab. 15, S. 92 / PDF 108:
βe = 77,7 / 77,6 / 78,4 / 78,8 / 80,7 °, βa = 28,6 / 23,6 / 20,4 / 17,0 / 13,6 ° (Shroud → Hub).

**[F] Das ist der interessanteste methodische Befund der Arbeit — und ein Argument für unser
Projekt.** Die Graz-Praxis 2013 legt die Schaufel **nicht** aus, sie **interpoliert** sie aus sechs
Altentwürfen. Deshalb (i) gilt sie nur für nq = 26…80, (ii) kann der Umschlingungswinkel nicht
vorgegeben werden, (iii) ist die Belastungsverteilung r·cu überhaupt keine Entwurfsgröße. Genau
diese drei Punkte hebt das Inversverfahren auf. Umgekehrt ist Tab. 6 für uns ein brauchbarer
**Plausibilitätsdatensatz**: eine invers entworfene Francis-Schaufel bei nq ≈ 40 sollte βe ≈ 73…77°
und βa ≈ 15…22° liefern. **[F]** Für axiale/diagonale Laufräder (unser Zielbereich) ist die Serie
wertlos, da nq ≤ 80.

### 1.8 Leitschaufel und Saugrohr (Randnotiz)

**[T]** Leitschaufellänge und -winkel folgen aus der geforderten Überdeckung Δl% bei geschlossenem
Leitapparat (Gl. 4.7–4.10, S. 62–63 / PDF 78–79):
```
alpha = 360/z_Le ;  R_Spitzen = D5+Ab / cos(alpha/2)
l_Le  = 2·R·sin(alpha/2)·(1 + delta_l%)
beta_Le = 90 - arccos( (D6+Ab - D4/2 - 2·Abst) / l_Le )
```
**[T]** Saugrohr nach Siervo; zusätzlich eine vereinfachte Variante mit durchgehend kreisförmigem
Querschnitt für Kleinwasserkraft, Flächenverlauf nach Mochkaai [37] (S. 63–65 / PDF 79–81), Tab. 8/9
mit Zahlenwerten.

---

## 2. Schnellläufigkeitsdefinition

**[T]** Kap. 2.2.4, S. 13 / PDF 29. Verwendet werden **nq** (durchgehend) und **ns** (weil die alten
Anhalte darauf beruhen). Dimensionslose Geschwindigkeiten Ku, Kc, Förderziffer φ, Druckziffer ψ
werden zusätzlich definiert (S. 14 / PDF 30).

```
(2.11)   nq = n · sqrt(Q_opt) / H_nenn^(3/4)
(2.12)   ns = n · sqrt(P_Turb) / H^(5/4)
(2.13)   phi = cm/u = Q/(A·u)
(2.14)   psi = 2·Y/u^2 = 2·g·H/u^2
         Ku  = u/sqrt(2gH)  ,  Kc = c/sqrt(2gH)
```

**[T] Beide sind dimensionsbehaftet**: n in U/min, Q in m³/s, H in m; bei ns die Leistung in kW
(S. 33–34 / PDF 49–50 bei Akgün explizit gemacht). Nachweis über Gl. 6.1 (S. 91 / PDF 107):
nq = 1500·√0,75/110^0,75 = 38,25.

**[T] Nachteil von ns** ausdrücklich benannt (S. 13, 25, 28 / PDF 29, 41, 44): in P_Turb steckt
η_Turb, das für jede Maschine anders ist; außerdem ist bei den Anhalten unklar, ob sich P auf Qmax
oder Qopt bezieht. Für Siervo wurde **Qopt und η = 0,90** angenommen (S. 28 / PDF 44), begründet mit
dem Alter der Anhalte und dem Argument, dass ein kleineres ns eine kompaktere Turbine liefert.

**[T] Umrechnungen** (die Fehlerquelle Nr. 1 — jeder Anhalt hat seinen eigenen Faktor):

| Anhalt | Faktor | Stelle |
|---|---|---|
| Siervo & Leva (η = 0,90) | **ns = 2,971 · nq** | Gl. 3.1, S. 28 / PDF 44 |
| Thomann | **ns = 3,652 · nq** | Gl. 3.3, S. 30 / PDF 46 |
| Akgün | **ns = 3,1209 · nq** | Gl. 3.5, S. 34 / PDF 50 |
| Giesecke | keine (direkt nq) | S. 37 / PDF 53 |

**[T]** Herleitung des Siervo-Faktors, S. 28 / PDF 44: `ns = sqrt(rho·g)·sqrt(eta_T)·nq`.
**[T]** Gegenprüfung über Lugaresi, der Siervo bereits in nq umgerechnet zitiert: 3470/1168 = 2,97089
— deckungsgleich.

**[F] Aufschlüsselung der drei Faktoren (steht nicht im Text, ist aber für die Übernahme nötig):**
- Allgemein gilt `ns/nq = sqrt(rho·g/1000)·sqrt(eta) = 3,132·sqrt(eta)` bei P in kW.
- Akgün 3,1209 ≈ 3,132 → **η = 1** (kein Wirkungsgrad, P = ρgQH/1000).
- Siervo 2,971 = 3,132·√0,90 → **η = 0,90**, wie im Text angegeben.
- Thomann 3,652 lässt sich mit **keinem** η ≤ 1 erklären (es wäre η = 1,36). Aber:
  `sqrt(9,81/0,7355) = 3,6519` — d. h. **Thomanns ns ist in metrischen Pferdestärken (1 PS =
  0,7355 kW) definiert, mit η = 1.** Wer Thomanns Kurven mit einem kW-basierten ns anspricht, liegt
  um Faktor 3,652/3,132 = 1,166 daneben. Das steht so nirgends in der Arbeit und ist eine reale Falle.

**[F] Anschluss an die Referenzimplementierung.** Der Fahrplan nennt
`nq_ref = omega·sqrt(Q/pi)/(2gH)^(3/4)` (dimensionslos, ω in rad/s). Umrechnung:
```
nq_Bodner = (60/(2·pi)) · sqrt(pi) · (2g)^(3/4) · nq_ref
          = 9,5493 · 1,7725 · 9,3230 · nq_ref
          = 157,8 · nq_ref
```
Kontrolle: Bodners Verifikationsfall nq = 38,25 → **nq_ref = 0,2424**.
Zum gängigen dimensionslosen ω_s = ω·√Q/(gH)^{3/4}:
```
nq_Bodner = 52,95 · omega_s ;   nq_ref = omega_s / 2,981
```
Der Bodner-Gültigkeitsbereich nq = 26…80 entspricht damit **nq_ref = 0,165…0,507** bzw.
ω_s = 0,49…1,51. **Diese Umrechnung gehört als Konstante in unseren Code, nicht in eine Notiz.**

**[T]** ν und ω_s werden **nicht** verwendet. Die Kennziffernliste der Arbeit (S. 13–14 / PDF 29–30)
enthält ausschließlich nq, ns, Ku, Kc, φ, ψ. Eine dimensionslose Schnellläufigkeit kommt in der
gesamten Arbeit nicht vor.

---

## 3. Profile

> **Der Fahrplan (Phase 5) ist an dieser Stelle zu korrigieren.**

**[T]** Kap. 4.2.3, S. 57–60 / PDF 73–76:
- „Für die Schaufelprofile war aus der HFM-Francis-Turbinenserie bekannt, dass sich **4-ziffrige
  NACA-Profile** hervorragend für Francis-Turbinenschaufeln eignen." Keine engere Angabe.
- Dickenverteilung = die klassische NACA-4-Ziffern-Formel (Gl. 4.4, S. 58 / PDF 74):
```
±yt = (t/0.2) · ( 0.2969·sqrt(x) - 0.1260·x - 0.3516·x^2 + 0.2846·x^3 - 0.1015·x^4 )
0 <= x <= p :  yc = (m/p^2)·(2·p·x - x^2)
p <= x <= c :  yc = (m/(1-p)^2)·((1-2p) + 2·p·x - x^2)
xU = x - yt·sin(theta) ;  yU = yc + yt·cos(theta)
xL = x + yt·sin(theta) ;  yL = yc - yt·cos(theta)      mit theta = arctan(dyc/dx)
```
- **[T] m = 0 wird gesetzt.** Begründung wörtlich: im DesignModeler ist bei der Definitionsart
  *Camberline/Thickness* nur der obere Spline zu definieren, „die Unterseite des Profils wird durch
  Spiegeln erzeugt. Damit ist auch die Mittellinie gleich der Spiegelachse und der Parameter m …
  bedarf keiner Definition, bzw. ist 0 zu setzen."
- **[T]** 30 Punkte je Profil, Verdichtung an der Nase über eine Kosinusverteilung (Gl. 4.6):
  `x(n) = 1 - cos( (pi/180)·(n-1)·(90/29) )`, 1 ≤ n ≤ 30.
- **[T] Einstellungen der Laufschaufel** (Tab. 7, S. 60 / PDF 76): Blade Design Mode
  *Camberline/Thickness*; **Number of Layers = 5**; Blade Extension 2 %; **Shroud Tip Clearance =
  None**; Leading Edge Type *Ellipse* mit **Ellipse Ratio at Hub = 2** und **at Shroud = 2**;
  Trailing Edge *Square*.

**Antwort auf die vier gestellten Fragen:**

1. **Profilfamilie:** **[T]** 4-ziffrige NACA, mit m = 0 also **symmetrische NACA-00xx**.
   **NACA-0006 wird in der gesamten Arbeit nicht genannt** (Volltextsuche „0006": nur Zufallstreffer
   in Polynomkoeffizienten). Abb. 45 (S. 58 / PDF 74) zeigt als reine Illustration ein **NACA 6321**.
   → **[F] Die Fahrplan-Aussage „für Francis wurde in der Graz-Praxis NACA-0006 verwendet, siehe
   Bodner" ist durch diese Quelle nicht belegt.** Belegt ist: symmetrische 4-Ziffern-NACA-Profile,
   Dickenverhältnis frei. Die Formulierung sollte auf „symmetrische NACA-4-Ziffern-Profile
   (NACA-00xx), Dicke frei gewählt" geändert werden; NACA-0006 muss aus einer anderen Quelle stammen
   oder ist eine Verwechslung.
2. **Dickenverteilung:** **[T]** Standard-NACA-4-Ziffern-Polynom, siehe oben.
   **[F]** Der Koeffizient +0,2846 statt des üblichen +0,2843 (bzw. −0,1036 statt −0,1015 für die
   geschlossene Hinterkante) ist eine Variante — Vorsicht bei einem 1:1-Vergleich unserer Profile.
3. **Wie die Dicke auf die Mittelfläche kommt:** **[T] Nicht explizit gesagt.** **[F]** Aus dem
   Verfahren folgt: die Dicke wird **schichtweise** auf jedem der 5 Stromfäden (Layer) aufgetragen,
   symmetrisch beidseits der Mittellinie, über die BladeGen-Betriebsart *Camberline/Thickness*. Weil
   m = 0 gesetzt und gespiegelt wird, ist die Mittellinie exakt die Symmetrieachse. Es ist **keine
   Dicke normal zur 3D-Mittelfläche** im Sinne des Zangeneh-Verfahrens; die Richtung ergibt sich aus
   der BladeGen-Konvention innerhalb der Stromfläche. **Ein Vergleich mit unserem `t_n`
   (normal zur Mittelfläche) ist deshalb nur näherungsweise möglich** und weicht mit wachsender
   Umschlingung und Meridiankrümmung ab.
4. **Dickenverhältnisse an Nabe und Kranz:** **[T] werden nicht angegeben.** Kein t/l-Wert, kein
   Verhältnis Nabe:Kranz, keine spannweitige Dickenverteilung. Stattdessen zwei Einschränkungen:
   - **[T]** die Dicke kann im DesignModeler-AddIn nur in **Millimetern**, nicht in % der
     Schaufellänge hinterlegt werden — deshalb muss erst der Meridianschnitt erzeugt, dann die
     Schaufellänge in mm nach Excel zurückgetragen werden (S. 59 / PDF 75). Bricht die Automatik.
   - **[T]** im Endeffekt wurde die Excel-NACA-Berechnung **nicht** verwendet: die Dicke wurde als
     **Bézier-Kurve über 4 Stützpunkte** direkt im DesignModeler gesetzt, manuell (Abb. 47, S. 59 /
     PDF 75), und im Verifikationsfall „nicht in Excel berechnet, sondern im DesignModeler und über
     das Parameterset direkt definiert" (S. 92 / PDF 108).
   - **[T]** Start- und Endpunkte liegen bewusst **nicht** bei y = 0, sonst ist keine Regeneration
     möglich (Rundung der Nase, Abschluss der Hinterkante).
   **[F] Fazit:** Bodner liefert für unsere Phase 5 **keine** Dickenvorgabe, nur die Bestätigung, dass
   symmetrische NACA-4-Ziffern-Profile in der Graz-Praxis üblich sind, plus die Warnung, dass Nase
   und Hinterkante die numerisch heikelste Stelle sind. „Profildicke und Form insbesondere bei der
   Laufschaufel" steht im Fazit auf der Liste des Unerledigten (S. 102 / PDF 118).

---

## 4. Kavitationsbewertung — das p_histo-Kriterium

### 4.1 σ-Definitionen

**[T]** Kap. 2.2.5 (S. 15–16 / PDF 31–32) und Kap. 5.3.3 (S. 87 / PDF 103):
```
(2.15)   NPSH        = (p_tot,s - p_D)/(rho·g)
(2.16)   NPSH_A      = (p_abs2 - p_va)/(rho2·g2) + v2^2/(2·g2) - (z_r - z_2)      [IEC 60193]
(2.17)   sigma_Th    = NPSH / H_def
(2.18)   sigma_Anlage= [ (p_atm - p_va)/(rho2·g2) + Zs ] / H_def
(5.17)   sigma_Anlage= [ (p_atm - p_va)/(rho·g)  + Hs ] / H_def
(5.18)   sigma_Turbine = [ (p_tot,SR,aus - p_Schaufel)/(rho·g) ] / H_def
         Betriebsbedingung:  NPSH_A > NPSH_T   bzw.   sigma_Anlage > sigma_Turbine
```
**[T] IEC 60193 [6]** wird für **NPSH_A** (Gl. 2.16) und die zugehörige Definitionsskizze (Abb. 9,
S. 16 / PDF 32) zitiert — also für die **anlagenseitige** Definition. Das p_histo-Kriterium selbst
ist **nicht** IEC, sondern Hauspraxis.
**[T]** H_def stammt aus Gl. 5.12 (S. 86 / PDF 102), ist also die in der CFD tatsächlich umgesetzte
Fallhöhe, nicht die Nennfallhöhe.

### 4.2 Das Histogramm-Kriterium, genau

**[T]** S. 87 / PDF 103, wörtlich sinngemäß: Normalerweise wird p_Schaufel am Prüfstand gemessen. In
der CFD-Rechnung ist das nicht möglich; dort treten durchaus negative Drücke auf, „diese negativen
Drücke liegen jedoch nur an sehr wenigen Gitterzellen an der Schaufel vor". **Anstatt den kleinsten
Druck** in Gl. 5.18 einzusetzen, nimmt man den Druck aus einer Histogramm-Auswertung:

> **p_histo,0.005 ist jener Druck, der an 0,5 % der gesamten Schaufelfläche angreift. Alle Drücke
> (auch die negativen), die unter diesem Wert liegen, werden nicht berücksichtigt.**

**[T] Bildung des Histogramms** (Abb. 70, S. 88 / PDF 104): auf der Ordinate der Druck p [Pa], auf
der Abszisse die Fläche in % (0…1,0), d. h. eine **kumulative Flächenverteilung des Wanddrucks über
alle Schaufeloberflächenzellen**; p_histo,x ist das **x-Quantil** dieser Verteilung. Die Vergrößerung
im Bereich A < 0,02 zeigt die negativen Drücke. Praktisch: alle Zellendrücke der Laufschaufel
ausschreiben und über die Histogrammkurve auswerten.

**[T] Grenzwert / Kriterium** (S. 97 / PDF 113): Mit p_histo,0.01 wäre die gerechnete Hydraulik „in
Ordnung" (kavitationssicher bis Q = 880 l/s). „Die Erfahrung zeigt jedoch, dass für Francis-Turbinen
das Kriterium **p_histo,0.005** zu verwenden ist (vgl. [42])" — Referenz [42] = **Benigni, H.;
Jaberg, H.; Schiffer, J.: *Numerical Simulation of a Francis Runner and Comparison With Test Rig
Results*, 2008, HFM TU Graz**. Mit p_histo,0.005 läuft die Turbine „im Wirkungsgradoptimum bereits
nicht mehr kavitationsfrei".

**[T] Zahlenwerte** (Tab. 18, S. 97 / PDF 113; H_eff ≈ 110,4 m):

| Q [m³/s] | σ (2 %) | σ (1 %) | σ (0,5 %) |
|---|---|---|---|
| 1,081 | 0,096 | 0,099 | 0,120 |
| 1,021 | 0,091 | 0,093 | 0,108 |
| 0,950 | 0,078 | 0,079 | 0,089 |
| 0,883 | 0,069 | 0,070 | 0,076 |
| 0,803 | 0,058 | 0,059 | 0,063 |
| 0,720 | 0,045 | 0,046 | 0,050 |
| 0,637 | 0,037 | 0,038 | 0,043 |
| 0,541 | 0,032 | 0,032 | 0,038 |

**[T]** Die Referenzhydraulik ist kavitationstechnisch **schlechter**: sie beginnt bei Q ≈ 0,78 m³/s
zu kavitieren, also **vor** Erreichen des vorgegebenen Qmax = 825 l/s (S. 97–98 / PDF 113–114).
**[T]** Die Auswertung **kann nicht in das Auslegungstool integriert werden** und muss nach der
CFD-Rechnung manuell erfolgen (S. 87 / PDF 103).
**[T]** Qualitative Bestätigung: Niederdruckgebiete saugseitig nahe der Hinterkante, deckt sich mit
Erfahrungswerten aus Kumar & Saini [43] (S. 98 / PDF 114).

> **[F] Notationsinkonsistenz — beim Zitieren beachten.** Drei Schreibweisen für dieselben drei Fälle:
> Text S. 97 schreibt „p_histo,0.002, p_histo,0.001 und p_histo,0.0005", Tab. 18 überschreibt die
> Spalten mit „2 %, 1 %, 0,5 %", die Legende von Abb. 77 nennt „p_histo,0.02 / 0.01 / 0.005".
> Konsistent mit der Definition auf S. 87 (0,005 ↔ 0,5 %) ist **nur** die Lesart
> **p_histo,x mit x = Flächenanteil**, also 0,02 / 0,01 / 0,005 = 2 % / 1 % / 0,5 %. Die Angabe im
> Text auf S. 97 ist um Faktor 10 falsch.

### 4.3 Verhältnis zur klassischen σ-Bewertung über Saugspitzen

**[T]** Das Kriterium ist **explizit** als Ersatz für „den kleinsten Druck" formuliert.
**[F]** Damit ist p_histo ein **flächengefiltertes Saugspitzenkriterium**: es ist genau die
klassische σ-Bewertung, nur mit dem Minimum ersetzt durch ein Flächenquantil. Vorteil:
netzunabhängig gegenüber einzelnen Ausreißerzellen und gegenüber der bekannten Vorderkanten-
singularität. Nachteil: der Grenzwert x ist ein **kalibrierter, netz- und diskretisierungsabhängiger
Erfahrungswert** ohne physikalische Bedeutung; „σ" ist damit **kein** Maschinenkennwert im Sinne von
IEC 60193, sondern eine institutseigene, an Prüfstandsdaten kalibrierte Größe. Wer das Kriterium
übernimmt, muss die Kalibrierung mit übernehmen — dieselbe Auflösungsklasse (hier ~214 k Knoten im
Laufrad), dieselbe Wandbehandlung, dieselbe Definition von H_def.

**[F] Verwertbar für Phase 6: ja, und es passt zum Fahrplan-Befund Nr. 7 aus Phase 0.** Der
Fahrplan hält fest, dass σ nicht aus der Druckverteilung des Inversverfahrens abgeleitet werden
darf, sondern aus der CFD kommen muss. p_histo ist genau das passende Auswerteverfahren dafür. Zwei
konkrete Übernahmen: (a) σ_Turbine über das 0,5-%-Flächenquantil des Schaufelwanddrucks,
(b) σ(Q)-Verlauf gegen σ_Anlage auftragen und den Schnittpunkt als Kavitationsgrenze des
Betriebsbereichs melden (Abb. 77, S. 97 / PDF 113 ist die Vorlage). **Zu ergänzen ist die
Netzkonvergenzprüfung des Quantils** — die fehlt bei Bodner.

---

## 5. Verlustmodell und Wirkungsgrad

> **Es gibt kein Verlustmodell.** Alle Verluste kommen aus der CFD-Rechnung als
> Totaldruckdifferenzen. Für Phase 6 ist die Arbeit daher **nur als Bilanzierungsschema** verwertbar,
> nicht als Vorhersagemodell.

**[T]** Kap. 5.3.3, S. 86–87 / PDF 102–103:
```
(5.11)  eta_ges = M_Laufrad·omega / (rho·g·Q·H_def)
(5.12)  H_def   = [ p_tot,ein - ( p_stat,aus + (rho/2)·(Q/A_aus)^2 ) ] / (rho·g)
(5.13)  eta_ges = 1 - sum(H_V)/H_def = 1 - (H_V,Le + H_V,La + H_V,Sr)/H_def
(5.14)  H_V,Le  = ( p_tot,Le,ein - p_tot,Le,aus ) / (rho·g)
(5.15)  H_V,La  = ( p_tot,La,ein - p_tot,La,aus ) / (rho·g) - M_Laufrad·omega/(rho·g·Q)
(5.16)  H_V,Sr  = ( p_tot,Sr,ein - p_tot,Sr,aus ) / (rho·g)
```
**[T]** Die Drücke werden **an den definierten CFX-Interfaces** ausgelesen; die Gleichungen sind in
CFX hinterlegt und laufen bei jeder Rechnung mit.

**Bilanziert werden also genau drei Anteile: Leitapparat, Laufrad, Saugrohr.**

**Was ausdrücklich NICHT vorkommt** (Volltextsuche über die gesamte Arbeit):
- **Gitter-/Profilverluste** (Scholz, AGARD, Umlenkfähigkeit, Ablösekriterien): kommt nicht vor.
- **Spaltverluste:** kommen nicht vor; im CFX-Setup ist **Shroud Tip Clearance = None**
  (Tab. 7, S. 60 / PDF 76). Bei Francis vertretbar, für unsere Kaplan-Anwendung nicht.
- **Radseitenreibung / Scheibenreibung:** kommt nicht vor.
- **Austrittsverlust** als eigener Posten: kommt nicht vor (steckt in H_V,Sr und in H_def).
- **Denton (Loss Mechanisms in Turbomachines):** nicht zitiert, nicht verwendet.
- **Spiralgehäuse und Stützschaufeln:** nicht im Rechenmodell. Das vereinfachte Modell besteht aus
  Guidevane + Runner + Connector + Drafttube (Tab. 11, S. 84 / PDF 100). Der Gesamtwirkungsgrad ist
  damit **kein Maschinenwirkungsgrad** (mechanische und Generatorverluste ebenfalls nicht enthalten).

**[T] Wichtiger Vorbehalt des Autors** (S. 95–96 / PDF 111–112): Die über die Totaldrücke am
Saugrohr ermittelten Verluste sind im **Teillastbereich nicht dem Saugrohr allein** zuzuordnen — die
nicht drallfreie Abströmung aus dem Laufrad verursacht sie und müsste korrekterweise teilweise dem
Laufrad zugerechnet werden. Im **Überlastbereich** dagegen (Ablösungen im Saugrohr selbst) sind sie
dem Saugrohr zuzuordnen.
**[F] Genau dieser Punkt macht die Aufsplittung als Zielgröße einer Optimierung untauglich** — eine
Optimierung auf „minimalen Saugrohrverlust" würde in Teillast das falsche Bauteil bestrafen.

**[T] Ergebnisse** (Tab. 17, S. 94 / PDF 110; Abb. 74/75, S. 95 / PDF 111):

| GV-Winkel [°] | H_eff [m] | Q [m³/s] | η [–] | P [W] | H_V,Le | H_V,La | H_V,Sr |
|---|---|---|---|---|---|---|---|
| 27,7 | 110,48 | 1,0807 | 0,9035 | 1 055 000 | 1,075 | 2,783 | 5,590 |
| 25,7 | 110,47 | 1,0208 | 0,9187 | 1 013 200 | 1,197 | 2,535 | 4,324 |
| 23,7 | 110,44 | 0,9499 | 0,9284 | 952 570 | 1,255 | 2,163 | 3,875 |
| **21,7** | 110,42 | **0,8833** | **0,9313** | 888 420 | 1,484 | 2,179 | 3,499 |
| 19,7 | 110,35 | 0,8034 | 0,9279 | 804 660 | 1,682 | 2,104 | 3,656 |
| 17,7 | 110,30 | 0,7198 | 0,9171 | 712 160 | 1,952 | 2,006 | 4,527 |
| 15,7 | 110,32 | 0,6374 | 0,9001 | 619 070 | 2,483 | 2,031 | 5,522 |
| 13,7 | 110,29 | 0,5411 | 0,8803 | 513 780 | 2,602 | 2,335 | 7,152 |

(Verlusthöhen in m)

**[T]** η_max ≈ 93,1 % bei Q ≈ 0,88 m³/s, das sind ca. 20 % über dem angestrebten Qopt = 0,75 m³/s.
Referenzhydraulik: η_max = 94,6 % bei Qopt = 0,94 m³/s. Das Saugrohr kostet **selbst im Optimum
ca. 3,5 Prozentpunkte**; mit einem angepassten Saugrohr wären 2–2,5 Prozentpunkte zu gewinnen
(S. 94–95 / PDF 110–111).
**[T]** BladeLoading (Abb. 76, S. 96 / PDF 112): Druckabbau von Vorder- zu Hinterkante „nahezu
linear"; leichte Druckschwankungen am Eintritt durch die bewusst rund ausgeführte Eintrittskante.
**[T]** Zuströmung im Optimum stoßfrei (Abb. 78, S. 98 / PDF 114).

**[F] Verwertbar für Phase 6?** Teilweise, und zwar in dieser Abgrenzung:
- **Ja** — als Auswerteschema für die CFD-Nachrechnung: Gl. 5.11–5.16 sind unmittelbar auf
  OpenFOAM übertragbar (Totaldrücke an den Interfaces, Moment am Laufrad), inklusive der doppelten
  Wirkungsgradberechnung als Konsistenzprüfung (Gl. 5.11 gegen Gl. 5.13 — **[F]** eine sehr billige
  und sehr wirksame Assertion, die wir übernehmen sollten).
- **Ja** — als Zielmarke: „Saugrohr kostet 3,5 %-Punkte" zeigt, wo bei Kleinwasserkraft die Verluste
  wirklich sitzen. Für unsere axialen Maschinen mit hohem cu-Restdrall ist das noch relevanter.
- **Nein** — für alles, was der Fahrplan unter Phase 6 als Verlustmodell nennt
  (Scholz/AGARD-Gitterverluste, Denton, Spalt- und Nabenverluste). Diese Modelle sind bei Bodner
  nicht vorhanden. Das Verlustmodell der Phase 6 muss aus anderen Quellen kommen.
- **Kennfeld:** Die η(Q)-Kurve bei H = const. wird berechnet, ein **Kennfeld im Sinne eines
  Muscheldiagramms nicht**. Die Wörter „Kennfeld" und „Muschel" kommen in der Arbeit nicht vor.

---

## 6. Werkzeugkette und Optimierung

### 6.1 Aufbau und Datenfluss

**[T]** Kap. 3.2 und Kap. 5 (S. 42–44, 79–89 / PDF 58–60, 95–105), Gesamtschema Abb. 72 (S. 89 /
PDF 105):

```
Eingabe: Q, H, n_sync  (+ z_La, z_Le, Nabenparameter, Saugrohr-Ausdehnung)
   |
[Microsoft Excel]  -- Vorauslegung: ein Tabellenblatt je Anhalt (Siervo/Thomann/Akgun/Giesecke)
   |                  + je Bauteil (Laufrad, Leitschaufel, Saugrohr, Profil), Haupttabelle "Eingabe"
   |                  mit Meridianschnitt-Voransicht; Zielwertsuche per Makro fuer phi_aus
   v  (benannte Zellen -> Workbench-Parameterpool)
[ANSYS Workbench Parameterpool]
   v
[DesignModeler]  Meridianschnitt-Sketch (Ellipse Hub / Spline Shroud), separater Sketch fuer
   |             Ein-/Austrittskante; BladeGen-AddIn fuer Laufschaufel (5 Layer) und
   |             Leitschaufel (1 Layer); Saugrohr als Volumengeometrie
   v
[TurboGrid]  Leitschaufel + Laufschaufel, "ATM Optimized"-Topologie
[Meshing]    Connector-Block und Saugrohr: SweepMesh + Edge Sizing + Inflation
   v
[CFX-Pre]  Zusammenbau: Interfaces StI / FRI / RP / PC; RB: p_tot am Leitschaufeleintritt
   |        (aus H), Anstroemwinkel optimal, p_stat = 1 bar am Saugrohraustritt; SST
   v
[CFX-Solver]  High Resolution, Turbulence First Order, max. 500 Iter.,
   |           Physical Timescale = 1/omega, RMS-Ziel 1e-5
   v
[CFX-Post]  eta, H_def, Q, P_mech, M, H_V,Le/La/Sr  (Gl. 5.11-5.16)
   v
[Response Surface]  Tabelle von Leitschaufel-Drehwinkeln -> Kennlinie eta(Q)
   v
manuell nachgelagert: p_histo-Histogramm -> sigma_Turbine
```

**[T] Geometrieübergabe an CFD:** kein Dateiformat, sondern **prozessintern** — DesignModeler →
TurboGrid → CFX innerhalb der Workbench über den Parameterpool. **[T]** Das Modell ist „dynamisch":
Änderung von Q, H, n_sync in Excel löst einen **vollständigen Neuaufbau** bis zur Auswertung aus
(S. 45 / PDF 61).

**[T] Interfaces** (Tab. 11, S. 84 / PDF 100): Guidevane→Runner = Stage Interface (Automatic);
Runner→Connector = Frozen Rotor; Connector→Drafttube = Frozen Rotor mit **Pitch Change 90→360°**
(der Connector deckt nur ein Viertel ab); je Bauteil Rotational Periodicity mit 1/z_Le, 1/z_La bzw. 4.

**[T] Vernetzung** (Kap. 5.2, S. 79–82 / PDF 95–98; Tab. 16, S. 93 / PDF 109):
- Leitschaufel: Target Passage Mesh Size, n = 20 000 Knoten; Wandelemente über die y+-Methode mit
  **Re = 5·10⁶** vorgegeben.
- Laufschaufel: Target Passage Mesh Size, n = 200 000 Knoten; ATM Optimized mit Zwischenlayern.
- Netzgrößen: Leitapparat 54 796 Knoten / 47 801 Elemente; Laufrad 214 148 / 199 860;
  Connector 34 249 / 31 752; Saugrohr 56 875 / 54 540; **Gesamt 360 068 / 333 953** (Mittelwerte über
  alle Leitschaufelstellungen, da bei jeder Stellung neu vernetzt wird).

**[T] Zielgrößen:** η_Turb, Q, H_eff, P_mech (aufgezeichnet im Response-Surface-Modul), zusätzlich
H_V je Bauteil, BladeLoading, σ.

### 6.2 Optimierung — was tatsächlich da ist

**[T]** Das Modul heißt „Response Surface", wird aber **nur als Batch-Tabelle über einen einzigen
Parameter** (Leitschaufel-Drehwinkel, 8 Betriebspunkte) benutzt, um die η(Q)-Kennlinie zu erzeugen
(S. 88–89 / PDF 104–105).
**[T] Es wird keine Optimierung durchgeführt.** Optimierung erscheint ausschließlich im Fazit als
Ausblick, mit der Liste der Ansatzpunkte (S. 101–102 / PDF 117–118): Meridianschnitt-Abmaße
(Vernetzung mehrerer Anhalte), Schaufelwinkel, Profildicke und -form, Saugrohrgeometrie,
Schaufelanzahl. Ebenfalls Ausblick: das Tool durch **Neueinspielen von Ausgleichskurven für die
Schaufelwinkel „trainieren"**.
**[F] Es gibt also weder DOE noch Surrogatmodell noch Optimierer.** Punkt 6 der Aufgabenstellung ist
in dieser Hinsicht in der Arbeit nicht behandelt.

**[T] Dokumentierte Brüche in der Automatisierung** — für unsere Phasen 7/9 die wertvollste
Information, weil es die Stellen sind, an denen eine Kette dieser Art real reißt:
1. **Profildicke** nur in mm hinterlegbar → Meridianschnitt muss erst existieren, Schaufellänge
   von Hand nach Excel zurück; die Laufschaufel ist **nicht in einem Regenerationsdurchlauf**
   erzeugbar (S. 59 / PDF 75).
2. **σ-Auswertung** nicht integrierbar, manuelle Nachbearbeitung (S. 87 / PDF 103).
3. **Ein-/Austrittskanten-Splines** müssen bei jeder Neuauslegung „optisch" leicht nachgezogen
   werden (S. 93 / PDF 109); zwei Austrittswinkel mussten korrigiert werden, weil ein „s-Schlag" am
   Schaufelaustritt entstand.
4. Bei jedem Betriebspunkt wird **das gesamte Projekt neu aufgebaut**, auch unveränderte Komponenten
   — „nur zusätzlicher Rechen- und Zeitaufwand" (S. 88–89 / PDF 104–105).
5. **Zwangsbedingungen als Sackgasse:** Modellreihe I (v1.0–v2.4) wollte möglichst viel über
   geometrische Zwangsbedingungen im DesignModeler lösen; wörtlich „erwies sich nachträglich als
   **Fehlentscheidung**", weil die Verschachtelung der Bedingungen die Fehleranfälligkeit hochtrieb.
   Modellreihe II berechnet stattdessen **Koordinaten in Excel** und verbindet vorgegebene Punkte
   (S. 45–47 / PDF 61–63). Splines lassen sich im DesignModeler ohnehin nicht widerspruchsfrei mit
   Zwangsbedingungen binden (S. 50 / PDF 66).

**[F] Übertrag auf unsere Phasen 7 und 9.** Vier direkt übernehmbare Lehren:
- **Geometrie parametrisch als Koordinaten führen, nicht als CAD-Zwangsbedingungen.** Genau das tut
  unsere `.rtzt`-Kette bereits — Bodners Modellreihe-I-Scheitern ist die empirische Begründung dafür.
- **Kein Voll-Neuaufbau pro Betriebspunkt.** Das Netz muss von der Betriebspunktvariation entkoppelt
  sein (bei uns: eine Geometrie, mehrere Leitapparatstellungen bzw. Randbedingungen).
- **Alle Bewertungsgrößen in die automatisierte Auswertung, auch σ.** Bodners manuelle
  p_histo-Auswertung ist der Grund, weshalb dort keine Optimierung stattfinden konnte — bei 8
  Betriebspunkten geht das noch von Hand, bei einem DOE nicht mehr. Für Phase 9 ist das
  ein Muss-Kriterium, nicht ein Komfortmerkmal.
- **Netzgrößenordnung** als Startwert für `turbomesh`: ~200 k Knoten je Laufschaufelkanal,
  ~20 k je Leitschaufelkanal, Gesamtmodell ~360 k. Das ist für 2013 knapp und für uns die
  **Untergrenze**, nicht das Ziel.

---

## 7. Verweise auf das Singularitätenverfahren — Prüfung

**Ergebnis: Das RECHERCHE-PROTOKOLL ist bestätigt. Bodner erwähnt das Singularitätenverfahren an
keiner Stelle, auch nicht beiläufig.**

**[T] Volltextsuche über alle 122 Seiten** (`Referenz/_phase0/_bodner2013_text.txt`), Treffer je Begriff:

| Suchbegriff | Treffer | Bemerkung |
|---|---|---|
| „Singular", „singul" | **0** | — |
| „Scholz" | **0** | — |
| „Czibere" | **0** | — |
| „Invers", „invers" | **0** | — |
| „Wirbelbelag", „Belag" | **0** | — |
| „Wirbel" | 10 | **ausschließlich Turbulenz**: „große/kleinste Wirbel", „Wirbelviskositätsmodelle" (Kap. 5.1.3, S. 73–74 / PDF 89–90). Kein einziger Treffer im Sinne der Potentialtheorie. |
| „Zangeneh" | **0** | — |
| „Potential", „konform" (konforme Abbildung) | **0** | — |
| „Traglinie", „Tragflügel", „Profiltheorie" | **0** | — |
| „Kanaltheorie", „quasi-3D", „Q3D" | **0** | — |

**[T] Literaturverzeichnis (43 Positionen, S. 103–106 / PDF 119–122) vollständig geprüft.** Es
enthält **keine** strömungstheoretische Entwurfsliteratur. Inhaltlich zerfällt es in: empirische
Anhalte ([10] Siervo/Leva, [11] Jaberg-Skriptum, [12] Akgün, [5] Giesecke, [29] Lugaresi/Massa,
[31]–[33] Schweiger/Gregori, [34] Gordon), Lehrbücher ([4] Pfleiderer/Petermann, [9] Menny,
[27] Sigloch), CFD-Literatur ([16]–[20], [22], [35], [38]–[41]), NACA-Geometrie ([14] NACA Report 460,
[15] Cantwell, [36] airfoiltools.com), Kavitation ([6] IEC 60193, [43] Kumar/Saini), Saugrohr
([37] Mochkaai) und Institutsmaterial ([26] Jaberg, [28] HFM-Team Laborübung, [42] Benigni/Jaberg/
Schiffer 2008).

**[T] Institutsinterne Vorauslegungssoftware:** wird **nicht** genannt. Die Vorauslegung wird
vollständig neu in **Microsoft Excel** aufgebaut (Kap. 3.2, S. 42–44 / PDF 58–60). Was
institutsintern ist und tatsächlich benutzt wird:
- **die HFM-Francis-Turbinenserie** — sechs vorhandene Entwürfe nq = 26…80 mit je einem
  ANSYS-Workbench-Berechnungsmodell, aus denen die Schaufelwinkel ausgelesen wurden (S. 54 / PDF 70).
  **[F] Das ist die „institutseigene Vorauslegung": eine Entwurfsdatenbank, kein Programm.**
- **„HFM-Team TU Graz"** als Zeile in Tab. 2 der weiteren Anhalte (S. 40 / PDF 56) — mit Häkchen bei
  Spirale, Laufrad, Saugrohr und Parameter, **ohne Literaturangabe**. **[F]** Das ist der einzige
  Hinweis auf einen nicht veröffentlichten Institutsanhalt. Ob dahinter Rechenverfahren stecken,
  lässt sich aus dieser Arbeit nicht entscheiden; sie verwendet ihn jedenfalls nicht.
- **Benigni/Jaberg/Schiffer 2008** [42] als Quelle des p_histo-Grenzwerts — eine CFD-/
  Prüfstandsvergleichsarbeit, kein Entwurfsverfahren.

**[F] Bewertung des Befundes — das ist mehr als eine Negativmeldung.**
1. **Die Namensgebung des Projektordners wird durch diese Quelle nicht gestützt.** Die
   Auslegungspraxis desjenigen Instituts, das den Projektnamen liefert, ist 2013 dokumentiert
   **ohne jeden Bezug** auf Scholz, Czibere, Singularitätenverfahren oder überhaupt ein inverses
   Verfahren. Die Anmerkung zur Benennung am Ende des Fahrplans wird damit stärker: nicht nur ist
   Czibere nicht mehr Kern **unseres** Verfahrens — er war 2013 auch nicht mehr Teil der
   Graz-Praxis. Das ist ein Argument mehr für die vorgeschlagene Umbenennung.
2. **Die Lücke, die Bodner offenlässt, ist genau unsere Aufgabe.** Der Schaufelentwurf ist bei
   Bodner der einzige Schritt ohne physikalische Grundlage: er interpoliert β(nq) aus sechs
   Altentwürfen und ist damit auf nq ≤ 80 beschränkt, kann den Umschlingungswinkel nicht vorgeben
   und die Belastung r·cu nicht steuern. Für axiale und diagonale Laufräder (nq weit über 80)
   existiert dieser Anhalt gar nicht. Genau dort setzt das Inversverfahren an.
3. **Vorsicht bei der Erwartung, weitere Graz-Quellen würden das Singularitätenverfahren belegen.**
   Wenn eine Diplomarbeit von 2013 über das *Auslegungsverfahren* des HFM den Begriff nicht ein
   einziges Mal enthält, ist die Wahrscheinlichkeit gering, dass er in benachbarten Arbeiten desselben
   Zeitraums tragend auftritt. Für die Herkunftslinie des Verfahrens ist Bodner eine Fehlspur; die
   Beschaffungspriorität bleibt bei Zangeneh/Borges/Tan (Fahrplan Phase 0).

---

## Zusammenfassung: was aus dieser Quelle in welche Phase geht

| Phase | Übernahme aus Bodner 2013 | Stelle |
|---|---|---|
| 1 | nq-Definition + die drei ns/nq-Faktoren (2,971 / 3,652 / 3,1209) samt PS-Fußangel | S. 13, 28, 30, 34 |
| 1 | 4 Bezugsdurchmesserformeln (Siervo, Thomann, Akgün, Giesecke) | Gl. 3.2, 3.4, 3.6, 3.7 |
| 1 | 3 Verhältnis-Polynommatrizen — **nach** ns/nq-Korrektur | S. 31, 36, 38 |
| 1 | Streuband bei nq = 38,25 als Abnahmemaßstab (±10 % Durchmesser, ±25 % b4/la/li) | Tab. 14, S. 91 |
| 1 | D_Nabe = 0,3·Ds; Nabenkontur als Ellipse über den ganzen Francis-nq-Bereich | S. 91, 47 |
| 1 | β(nq)-Datensatz der HFM-Serie als Plausibilitätsvergleich (nq = 26…80) | Tab. 6, S. 55 |
| 5 | symmetrische NACA-4-Ziffern (m = 0) als Graz-Praxis; **kein** NACA-0006, keine t/l-Werte | S. 57–60 |
| 6 | p_histo,0.005-Kriterium und σ_Turbine (Gl. 5.18), σ(Q) gegen σ_Anlage | S. 87, 97 |
| 6 | Verlustbilanzierung Gl. 5.11–5.16 als CFD-Auswerteschema + Doppelrechnung als Assertion | S. 86–87 |
| 7 | Netzgrößenordnung, Interface-Typen, Solvereinstellungen; Vorbehalt Teillast-Saugrohrverlust | S. 84–85, 93, 95 |
| 7/9 | die fünf dokumentierten Automatisierungsbrüche als Anforderungsliste | S. 45–47, 59, 87, 89, 93 |
| — | **nicht enthalten:** Schaufelzahl-Korrelation, Dickenverhältnisse, analytisches Verlustmodell, Spalt-/Radseitenverluste, Kennfeld, DOE/Surrogat, jeder Bezug zum Singularitäten- oder Inversverfahren | — |
