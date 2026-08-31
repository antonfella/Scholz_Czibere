# Lückenanalyse: Von (Q, H, n) zur Geometrie

Analyse vom **28.08.2026**. Frage: Was fehlt der Software noch, damit allein aus
**Durchflussmenge Q, Fallhöhe H und Drehzahl n** eine Schaufelgeometrie erzeugt
wird — ohne dass der Nutzer weitere Hauptabmessungen kennen oder eine
Vorlageschaufel mitbringen muss?

Kurzantwort: **Der Löser und der Export sind fertig; was fehlt, ist die
Schicht 0 im Vollausbau** — eine Vorauslegung, die aus der spezifischen
Drehzahl die Hauptabmessungen (D_a, ν, B) ableitet, eine vorlagenfreie
Dickenfamilie, eine Wahlregel für den Spannwinkel φ_r und ein
Machbarkeitswächter vor der Iteration.

---

## 1. Wo die Kette heute steht

Der Rechenweg `entwerfen()` in [`app/kern.py`](app/kern.py) ist durchgängig:
Betriebspunkt → Kanal → Belastung → äußere Iteration → Mittelfläche →
Schaufelflächen → `.rtzt`- und CSV-Export. Der `Betriebspunkt` braucht neben
Q, H, n aber **vier weitere Größen**, und dahinter stehen weitere implizite
Vorgaben:

| Eingabe | Heute | Status für „nur Q, H, n" |
|---|---|---|
| Q, H, n | direkte Eingabe | ✅ vorhanden |
| **D_a** (Außendurchmesser) | Nutzer muss ihn setzen | ❌ keine Auslegungsregel im Code, keine geprüfte Korrelation im Projekt |
| **ν** (Nabenverhältnis) | Nutzer muss es setzen | ❌ Nechleba-Tafel ausgewertet und an MHN-1680 validiert (0,5 %), aber nicht implementiert |
| **B** (Schaufelzahl) | Nutzer muss sie setzen | ❌ dito; Tafel trifft zudem schlechter (4,5 statt gebaut 6) |
| η_h | Annahme 0,92 | ⚠️ bleibt ohne Verlustmodell (Phase 6) eine Annahme — blockiert die Geometrieerzeugung nicht |
| Belastung (N_C, N_D, SLOPE ×3) | begründeter Standardsatz | ✅ als Voreinstellung tragfähig |
| Meridiankontur | Vorlage **oder** parametrisch (zylindrisch, konisch, Kugelnabe, Punkte) | ✅ weitgehend gelöst |
| Kantenlage / Sehne | Vorlage **oder** Spannwinkel φ_r ([`preliminary.py`](src/inverse_design/preliminary.py)) | ⚠️ Mechanik vorhanden, aber φ_r ist reine Eingabe (66,5° = Messwert an MHN1550) |
| **Dickenverteilung / Profil** | **nur** aus `Referenz/_mhn/vorlage_MHN1550.rtzt` | ❌ letzte harte Vorlagenabhängigkeit |

**Nebenbefund Dokumentationsdrift:** [`app/README.md`](app/README.md) sagt
noch, die Oberfläche könne keine Meridiankontur erzeugen. Tatsächlich exponiert
`app/oberflaeche.py` inzwischen Meridianform, Kantenquelle und Drallverteilung
(Schicht 0 als Eingabe).

## 2. Die Lücken, nach Gewicht geordnet

### 2.1 Hauptabmessungs-Vorauslegung: n_q → D_a, ν, B

Die eigentliche Lücke. `Betriebspunkt.n_q` rechnet die spezifische Drehzahl
bereits; es gibt aber kein Modul, das daraus Hauptabmessungen ableitet.
Wissensstand nach [`Literatur/Kaplan_Auslegung/README.md`](Literatur/Kaplan_Auslegung/README.md):

- **ν über n_s** — Nechleba 1957, S. 342. An MHN-1680 auf 0,5 % validiert,
  grün bewertet, nirgends kodiert. Vorbehalt: Nechleba begründet die Tafel mit
  dem Platzbedarf für den **Verstellmechanismus**; bei fester Schaufel ist der
  Wert eher **Obergrenze** als Vorschrift. Lesefalle beachten: maßgeblich ist
  die **n_s-Zeile**, nicht die Fallhöhenspalte.
- **D_a** — hierfür gibt es im Projekt **noch keine geprüfte Korrelation**.
  Kandidaten: de Siervo & de Leva 1977/78, Schweiger & Gregori 1987,
  Lugaresi & Massa 1988 (alle Print, **unbeschafft**); Quaranta 2019
  (Paywall). Frei verfügbar und bereits abgelegt: die Quaranta-basierten
  Korrelationen bzw. der Cordier-Weg (Durchmesserzahl δ über n_q) aus
  `Literatur/Kaplan_Auslegung/91_Processes_2025…`. Pragmatische Alternative:
  D_a über eine zulässige Durchflusszahl c_m/u bzw. einen k_u-Beiwert.
- **B** — Nechleba-Tafel nur als grober Anhalt. Die sauberere Schließung läuft
  über die **Solidity** (Abschnitt 2.3): B so, dass l/t im darstellbaren
  Bereich bleibt.

### 2.2 Dickenverteilung ohne Vorlageschaufel

Auch wenn Meridian ≠ „vorlage" und Kanten = „spannwinkel" gewählt werden,
hängt die Kette an `vorlage_MHN1550.rtzt` — **allein für die Dicke**
(Interpolation in `entwerfen()`, [`app/kern.py`](app/kern.py), Abschnitt
„Dickenverteilung der Vorlage auf das Gitter abbilden"). Fehlt: eine
parametrische Dickenfamilie — z. B. Profilgesetz mit √s-Vorderkante (das
Kriterium t ~ m̂^0,43 prüft die Vernetzbarkeitskontrolle ohnehin schon),
stumpfe Hinterkante, t_max/l über die Spannweite aus einer einfachen
Festigkeitsabschätzung. Erst damit wird die Software vorlagenfrei.

### 2.3 Wahlregel für φ_r bzw. Solidity-Vorgabe

[`preliminary.py`](src/inverse_design/preliminary.py) liefert bewusst
**keinen** Wert für den Spannwinkel — er ist Eingabe; das einzige im Projekt
vorhandene Nomogramm (MATEC Fig. 4) ist eine Axialpumpen-Korrelation und rot
bewertet. Für „Q, H, n rein → Geometrie raus" braucht es eine Wahlregel.
Naheliegend: **Solidity l/t je Spannweite als Zielgröße** vorgeben und φ_r
daraus rückrechnen — die Solidity ist laut Modulkopf ohnehin das eigentliche
Machbarkeitskriterium, nicht der Strömungswinkel.

### 2.4 Machbarkeitswächter statt Abbruch

Bei kleiner Nabe und niedriger Schnellläufigkeit legt der Freiwirbel
c_θ/u > 1 an die Nabe und die Rechnung bricht ab (dokumentiert in der
`Drall`-Dataclass, [`app/kern.py`](app/kern.py); Beispiel D_a = 2,4 m,
n = 160 min⁻¹, H = 14 m, Q = 17 m³/s: c_θ/u = 1,54, geforderte Solidity 2,8).
Eine Vorauslegung muss das **vor** der Iteration prüfen — c_θ/u an der Nabe,
geforderte Solidity, β_∞-Singularität der schaufelkongruenten Näherung — und
die Stellhebel nennen (größere Nabe, andere Drehzahl). Die Diagnose-Option
`Drall("exponent")` ist **kein** Ausweg: spannweitig veränderlicher Drall
verlässt das validierte Modell (Drehmomentbilanz reißt, 6,5–11 %).

### 2.5 Orchestrierung

Ein Modul `vorauslegen(q, h, n) → (Betriebspunkt, Meridian, Kanten)` als
Schicht 0 vor `entwerfen()`, dazu in der Oberfläche ein Modus „Vorauslegung
aus Q, H, n", der D_a, ν, B **vorbelegt, aber überschreibbar lässt** — die
Werte sind Anhaltswerte, keine Vorschriften. Tests im Stil von
`tests/test_preliminary.py`, mit MHN-1680 als Probe (n_q = 201, n_s = 705,
ν = 0,45, B = 6, D_a = 1,68 m).

## 3. Was ausdrücklich NICHT Teil dieser Lücke ist

- **η_h und σ** bleiben auch nach der Vorauslegung Annahmen. Das Verlustmodell
  ist Phase 6 (Denton, unbeschafft), die Kavitationsbetrachtung ist vom
  Anwender zurückgestellt. Beides verhindert die Geometrieerzeugung nicht,
  nur die Wirkungsgrad- und Saughöhenaussage.
- **Leitapparat und Saugrohr** sind nachgelagert.
  [`draft_tube.py`](src/inverse_design/draft_tube.py) existiert als reine
  Geometrie für den CFD-Kanal, absichtlich ohne Verlustkorrelation.
- **Belastungsparameter** bleiben eine Entwurfswahl mit begründetem
  Standardsatz (PROJEKTSTAND.md, Abschnitt 2 und 5).

## 4. Empfohlene Reihenfolge

1. **`preliminary`-Erweiterung:** ν und B über die Nechleba-Tafel (klar als
   Anhaltswerte gekennzeichnet), D_a über die frei verfügbare
   Cordier-/Quaranta-Kette aus dem Processes-2025-Paper. Parallel die drei
   statistischen Print-Arbeiten beschaffen (Beschaffungswege stehen in
   `Literatur/Kaplan_Auslegung/README.md`, Abschnitt 5 — vor der Bestellung
   die Zitationsdiskrepanz bei de Siervo & de Leva klären), um die
   D_a-Korrelation später zu härten.
2. **Machbarkeitsprüfung** (c_θ/u, Solidity, β_∞) als Funktion, die die
   Vorauslegung selbst konsistent macht.
3. **Parametrische Dickenfamilie** — damit fällt die letzte
   Vorlagenabhängigkeit.
4. **Verdrahtung** in `app/kern.py` und `app/oberflaeche.py`, plus Tests.

Der einzige Punkt, der nicht aus dem Bestand lösbar ist, ist die
**D_a-Korrelation**: Entscheidung nötig, ob die frei verfügbare
Quaranta-/Cordier-Kette als Startpunkt reicht oder ob auf die Beschaffung der
klassischen Statistikarbeiten gewartet wird.

> **Nachtrag 28.08.2026:** Die Literaturrecherche dazu ist durchgeführt —
> Ergebnis und Bestellliste in
> [`Literatur/Kaplan_Auslegung/BESCHAFFUNGSLISTE.md`](Literatur/Kaplan_Auslegung/BESCHAFFUNGSLISTE.md).
> Kernbefund: der neu abgelegte ESHA-Leitfaden reproduziert die
> de-Siervo/de-Leva-Formel für D_e explizit (trifft MHN-1680 auf +1,0 %) —
> **die D_a-Korrelation ist damit ohne Neubeschaffung implementierbar**; die
> Originalarbeiten sind zur Härtung per archive.org-Leihe lesbar.

## 5. Randbedingung, die weiter gilt

Die Clean-Room-Regel (Projektentscheidung D4) gilt auch für alle Arbeiten an
der Vorauslegung: `Referenz/Leguizamon2020_MATLAB/` nur als ausführbares
Orakel verwenden, nie als Implementierungsvorlage lesen. Die Vorauslegung
selbst berührt den Referenzcode allerdings nicht — er enthält keine
Hauptabmessungs-Korrelationen.
