# Herleitung freie Wirbelstärke — Phase 0: Bestandssichtung und Abnahmekriterien

Stand 29.08.2026. Dieses Dokument ist der vereinbarte Ausgangspunkt der
Modellerweiterung um freie (abgehende) Wirbelstärke (Übergabe, Arbeitspaket 2;
Entscheidung D14: ν = 0,45 muss realisierbar werden, ohne das Modell zu
verbiegen). Es hält fest, **was der Bestand hergibt, was fehlt, wo die
Freiwirbel-Annahme im Code wirklich sitzt und woran die Erweiterung
abgenommen wird — vor der ersten Codezeile.**

Alles hier als „herzuleiten" oder „zu verifizieren" Markierte ist offen;
alles andere ist aus den Faksimiles der Quellen abgelesen, nachgerechnet
oder am Code geprüft (Fundstellen jeweils angegeben).

---

## 1. Aufgabe und Zielfall

Spannweitig veränderliche spezifische Arbeit — verschiedene Δ(r·c̄_θ) je
Stromlinie — verlangt nach dem Kelvin'schen Satz spannweitig veränderliche
Schaufelzirkulation, und deren Gradient geht als **freie Wirbelschicht** von
der Schaufel ab (Prandtl-Tragflügeltheorem; Y91 Gl. (4.1): ∂Γ_B/∂n = γ_s).
Das zugrunde liegende Verfahren trägt aber nur **gebundene** Wirbelstärke
(GLEICHUNGSABGLEICH, Ergebnisse 3/5: Annahme in allen vier Quellen).

**Zielfall:** die H15-Maschine (H = 15 m, Q = 21 m³/s, n = 180 min⁻¹) mit
dem Hausstandard **ν = 0,45**. Der Freiwirbel ist dort an der Nabe
nachweislich nicht darstellbar (BEFUNDE, Befund 1: c_θ/u = 1,31, gefordertes
(l/t)·c_L = 3,91; Abbruch ist aufgelöstes Strömungsmerkmal). Die Nabe muss
entlastet werden — genau das ist spannweitig veränderliche Arbeit.

Zwei Vorgabe-Varianten führen dorthin (auch Mischformen):

- **(a) Veränderlicher Eintrittsdrall, gleichförmig drallfreier Austritt.**
  Die freie Wirbelstärke liegt dann in der **Zuströmung** (physikalisch: die
  Nachlaufschichten des Leitgitters, im Läufer-Bezugssystem verschmiert
  axialsymmetrisch) und auf den Schaufelflächen; stromab des Läufers bleiben bei
  exakt gleichförmigem Austrittsdrall keine Nachlaufschichten, wohl aber
  die Ringwirbelstärke der Scherströmung aus dem spannweitig
  veränderlichen Totaldruck *(geklärt, Abschn. 10.3)*.
- **(b) Gleichförmiger Eintrittsdrall, Restdrall am Austritt (Nabe).**
  Die freie Wirbelstärke geht dann als **Nachlaufschichten des Läufers**
  stromab; das kostet Austrittsverlust (Z91: Wirbelschleppen vermeiden „to
  reduce the exit kinetic energy loss" — fehlendes Modellstück 4) und
  windet unbegrenzt weiter (numerisch unangenehm, siehe F5).

Variante (a) ist als **Stufe A** das Ziel der ersten Ausbaustufe: sie
braucht keine Nachlaufflächen stromab, und der leichte Restdrall an der
Nabe, den das Saugrohr ohnehin verträgt, bleibt als Stufe B nachrüstbar.

## 2. Bestandssichtung (durchgeführt 29.08.2026)

**Ergebnis in einem Satz: Keine Quelle im Bestand liefert die fertige
Formulierung für stark spannweitig veränderliche Arbeit; der Bestand liefert
aber die vollständige Herleitungsmaschinerie, an genau benennbaren Stellen
die Streichungen, die zurückzunehmen sind, und einen Präzedenzfall für
kleine Variation.**

| Quelle | Was sie liefert | Was fehlt |
|---|---|---|
| **HT84-II** (`61_`) | Die Maschinerie: Clebsch V = ∇φ + λ∇µ, Ω = (∇rV̄θ×∇α)·δ_p(α) (Gl. 6), Sägezahn S(α) (Gl. 12/14), Geschwindigkeitssprünge (Gl. 56), Kutta W_bl·∇rV̄θ = 0 (Gl. 25), **Wandbedingung allgemein** (Gl. 21/22, mit dem Satz „When ∂rV̄θ/∂r is not zero at the wall it appears to be possible to obtain other values for ∂f/∂r") | Gl. (4) setzt rV̄θ = rV̄θ(z): Freiwirbel, „no trailing vorticity due to spanwise variation of circulation". Lösungsweg (Bessel-Eigenfunktionen) für uns ohnehin nicht maßgeblich |
| **Y91** (`59_`, Kap. 3/4) | **Die kompakteste tragende Struktur: Gl. (3.14) V = ∇Φ + rV̄θ·∇α − S(α)·∇rV̄θ.** Periodische Gleichung (3.26) mit allgemeinen ∂f/∂r·∂rV̄θ/∂r-Termen; Blockage (3.33–3.40); Wandanalyse über Prandtl (4.1–4.8: γ_s = ∂(rV̄θ)/∂n an der Wand ⇒ ∂rV̄θ/∂n = 0 und ∂f/∂n = 0); **Austritts-RB Neumann** ∂φ̃/∂n = 0 (§3.3.2, nicht Z91s Dirichlet); biharmonischer Generator für rV̄θ(r,z) aus Randkurven (§4.2/4.3) | Setzt trotzdem Freiwirbel („no shed vorticity", S. 39/43); die Wandanalyse behandelt γ_s nur, um es zu **verbieten** |
| **B90** (`62_`) | Reelle periodische Gleichungen (10a/11a), maßgeblich per D15/Ergebnis 1 | Konstantarbeit als Grundannahme (Kelvin-Begründung); zitiert aber **Hawthorne u. a. 1984a „…Blade Design Method in Rotational Flow", ICIDES** — die Spur zur Erweiterung (Beschaffung, Abschn. 8) |
| **Z91** (`63_`) | Zweiter Fundort der Annahme: Austritts-RB Φ = 0 „in the absence of shed vorticity" (Gl. 24b); Endwand-Singularität §2.6 (Ergebnis 8) | Annahme (b) „no trailing shed vorticity" |
| **LA20** (`13_`) | Krummliniger Gleichungssatz (unsere Implementierungsgrundlage) | „extracted work is constant along the blade span" |
| **W&H 1999** (`77_`) | **Präzedenzfall:** spannweitig veränderliches rV̄θ am Austritt mit der *unveränderten* Zangeneh-Methode vorgegeben — aber nur **1,8 %** Variation, stehendes Leitgitter, Wirkung per CFD statt im Modell geprüft. Nützlich: Entwurfslogik (Endwände entlasten), dp-Formel (7) identisch zu unserer | Keine Behandlung der abgehenden Wirbelstärke — bei 1,8 % ist der Fehler zweiter Ordnung vernachlässigbar. Für unseren Fall (Exponent-1: ≈ 55 % Variation Nabe→Kranz) nicht übertragbar |
| **11/12/76** | Anwendungs-/Übersichtspaper (TURBOdesign: Loading + Stacking) | Keine Modellformulierung — geprüft per Volltextsuche |
| **57_** (NASA-CR-192957) | 15-seitiger Abschlussbericht (Tan/Hawthorne 1993), Zusammenfassung der Y91-Linie | Keine neue Formulierung |
| **65_** (Wu 1952) | Klassische Grundlage rotationsbehafteter Durchströmung (S1/S2) | kein Inversverfahren |

## 3. Die tragende Struktur — was schon allgemein ist

Kern der Sichtung, nachgerechnet am 29.08.2026:

**Y91 Gl. (3.14), V = ∇Φ + rV̄θ·∇α − S(α)·∇rV̄θ, gilt für beliebiges
rV̄θ(r,z)**, solange *alle* Wirbelstärke auf den α-Flächen liegt. Nachweis
durch Rotation: Umfangsmittel liefert V̄ = ∇Φ̄ + s̄·∇θ − s̄·∇f (der
Sägezahn hat Mittel null), also Ω̄ = ∇s̄ × ∇ᾱ — ohne jede Einschränkung an
die (r,z)-Abhängigkeit von s̄ ≡ rV̄θ. Ebenso die periodische Kontinuität:
∇²Φ̃ = ∇·(S(α)∇s̄) ergibt je Harmonische exakt die rechten Seiten
B90 (10a/11a) mit vollem ∇s̄ — die Herleitung benutzt s̄ = s̄(z) nirgends.

**Folge: Innerhalb des Schaufelbereichs sind die implementierten
Gleichungen (Ψ-Gleichung LA20 (22), periodische Gleichungen B90/LA20,
Mittelflächengleichung) bereits die allgemeinen.** Dort sind die
Schaufelflächen Stromflächen; gebundene und dort abgehende Wirbelstärke
liegen gemeinsam auf den δ_p(α)-Schichten, und Ω = (∇s̄×∇α)·δ_p(α) trägt
beides. Die Freiwirbel-Annahme wirkt **ausschließlich außerhalb** des
Schaufelbereichs — dort, wo die Schichten des Läufers nicht (Zuströmung)
oder nicht als Fortsetzung von f (Nachlauf) liegen.

*Einschränkung (offene Frage F1):* Bei Variante (a) durchsetzt die
verschmierte Leitgitter-Wirbelstärke auch den Schaufelbereich — dann liegt
dort nicht mehr alle Wirbelstärke auf den α-Flächen, und (3.14) ist um einen
konvektierten Anteil zu erweitern. Genau das behandeln die zu beschaffenden
„Rotational-Flow"-Arbeiten (Abschn. 8).

## 4. Wo die Freiwirbel-Annahme im Code wirklich sitzt

Geprüft am 29.08.2026 (Zeilenangaben Stand heute). Die Liste ersetzt die
pauschale Formulierung „zwei Codestellen" aus dem GLEICHUNGSABGLEICH:

1. **Phantomschichten außerhalb des Blattes (periodisch).**
   `camber.py:119–121` setzt f außerhalb konstant fort (`f[:le] = f[le]`,
   `f[te+1:] = f[te]`); `periodic.py` wertet ∇²s̄ und ζ = ∇f·∇s̄ auf dem
   ganzen Gitter aus. Beim Freiwirbel harmlos (∇s̄ = 0 außerhalb); bei
   veränderlichem s̄ entstehen stromauf **und** stromab Quellen auf
   Schichten, die es dort nicht gibt bzw. die falsch liegen.
2. **Austritts-RB des periodischen Anteils** `periodic.py:201–205`:
   Dirichlet Φ = 0 nach Z91 Gl. (24b) — gilt wörtlich nur „in the absence
   of shed vorticity". Y91 §3.3.2 verwendet stattdessen ∂φ̃/∂n = 0
   (+ Punktfixierung); für Stufe B zwingend, für Stufe A prüfen (F2).
3. **Mittlere Strömung außerhalb des Blattes ohne Rotationsterm.**
   Die RHS der Ψ-Gleichung verschwindet außerhalb (s̄_ξ = 0, f_ξ = 0) —
   die drallbehaftete Zuströmung mit s̄ = s̄(ψ) ist dann fälschlich
   drehungsfrei. Physikalisch gilt dort die Bragg-Hawthorne-Form
   (H = const ⇒ RHS = −s̄·ds̄/dψ) *(herzuleiten und einzupassen, F3)*.
4. **Einlaufprofil** `meanflow.py:_boundary_psi`: Ψ-Randprofil aus
   **gleichförmiger** Normalgeschwindigkeit. Bei s̄(ψ) veränderlich
   verlangt das radiale Gleichgewicht ein ungleichförmiges c_m-Profil
   (Zuström-Randbedingung wird selbst Teil des Modells, F3).
5. **s̄-Feld außerhalb des Blattes:** heute je η-Linie konstant in ξ
   fortgesetzt (`ext = 0` außerhalb). Richtig ist Konvektion entlang der
   mittleren Stromlinien, s̄ = s̄(ψ) *(bei Stufe A nur stromauf relevant;
   stromab ist s̄ ≡ 0)*.
6. **Wandbedingung/Parametrisierung:** Die Erweiterung verlangt
   ∂s̄/∂n = 0 an Nabe und Kranz (Y91 Gl. (4.4), Z91-Setzung; Ergebnis 8:
   milde Formvorgabe, kein Ausschluss). **`kern.Drall.profil` erfüllt das
   heute nicht** — (r/r_m)^a hat an beiden Wänden endliche Steigung. Die
   Drall-Parametrisierung braucht Randabflachung (und der heutige
   `Drall("exponent")`-Pfad bleibt genau deshalb Diagnose, nie Abnahme).
7. **Kutta an beiden Kanten** (Y91 Gl. (3.32): W̄_bl·∇s̄ = 0 an VK *und*
   HK): bei spannweitig veränderlichem s̄ ist zu prüfen, ob die
   Belastungsvorgabe die Kantenbedingung in Strömungsrichtung erfüllt
   (heute läuft `ext` an den Kanten nicht auf null aus — VK-Saugspitze
   gewollt; die Bedingung betrifft ∂s̄/∂s entlang W̄_bl, F4).

## 5. Formulierungsskizze der Erweiterung

**Stufe A — Zielfall, Variante (a):** drallbehaftete, spannweitig
veränderliche Zuströmung; gleichförmig drallfreier Austritt.

- Stromauf: mittlere Strömung als rotationsbehaftete Axialsymmetrie,
  s̄ = s̄(ψ), H = const; Ψ-Gleichung um den Bragg-Hawthorne-Term ergänzt
  (F3). Keine läuferperiodischen Schichten stromauf: periodische Quellen
  dort exakt null setzen (die gebundene Wirbelstärke beginnt an der VK);
  der periodische Anteil dringt nur als abklingendes Potential stromauf.
- Blattbereich: Gleichungen unverändert (Abschn. 3) — zuzüglich des
  konvektierten Zuström-Wirbelanteils (F1; hier liegt der eigentliche
  Herleitungskern, gestützt auf die Rotational-Flow-Literatur).
- Stromab: bei exakt gleichförmigem Austrittsdrall keine Nachlaufschichten
  (Φ = 0 bleibt für den periodischen Anteil zulässig, F2) — aber die
  **mittlere** Strömung ist stromab rotationsbehaftet (Ringwirbelstärke aus
  dem spannweitig veränderlichen Totaldruck; Abschn. 10, Korrektur der
  ersten Fassung dieser Skizze).
- Anschlussbedingungen VK/HK: s̄ stetig entlang Stromlinien; Kutta (F4).
- Wand: ∂s̄/∂n = 0 per Parametrisierung (neue Drallprofil-Familie mit
  Randabflachung), ∂f/∂n = 0 wie bisher.

**Stufe B — allgemein, Variante (b):** zusätzlich Nachlauf-Driftflächen
stromab (f über die HK hinaus mit der Tangentialitätsgleichung ohne
Stapelbedingung integriert), s̄(ψ) stromab konvektiert, Austritts-RB
Neumann, Phasenauflösung der windenden Nachlaufflächen als neuer
Prüfpunkt (F5), Austrittsverlust-Ausweis (fehlendes Stück 4).

## 6. Offene Herleitungsfragen

| # | Frage | Weg zur Klärung |
|---|---|---|
| F1 | Wie geht die **verschmierte Zuström-Wirbelstärke durch den Blattbereich**? *Mittlere Strömung: GELÖST 29.08.2026, Abschn. 10.* *Periodischer Anteil: GEKLÄRT 30.08.2026 auf SFA-Niveau, Abschn. 13 — in der konsistenten Secondary-Flow-Approximation (Z96 Gl. 6/A9) trägt der konvektierte Anteil keine periodischen Quellen; „Quellen stromauf null, im Blatt unverändert" ist die publizierte Näherung, nicht mehr Kandidat.* Offen als spätere Ausbaustufe: Verzerrung der Ī-Flächen durch Sekundärgeschwindigkeiten (L4) | erledigt (eigene Herleitung + Z96); K3 als unabhängige Abnahme erfüllt |
| F2 | **Kelvin-Argument Stufe A** — *GEKLÄRT 29.08.2026 mit Korrektur (Abschn. 10.3):* stromab keine Nachlaufschichten und kein Drall, aber die mittlere Strömung bleibt rotationsbehaftet (H̄′(ψ) ≠ 0). Φ = 0 am Austritt bleibt zulässig (periodische H̄-Variation ist zweiter Ordnung) | erledigt; Grenzfall B→∞ (K3) als Gegenprobe |
| F3 | **Bragg-Hawthorne-Anschluss** — *GELÖST 29.08.2026, Abschn. 10:* Stetigkeit an VK **und** HK nachgerechnet; offen nur noch das Einlauf-Ψ-Profil (Codestelle 4) und die Diskretisierung von dĪ/dψ | Referenzlöser `Referenz/_wirbel/bragg_hawthorne.py` (K2) |
| F4 | **Kutta/VK-Anpassung** bei veränderlichem s̄: Bedingung W̄_bl·∇s̄ = 0 an beiden Kanten gegen unsere Belastungsparametrisierung (ext an VK ≠ 0) | Y91 §3.5/4.2 nachvollziehen; ggf. Vorgabeform anpassen |
| F5 | (Stufe B) **Windende Nachlaufflächen:** nB·f_w wächst stromab unbegrenzt → Phasenprüfung `phase_step` reißt; Gebietslänge/Behandlung | erst nach Stufe A |
| F6 | Gilt die **dp-Formel** (LA20 Gl. 13) unverändert, wenn W_bl den konvektierten Wirbelanteil enthält? — *GEKLÄRT 30.08.2026 (Abschn. 13.4): ja, in der SFA; Z96 Gl. (9) gilt ausdrücklich auch „in a rotational flow in which h₀ is convected by the tangentially mean flow field"* | erledigt (Z96) |

## 7. Basismessungen (29.08.2026) — die Ausgangslage, an der gemessen wird

Mit der Bilanzzerlegung aus der Auflösung von Befund 4
(`Referenz/_vorauslegung/BEFUNDE.md`; Kennzahlen „Abweichung mittlerer
Anteil" = Wächter, „Linearisierungsrest" = periodischer Rest):

| Fall (mittleres Gitter) | Wächter | periodischer Rest |
|---|---|---|
| MHN-1680, Freiwirbel, mäßige Belastung | +0,19 % | −0,31 % |
| H15 ν = 0,569, Freiwirbel, 3× Belastung | −0,03 % | **+3,98 %** (reiner Linearisierungsrest) |
| Schwesterfall ν = 0,45 (D_a 2,4/n 160/H 14/Q 17/B 7), `Drall("exponent",1)` | +0,05 % | **−7,14 %** (Linearisierungsrest **+ fehlende freie Wirbelstärke**) |

Belastungsskalierung (λ·rcu, Entwurf je λ neu): **beide** Reste skalieren
relativ ≈ linear in λ (Freiwirbel H15: Rest/λ ≈ +6,5 % für λ ≤ 0,75;
Exponent-Schwesterfall: Rest/λ ≈ −6,0…−7,1 %), also absolut **beide
O(λ²)**. **Folge: die Momentbilanz kann „Modell vollständig" nicht von
„Linearisierungsrest" unterscheiden** — sie bleibt Plausibilitätswächter;
die Abnahme braucht unabhängige Instrumente (K2/K3).

## 8. Zu beschaffende Literatur

Referenzen am 29.08.2026 aus dem Y91-Literaturverzeichnis (S. 103/105) und
B90 (S. 8) abgelesen; Freiverfügbarkeit per Websuche geprüft (DSpace/DTIC/
NTRS: kein freier Volltext auffindbar — die ICIDES-3-Proceedings liegen auf
archive.org, die hier gebrauchten ICIDES-**1**-Proceedings nicht).

> **Beschaffungsstand 30.08.2026:** **L1 ist nicht beschaffbar**
> (Anwender-Feststellung; Bestellweg auf den Proceedings-Band gescheitert,
> kein freier Volltext, erneut geprüft). **L3 ist verifiziert, beschafft
> und eingearbeitet** (noch am selben Tag): *Zangeneh, M.: „Inverse Design
> of Centrifugal Compressor Vaned Diffusers in Inlet Shear Flows", ASME
> J. Turbomach. 118 (1996), H. 2, S. 385–393, DOI 10.1115/1.2836653* —
> abgelegt als `Literatur/95_Zangeneh_1996_…_JTM-118-385.pdf`, Abgleich
> in **Abschn. 13** (F1 und F6 auf SFA-Niveau geklärt). L2 bleibt
> optional (nicht frei auf DSpace). **Neuer Rechercheauftrag L4:** Z96
> nennt im Schluss eine inkompressible Fassung, die die Verzerrung der
> Bernoulli-Flächen durch die Sekundärgeschwindigkeiten mitnimmt, als
> „already developed" — Referenz identifizieren (vermutlich
> Zangeneh/Hawthorne-Umfeld, ~1994–1998), erst bei Bedarf beschaffen
> (spätere Ausbaustufe, Abschn. 13.5).

| # | Quelle (exakt) | Warum | Weg |
|---|---|---|---|
| L1 | **Dang, T. Q.; McCune, J. E.: „A Three-Dimensional Blade Design Method in Rotational Flow." Proceedings, International Conference on Inverse Design Concepts in Engineering Sciences (ICIDES‑I), G. S. Dulikravich (Hrsg.), University of Texas, Austin, TX, 1984.** (Y91 Ref. 56; B90 zitiert dieselbe Arbeit als „Dang & McCune 1984a") | Die Rotational-Flow-Erweiterung der MIT-Linie: Clebsch-Entwurf **mit** Bernoulli-/Driftflächen („it was necessary to keep track of the Bernoulli and drift surfaces", Y91 S. 30) — exakt F1 | Fernleihe/subito (Proceedings-Band); Alternativ Dulikravich (Hrsg.) kontaktieren |
| L2 | **Dang, T. Q.: MIT-Dissertation 1985, „A three-dimensional blade design method to control secondary flow"** (Titel per Websuche; ausführlichere Fassung von L1 zu erwarten) | Dissertationen tragen die Herleitungen, die in Proceedings-Papern fehlen (Erfahrungswert Y91) | MIT DSpace hat sie nicht frei; MIT Libraries / Fernleihe |
| L3 | Zangeneh, M. (~1996): Inverse Design von Diffusoren **bei drallbehafteter/gescherter Zuströmung** (J. Turbomach., Titel sinngemäß „inlet shear flows") | Kandidat für die Z91-Linie (Stromfunktions-Formulierung!) mit rotationsbehafteter Zuströmung — **aus dem Gedächtnis zitiert, Referenz vor Bestellung verifizieren** | Recherche, dann subito |

Nachrangig (andere Verfahrensfamilie, Euler-Löser-basiert, nicht Clebsch):
Damle/Dang u. a., „Three-Dimensional Inverse Method for Turbomachinery
Blading Design", J. Turbomach. 120(2) 247 (1998); Dang-Gruppe, „A Novel 3D
inverse method … in rotational viscous flow". Nur heranziehen, falls die
Clebsch-Linie an F1 scheitert.

## 9. Abnahmekriterien (festgelegt vor der ersten Codezeile)

| # | Kriterium | Messverfahren |
|---|---|---|
| K1 | **Freiwirbel bleibt bitgenau Grenzfall.** Alle neuen Terme sind bei ∇s̄ = 0 außerhalb des Blattes *exakt* null (nicht „klein"); Suite grün; MHN-Freigabezahlen bitgleich (26 879 Nm; `entwurf_final.py` 0,37 %) | bestehende Suite + Bitvergleich der MHN-Kennzahlen |
| K2 | **Analytischer Zuström-Grenzfall:** schaufelloser Ringkanal, vorgegebenes s̄(ψ) ≠ const (z. B. Festkörperdrall), H = const — die erweiterte mittlere Strömung trifft die unabhängige Bragg-Hawthorne-Lösung auf Diskretisierungsniveau | **Referenz liegt vor** (29.08.2026): `Referenz/_wirbel/bragg_hawthorne.py` (Bessel- und Scherfall geschlossen, Newton-Löser Ordnung 2; Dauertest `tests/test_bragg_hawthorne.py`); der Abnahmetest gegen den erweiterten Löser folgt in Phase 4 |
| K3 | **Aktuatorkanal-Grenzfall B → ∞ mit spannweitig veränderlicher Arbeit** halbanalytisch (Verallgemeinerung HT84-II §3.1); der Löser konvergiert bei wachsendem B dagegen | **ERFÜLLT (30.08.2026), Abschn. 12.6:** Referenz `Referenz/_wirbel/aktuator_kanal.py` (HT84-II Gl. 36–39 + Gl. 10.2; unabhängige Diskretisierung, Ordnung 2,0); Dauertest `tests/test_aktuator_kanal.py` — `run_design` konvergiert mit wachsendem B dagegen (max\|Δf\| 2,6e-2 → 2,7e-3 rad über B = 8…64) |
| K4 | **Bilanz als Plausibilität:** Wächter ≤ 0,1 % bleibt in allen Fällen — **erfüllt** (Abschn. 12.3). ~~Rest des Exponent-Schwesterfalls fällt auf Freiwirbelniveau~~ — **revidiert 30.08.2026 (Abschn. 13.3):** in der konsistenten SFA gibt es keine periodischen Zusatzquellen, der Rest bleibt der Linearisierungsrest O(λ²); die Erwartung beruhte auf der Vor-SFA-Vermutung. Fortschrittsinstrument ist K3 | Kennzahlen-Zerlegung; K3 |
| K5 | **Zielfall:** H15 mit ν = 0,45 konvergiert mit entlasteter Nabe (c_θ/u an der Nabe < 1 als Warnschwelle unterschritten), geforderte Leistung durchflussgewichtet getroffen, Export läuft durch; der Austrittszustand (Restdrall-Profil, kinetischer Austrittsverlust) wird ausgewiesen (fehlendes Stück 4) | **Formal ERFÜLLT auf allen drei Gitterstufen (30./31.08.2026), Abschn. 14.4/14.5 — gültiger Entwurf Revision C** (a = 0,40, Zone 0,3, c_L-Nabe 0,65, B = 7; fein 17 Dl., Wächter 0,00 %, P 2845,5 kW, Umschlingung 38/58/47° glatt). **Aber: die Blattform-Abnahme durch den Anwender steht aus** (drei Revisionen verworfen, Abschn. 14.6) — die K5-Kriterien messen Rechenbarkeit, nicht Blattgüte |
| K6 | **Wand:** Drallprofil-Familie erzwingt ∂s̄/∂n = 0 an Nabe/Kranz; kein Gibbs-Verhalten von ∂f/∂n an den Wänden (Ergebnis 8) | Parametrisierungsprüfung + Feldkontrolle |

Nicht-Ziele der Stufe A: Nachlaufflächen stromab (Stufe B), Kalibrierung an
der gebauten Maschine (D14), Ableitung von σ aus der Druckverteilung (C3).

## 10. Phase 2, Teil 1 (29.08.2026): Herleitung Stufe A — mittlere Strömung

Vollständig ohne die Neubeschaffung geführt; drei unabhängige
Konsistenzproben am Ende. Notation: Meridianebene (r,z), s̄ ≡ r·c̄_θ,
Stokes-Stromfunktion r·c̄_r = −ψ_z, r·c̄_z = ψ_r (Versperrung Bf hier zur
Klarheit weggelassen; sie geht wie bisher in die ψ-Definition ein),
H = p/ρ + ½V² (Totaldruckhöhe), I = H − ω·s̄ (Rothalpie),
′ = d/dψ. Schaufel-/Schichtfläche ᾱ = θ − f(r,z).

### 10.1 Meridionaler Impulssatz in Stromfunktionsform

Aus dem stationären Euler-Satz V×Ω = ∇H − F̄/ρ (F̄ = verschmierte
Schaufelkraft je Volumen) folgt mit c̄_m = (∇ψ×e_θ)/r,
ω̄_m = (∇s̄×e_θ)/r und den Identitäten
c̄_m×(ω̄_θ e_θ) = −(ω̄_θ/r)∇ψ, c̄_θe_θ×ω̄_m = (s̄/r²)∇s̄ die
**meridionale Komponente**

    −(ω̄_θ/r)·∇ψ + (s̄/r²)·∇s̄ = ∇_m H̄ − F̄_m/ρ .            (10.1)

Die Schaufelkraft steht senkrecht auf der Schicht, F̄ ∥ ∇ᾱ = e_θ/r − ∇f,
also F̄_m = −r·F̄_θ·∇f; der Umfangsimpulssatz liefert (linearisiert, ohne
deterministische Spannungen) r·F̄_θ/ρ = c̄_m·∇s̄. Skalarprodukt von (10.1)
mit ∇ψ (Richtung quer zu den Stromlinien) ergibt die Bestimmungsgleichung
für ω̄_θ; Skalarprodukt mit c̄_m die Konvektion der Rothalpie,
**W̄·∇Ī = 0** — Ī = Ī(ψ) gilt durch den ganzen Läufer hindurch (die
Schaufelkraft steht senkrecht auf W̄).

### 10.2 Das Ergebnis — eine Gleichung für alle Bereiche

Mit H̄ = Ī(ψ) + ω·s̄ und der 2D-Identität
(c̄_m·∇f)(∇s̄·∇ψ) − (c̄_m·∇s̄)(∇f·∇ψ) = (|∇ψ|²/r)·(∇f×∇s̄)·e_θ
kollabiert (10.1) auf

    ω̄_θ = ( s̄_r·f_z − s̄_z·f_r )  −  r·dĪ/dψ                (10.2)
            └── Schichtterm ──┘      └ konvektiert ┘

- **Der Schichtterm ist exakt die heutige rechte Seite** der Ψ-Gleichung
  (Ω̄ = ∇s̄×∇ᾱ, θ-Komponente; LA20 Gl. 22 / `meanflow.py`).
- **Der konvektierte Term ist die gesamte Erweiterung der mittleren
  Strömung.** Mit gleichförmigem H stromauf ist Ī′(ψ) = −ω·s̄_in′(ψ):
  der Term ist genau die verschmierte freie Wirbelstärke der
  drallbehafteten Zuströmung (F1, mittlerer Anteil).
- Außerhalb des Blattbereichs (F̄ = 0, s̄ = s̄(ψ) konvektiert) reduziert
  sich (10.1) auf die klassische **Bragg-Hawthorne-Form**

      ω̄_θ = s̄·s̄′(ψ)/r − r·H̄′(ψ) ,                          (10.3)

  stromauf mit H̄′ = 0 (ungestörtes Reservoir, Leitgitter verlustfrei und
  arbeitsfrei), stromab mit s̄ ≡ 0 und H̄′ = Ī′ = −ω·s̄_in′(ψ).

### 10.3 Korrektur zu F2 — was stromab wirklich übrig bleibt

Bei drallfreiem, gleichförmigem Austritt verschwinden stromab die
**Schichten** (kein Drallsprung, keine windenden Nachlaufflächen; die
periodische Totaldruck-Variation je Teilung ist zweiter Ordnung, daher
bleibt Φ = 0 als Austritts-RB des periodischen Anteils zulässig). Die
**mittlere** Strömung ist stromab aber rotationsbehaftet: die Nabe hat
weniger Arbeit abgegeben, H̄ variiert über ψ, und (10.3) liefert
ω̄_θ = r·ω·s̄_in′(ψ) ≠ 0 — physikalisch die Ringwirbelstärke der
Nachlauf-Scherströmung, die sich im Saugrohr ausgleicht (dort entsteht der
in D14 diskutierte Verlust). Die erste Fassung der Stufe-A-Skizze
(„stromab wie bisher") war insofern zu stark.

### 10.4 Konsistenzproben (alle 29.08.2026 nachgerechnet)

1. **Freiwirbel-Grenzfall exakt:** Ī′ = 0 (gleichförmige Zuströmung) macht
   (10.2) termgleich mit der heutigen Implementierung — K1 ist auf
   Gleichungsebene garantiert, nicht nur numerisch.
2. **Stetigkeit an der VK:** stromauf gilt (10.3) mit H̄′ = 0, also
   ω̄_θ = s̄s̄′/r. Unmittelbar hinter der VK gilt (10.2); mit
   ∇s̄ = s̄′∇ψ und der Tangentialitätsbedingung c̄_m·∇f = s̄/r² − ω
   wird der Schichtterm zu r·s̄′·(s̄/r² − ω) und (10.2) zu
   s̄s̄′/r − r·s̄′ω + r·ω·s̄′ = s̄s̄′/r — **stetig, ohne Zusatzbedingung.**
3. **Stetigkeit an der HK:** an der HK ist ∇s̄ = 0 (Belastung
   ausgelaufen, Austrittsdrall gleichförmig), (10.2) gibt −r·Ī′ =
   r·ω·s̄_in′ — identisch mit (10.3) stromab. **Stetig.**

### 10.5 Folgen für die Implementierung (ersetzt Codestellen 3 und 5 präziser)

- Die Ψ-Gleichung bekommt **überall** den Zusatzterm −r·Ī′(ψ) auf der
  ω̄_θ-Seite (RHS: +r²·Bf?·Ī′ — Vorzeichen/Bf-Stellung bei der Umsetzung
  am Operator festmachen) plus stromauf/stromab die s̄s̄′-Form (10.3)
  statt des Schichtterms. Praktisch: außerhalb des Blattes wird die RHS
  aus s̄(ψ), Ī(ψ) gebildet — **f muss für die mittlere Strömung nicht
  stromab fortgesetzt werden** (Driftflächen erst für den periodischen
  Anteil der Stufe B).
- Ī(ψ) und s̄_in(ψ) sind Eingaben (aus `Drall.profil` mit
  Randabflachung); ψ-Abhängigkeiten werden je Iteration am aktuellen
  ψ-Feld ausgewertet → die Gleichung wird schwach nichtlinear
  (Fixpunkt in der ohnehin vorhandenen äußeren Iteration).
- Das Einlauf-Ψ-Profil (Codestelle 4) folgt aus derselben Physik: am
  Einströmrand ist das fully-developed-Profil der Gl. (10.3) vorzugeben
  (Referenzlöser, Abschn. 10.6), nicht gleichförmiges c_n.
- ~~Offen für Stufe A bleibt allein der periodische Anteil (F1)~~ —
  **GEKLÄRT 30.08.2026 (Abschn. 13):** „Quellen stromauf null, im Blatt
  unverändert" ist die konsistente Secondary-Flow-Approximation
  (Z96 Gl. 6/A9 samt Konsistenzbeweis im Appendix); der konvektierte
  Anteil (∇Ī × ∇τ̄) ist axialsymmetrisch und trägt keine periodischen
  Quellen.

### 10.6 K2-Referenzlöser

`Referenz/_wirbel/bragg_hawthorne.py` löst das voll ausgebildete
Ringkanalprofil von (10.3) als 1D-Randwertproblem
ψ″ − ψ′/r = r²H̄′(ψ) − s̄s̄′(ψ), ψ(a) = 0, ψ(b) = Q/2π (Newton), mit zwei
**geschlossenen Lösungen** als Anker:

- s̄ = k·ψ, H̄ = const → ψ = r·[A·J₁(kr) + B·Y₁(kr)] (Besselfall);
- s̄ = 0, H̄′ = c → ψ = A + B·r² + c·r⁴/8 (Scherfall — genau die Struktur
  der Stufe-A-Abströmung).

Dauertest: `tests/test_bragg_hawthorne.py`. Das ist die unabhängige
Referenz, gegen die der erweiterte Löser in K2 abgenommen wird.

## 11. Arbeitsplan

1. **Phase 0 (dieses Dokument)** — erledigt 29.08.2026.
2. **Phase 1 — Literatur:** L1–L3 beschaffen (exakte Referenzen stehen in
   Abschn. 8; Bestellung ist Anwendersache wie bei der subito-Liste).
   ~~parallel F2/F3 herleiten~~ — F2/F3 sind erledigt (Abschn. 10).
3. **Phase 2 — Herleitung Stufe A:**
   - Teil 1, mittlere Strömung — **erledigt 29.08.2026** (Abschn. 10):
     Gl. (10.2)/(10.3), Stetigkeit an VK/HK, Freiwirbel-Grenzfall exakt.
   - Teil 2, **periodischer Anteil unter konvektierter Zuström-Wirbelstärke**
     (Rest von F1) — offen; Kandidatennäherung in 10.5; Abgleich gegen
     L1/L2 sobald im Haus.
4. **Phase 3 — Testfälle zuerst:**
   - K2-Referenz — **erledigt 29.08.2026** (`Referenz/_wirbel/
     bragg_hawthorne.py`, Ordnung 2,00 an zwei geschlossenen Lösungen;
     Dauertest `tests/test_bragg_hawthorne.py`; Suite 163 grün).
   - K3-Referenz (Aktuatorkanal B→∞ mit veränderlicher Arbeit) —
     **ERLEDIGT und als Abnahme erfüllt (30.08.2026):**
     `Referenz/_wirbel/aktuator_kanal.py`, Dauertest
     `tests/test_aktuator_kanal.py`; Details Abschn. 12.6.
5. **Phase 4 — Implementierung** entlang der Codestellenliste (Abschn. 4),
   jede Stelle einzeln mit K1-Bitwächter. Reihenfolge: erst die mittlere
   Strömung, dann der periodische Anteil (nach Phase 2 Teil 2).
   - **Baustein mittlere Strömung — erledigt 29.08.2026:**
     `solve_mean_flow` kann jetzt `extra_vorticity` (konvektierte
     Wirbelstärke, physikalisch), `sheet_region` (Maske gegen
     Phantomquellen, Codestelle 1/mittel) und `psi_inlet`/`psi_outlet`
     (Codestelle 4); Voreinstellung bitidentisch (eigener Testwächter).
     **K2 auf Bausteinebene abgenommen:**
     `tests/test_meanflow_wirbel.py` — Scherfall < 1e-4, Besselfall
     (Fixpunkt über ψ) < 2e-4 gegen die Referenz. Suite 166 grün.
   - ~~Offen in Phase 4: Verdrahtung in `run_design`/`kern`~~ — **Verdrahtung
     ERLEDIGT (30.08.2026), Abschnitt 12:** Drallprofil-Familie
     `Drall("nabenentlastung")` mit Randabflachung (K6),
     `run_design(free_vorticity=True)` mit s̄-/Ī-Konvektion je Iteration
     (ψ-Fixpunkt, gedämpft), Ī′-Term überall, Bragg-Hawthorne-Form
     außerhalb, voll ausgebildete Randprofile, Quellenmaske. K1 bitgenau
     (Testwächter auf drei Ebenen), Suite 181 grün, MHN-Freigabe
     unverändert reproduziert. Messungen und neue Befunde in Abschnitt 12;
     K4 (zweite Hälfte) und K5 bleiben offen — der Hebel liegt im
     periodischen Anteil (F1-Rest).
6. **Phase 5 — Abnahme** K1–K6, dann Zielfall-Export und Fortschreibung
   von PROJEKTSTAND/ÜBERGABE.

## 12. Phase 4 (30.08.2026): Verdrahtung, Messungen und drei neue Befunde

### 12.1 Was verdrahtet ist

- **`src/inverse_design/vortex.py` (neu):** `ConvectedSwirl` (s̄_in(ψ) samt
  Ableitung aus Stützpaaren an der VK-Linie, PCHIP, außerhalb konstant
  fortgesetzt; nicht monotones ψ ist ein Fehler, kein stiller Begrenzer),
  `convected_vorticity` (Gl. 10.2/10.3: stromauf s̄s̄′/r, im Blatt und
  stromab r·ω·s̄_in′), `fully_developed_psi` (1D-Newton mit Dämpfung und
  λ-Kontinuation für die Randprofile, Codestelle 4), `quintic_step`
  (Randabflachung K6).
- **`run_design(free_vorticity=True)`:** Wirbelterm am ψ-Feld des vorigen
  Durchlaufs (Fixpunkt, halbe Schrittweite), Aufschaltrampe wie beim
  periodischen Anteil (volles Aufschalten in Durchlauf 2 riss das
  Charakteristikenverfahren; Rampe wird als Begrenzer protokolliert,
  Konvergenz zählt erst nach Rampenende), Schichtterm und periodische
  Quellen auf den Blattbereich maskiert (Codestelle 1;
  `solve_periodic(source_region=...)` — **Kandidatennäherung**, s. 10.5),
  Randprofile aus dem 1D-Randwertproblem. Bei exakt konstantem
  Eintrittsdrall ist der Pfad **exakt** der Standardpfad (ptp = 0 ist der
  exakte Grenzfall, kein Toleranzvergleich) — K1 bitgenau auf
  Funktions-, Iterations- und Kettenebene getestet
  (`tests/test_vortex.py`, `tests/test_kern_wirbel.py`).
- **`kern.Drall("nabenentlastung", entlastung=…)`:** glatte Stufe
  6x⁵−15x⁴+10x³ mit ∂s̄/∂n = 0 an beiden Wänden (K6), durchflussgewichtet
  normiert; aktiviert das Wirbelmodell automatisch. `"exponent"` bleibt
  Diagnose (verletzt K6) und rechnet voreingestellt bitgleich wie bisher;
  `wirbelmodell=True` schaltet die Erweiterung für Messzwecke zu.

### 12.2 Befund 5 — die Stufe-A-Abströmung hat eine harte Variationsgrenze

Das voll ausgebildete Austrittsprofil (Scherfall der Gl. 10.3) erreicht bei
zu starker spannweitiger Arbeitsvariation **Rückströmung am Kranz** (c_z
durch null; die Nabe hat mehr Totaldruck behalten und übernimmt den
Durchsatz). Am Schwesterfall (D_a 2,4/ν 0,45/n 160/H 14/Q 17) existiert das
Profil für die Exponent-1-Scherung nur bis ≈ 3/4 der vorgegebenen Stärke —
**der Exponent-1-Fall ist mit gleichförmig drallfreiem Austritt (Variante a)
nicht abströmfähig.** Der Löser meldet das jetzt als Modellgrenze
(λ-Kontinuation im Randprofil-Newton; Monotonie-Wächter in `run_design`).
Folge für den Entwurf: die erreichbare Nabenentlastung ist durch c_z ≥ 0 am
Kranz begrenzt; darüber hinaus braucht es Stufe B (Restdrall an der Nabe
statt noch mehr Entlastung).

### 12.3 Befund 6 — die Bilanz sieht die Mittelströmungs-Erweiterung nicht

K4-Messreihe an der MHN-Maschine (mittel; Wächter überall ≤ 0,1 %,
grob ≤ 0,2 % — erste K4-Hälfte erfüllt):

| Fall | Rest (Modell AUS) | Rest (Modell AN) |
|---|---|---|
| Freiwirbel (Referenzniveau) | −0,25 % | — (exakt gleich, K1) |
| exponent 1,0 | −3,29 % | −3,11 % |
| nabenentlastung 0,35 | −0,46 % | −0,76 % |

**Der Linearisierungsrest bewegt sich kaum.** Das ist konsistent mit der
Theorie: der mittlere Anteil des Druckintegrals ist über die Stromfunktion
exakt an die Drallbilanz gekoppelt — unabhängig von den Wirbeltermen (der
Wächter beweist es); der Rest entsteht im **periodischen** Anteil, und
dessen Quellterme sind bis zur Klärung von F1 unverändert
(Kandidatennäherung „Quellen stromauf null" ist bilanzneutral). Die zweite
K4-Hälfte (−7,1 % → Freiwirbelniveau am Schwesterfall) ist damit **erst von
Phase 2 Teil 2 zu erwarten** — die Geometrie ändert sich durch die
Erweiterung trotzdem messbar (c_z-Umverteilung, anderes f): die Bilanz ist
für diesen Fortschritt schlicht das falsche Messgerät, genau wie es die
Auflösung von Befund 4 für die Skalierungsfrage war.

### 12.4 Befund 7 — Zielfall H15/ν 0,45: die Wand weicht, fällt aber noch nicht

Mit `Kanten("spannwinkel", (91,3, 70,7, 60,4), hk_anteil=0,42)`, Belastung
Standard, grob:

| Konfiguration | Ergebnis |
|---|---|
| Freiwirbel (Gegenprobe) | Abbruch VK, C_ξ = −3,35 |
| Entlastung 0,30 / 0,35 / 0,40 | Abbruch VK, C_ξ = −0,54 / −0,18 / −0,034 — **monoton fallend** |
| Entlastung 0,45, B = 7 | Abbruch VK (periodischer Anteil wächst je Durchlauf: −0,5 → −3,9; die Nabe verlangt trotz Entlastung (l/t)·c_L ≈ 2,3) |
| **Entlastung 0,45–0,50, B = 8–10** | **läuft durch** (kein Abbruch); stationärer Grenzzyklus df ≈ 0,39° > Toleranz 0,1°; Wächter 0,07 %, Rest −0,29 %, P ≈ 2,85 MW |
| dito, mittel | Abbruch VK — die Restspitze ist ein aufgelöstes Strömungsmerkmal |

Lesart: die Modellerweiterung wirkt genau in die richtige Richtung (die
VK-Rückströmspitze fällt um zwei Größenordnungen mit der Entlastung), aber
die verbleibende Spitze ist **periodisch** (Zerlegung am Abbruchpunkt:
mittlerer Anteil an der Nabe gesund, +2,3; der periodische Anteil wächst
iterativ). Auch K5 wartet damit auf den periodischen Anteil unter
konvektierter Wirbelstärke (F1-Rest) — und auf die Vorauslegungs-Suche
(B-/Spannwinkel-/Belastungswahl, Arbeitspunkt 4 der Übergabe; B = 7 ist an
der Nabe zu dünn besetzt). Der Grenzzyklus (df friert ein, ohne zu fallen
oder zu wachsen) ist als eigener numerischer Punkt notiert; die
ψ-Fixpunktdämpfung verkleinert ihn nur wenig — er lebt im
f↔Periodik-Kreis nahe der Machbarkeitsgrenze.

### 12.5 Konsequenz für die Reihenfolge

Phase 2 Teil 2 (periodischer Anteil unter konvektierter Wirbelstärke) ist
jetzt **der** Engpass für K4, K5 und die VK-Spitze gleichermaßen.
~~Beschaffung Dang & McCune (L1/L2)~~ — **L1 ist nicht beschaffbar
(30.08.2026)**; der Weg ist die eigene Herleitung mit L3 (Zangeneh 1996,
verifiziert, bestellbar) als Prüfstein — siehe Beschaffungsstand in
Abschn. 8. Parallel dazu sinnvoll: ~~K3-Referenz~~ (erledigt, 12.6) und die
Vorauslegungs-Kopplung (Entlastungsprofil und B-Wahl in `vorauslegung.py`).

### 12.6 K3 erfüllt (30.08.2026, später): Aktuatorkanal-Grenzfall

Nach dem Ausfall von L1 wurde gemäß „Testfälle zuerst" die K3-Referenz
vorgezogen: `Referenz/_wirbel/aktuator_kanal.py` löst das gekoppelte
System des beschaufelten Aktuatorkanals — HT84-II Gl. (36b)
(Tangentialität mit der mittleren Strömung allein, v_bl·∇α → 0 für
B → ∞) plus Ψ-Gleichung (37), verallgemeinert um den konvektierten
Wirbelterm der Gl. (10.2), mit den voll ausgebildeten 1D-Randprofilen —
auf eigenem (z, r)-Tensorgitter mit eigenem 5-Punkte-Stern und f-Marsch
(Heun) statt Charakteristikenverfahren: **keine geteilte Zwischengröße**
mit `src/`. Aus HT84-II übernommen und beachtet: im Aktuatorlimit ist
∂f/∂r an den Wänden **nicht** null (Gl. 38/39) — der f-Marsch bekommt
dort bewusst keine Randbedingung.

Selbstverifikation (Modulaufruf): schaufelloser Grenzfall auf 3e-13,
Konvergenzordnung 2,03 (ψ) / 2,02 (f), Ein-/Auslaufen in die 1D-Profile
~2e-4. (Fallstrick dabei, zweimal gefunden: `np.gradient` ist an Rändern
voreingestellt nur 1. Ordnung — `edge_order=2` setzen; und f-Ableitungen
nie über die Blattkanten hinweg zentral bilden — f ist außerhalb konstant
fortgesetzt, der Knick kostet sonst eine Ordnung. Das ist das
FD-Gegenstück zum Blocknaht-Befund 2 der Vorauslegung.)

**Abnahme:** `tests/test_aktuator_kanal.py` — `run_design` mit aktiver
Erweiterung (Nabenentlastung 0,3, mildes ω, Dicke 0, gleiches Gitter
91×21) konvergiert mit wachsendem B gegen die Referenz:
max|Δf| = 2,6e-2 / 1,1e-2 / 3,9e-3 / 2,7e-3 rad für B = 8/16/32/64
(Sättigung am gemeinsamen Diskretisierungsboden), max|Δψ|/ψ_b bis
1,5e-4, periodische Geschwindigkeit fällt 0,11 → 0,007. Damit existiert
das unabhängige Abnahmeinstrument für spannweitig veränderliche Arbeit,
das die Momentbilanz nicht sein kann (Befund 6) — und es bestätigt die
verdrahtete mittlere Strömung samt Camber-Kopplung im Grenzfall.
Suite: **183 grün.**

## 13. Phase 2 Teil 2 (30.08.2026, abends): Abgleich mit Zangeneh 1996 — die Kandidatennäherung ist die Secondary-Flow-Approximation

L3 ist eingetroffen und eingearbeitet
(`Literatur/95_Zangeneh_1996_Inverse-Design-Vaned-Diffusers-Inlet-Shear-Flows_JTM-118-385.pdf`;
im Folgenden **Z96**). Ergebnis in einem Satz: **Unsere verdrahtete
Formulierung (Abschn. 10 + Quellenmaske) ist term für term die
„Secondary Flow Approximation" von Z96 — die Kandidatennäherung aus
10.5 ist damit keine Vermutung mehr, sondern die publizierte, im
Z96-Appendix konsistent bewiesene Näherungsstufe.** F1 und F6 sind auf
diesem Niveau geklärt.

### 13.1 Was Z96 liefert

Z96 erweitert exakt unsere Verfahrenslinie (Hawthorne/Tan → Borges →
Zangeneh 1991) um gescherte Zuströmung, am Beispiel radialer
Diffusoren. Kernstück ist die Wirbeldarstellung (Z96 Gl. 6 = A9):

    Ω = (∇rV̄θ × ∇α)·δ_p(α) + (∇h̄₀ × ∇τ̄)

mit **umfangsgemittelten** h̄₀ (Bernoulli-Größe) und τ̄ (Driftfunktion),
konvektiert von der tangential gemittelten Strömung: V̄·∇h̄₀ = 0 (A7),
V̄·∇τ̄ = 1 (A8). Der Appendix beweist, dass die nächstliegende
allgemeinere Form mit vollen (ungemittelten) h₀, τ — sie stammt aus
Hawthorne & Tan 1987 (ICIDES-II) — **inkonsistent** ist: beim
Umfangsmitteln bleibt ein Term (∇h̃₀ × ∇τ̃)‾ übrig (A4), und die
r-Komponente (A5/A6) zeigt, dass der Clebsch-Skalar der gebundenen
Wirbelstärke dann nicht mehr rV̄θ wäre. Erst die Konvektion der
Bernoulli-Flächen durch die **mittlere** Strömung (Squire & Winter 1951;
Hawthorne 1967: „small shear large disturbance approximation") macht die
Darstellung konsistent. Vernachlässigt wird dabei genau eines: die
Verzerrung der Bernoulli-Flächen durch die Sekundärgeschwindigkeiten
selbst.

### 13.2 Abgleich mit Abschnitt 10 — mittlere Strömung (nachgerechnet)

Bei uns (rotierendes Blatt, inkompressibel) ist die konvektierte Größe
die Rothalpie: W̄·∇Ī = 0 (Abschn. 10.1) ersetzt A7; die Driftfunktion
erfüllt W̄·∇τ̄ = 1, und da τ̄ axialsymmetrisch ist, bleibt
c̄_m·∇τ̄ = 1. Beide Gradienten ∇Ī = Ī′∇ψ und ∇τ̄ liegen in der
Meridianebene, also ist ∇Ī × ∇τ̄ **rein umfangsgerichtet** mit

    (∇Ī × ∇τ̄)·e_θ = Ī′(ψ)·(ψ_z τ̄_r − ψ_r τ̄_z) = −r·Ī′(ψ),

denn c̄_m·∇τ̄ = (−ψ_z τ̄_r + ψ_r τ̄_z)/r = 1. **Das ist exakt der
konvektierte Term der Gl. (10.2)** — eine unabhängige Bestätigung der
hergeleiteten mittleren Strömung. Unsere Implementierung (Ī′ direkt am
ψ-Feld auswerten, Gl. 10.3 außerhalb) ist die inkompressible
Spezialisierung, die ohne τ̄-Feld auskommt; Z96 löst h̄₀ und τ̄ als
eigene Konvektionsgleichungen, weil dort h̄₀ nicht allein von ψ abhängt
(Kompressibilität).

### 13.3 Abgleich periodischer Anteil — F1 geklärt (SFA-Niveau)

In der SFA sind h̄₀ (bzw. Ī) und τ̄ **axialsymmetrisch** — der
Zusatzterm in Ω trägt **keinen periodischen Anteil**. Die periodische
Clebsch-Zerlegung v = ∇Φ̃ − S(α)∇rV̄θ und ihre Quellterme bleiben
unverändert; stromauf existieren keine Schaufelschichten, also sind die
periodischen Quellen dort null und der periodische Anteil dringt nur als
abklingendes Potential stromauf. **Das ist wörtlich die verdrahtete
Fassung** (Quellenmaske in `solve_periodic`, „Quellen stromauf null, im
Blatt unverändert"). Der frühere Status „plausibel, aber unbewiesen"
ist damit aufgehoben; Befund 6 (die Bilanz sieht die Erweiterung kaum)
ist im Nachhinein die Vorhersage der SFA: es **gibt** in dieser
konsistenten Näherung keine periodischen Zusatzquellen, die den
Linearisierungsrest verschieben könnten.

**Konsequenz für K4 (Revision):** Die zweite K4-Hälfte („der Rest des
Exponent-Schwesterfalls fällt von −7,1 % auf Freiwirbelniveau") beruhte
auf der Vor-SFA-Vermutung, der fehlende Wirbelanteil säße als
Quellterm im periodischen Anteil. Z96 zeigt: in der konsistenten
Näherungsstufe tut er das nicht — der Rest bleibt der
belastungsquadratische Linearisierungsrest (plus SFA-Grenzfehler,
13.5). K4 reduziert sich damit auf seine erste Hälfte (Wächter ≤ 0,1 %
in allen Fällen — **erfüllt**, Abschn. 12.3); das unabhängige
Fortschrittsinstrument ist K3 (**erfüllt**, Abschn. 12.6).

### 13.4 F6 geklärt: die dp-Formel bleibt

Z96 Gl. (9): h⁺ − h⁻ = V_bl·∇rV̄θ gilt „in an irrotational flow **or a
rotational flow in which h₀ is convected by the tangentially mean flow
field**" — also genau in unserer Stufe A. Damit bleiben Druckformel und
Kutta-Bedingung (W̄_bl·∇rV̄θ = 0 an der HK) unverändert gültig; F6 ist
auf SFA-Niveau geschlossen.

### 13.5 Die dokumentierte Grenze der SFA

Z96 validiert per 3D-Euler-Nachrechnung: die vorgegebene
Zirkulationsverteilung wird vom realen Fluid getroffen, **solange die
Bernoulli-Flächen unverzerrt bleiben** (dort bis ~50 % Sehne); wo die
Sekundärströmung sie stark verzerrt (Kranz/Druckseite, HK-Region),
weicht die erreichte Zirkulation ab. Die Verzerrung der Ī-Flächen durch
die Sekundärgeschwindigkeiten ist der bewusst vernachlässigte Effekt —
und der Kandidat für eine spätere Ausbaustufe: Z96 nennt im Schluss eine
inkompressible Fassung **mit** Bernoulli-Flächen-Verzerrung als bereits
entwickelt (Referenz dort nicht genannt — Rechercheauftrag L4, vgl.
Abschn. 8). Für die Bewertung unserer Fälle heißt das: die
VK-Spitze des H15-ν-0,45-Falls und die Kranz-HK-Marginalität des
Schwesterfalls sind **innerhalb** der SFA aufgelöste Strömungs- bzw.
Machbarkeitsmerkmale (Solidity, Abström-Grenze aus Befund 5), keine
fehlende Herleitung mehr; wo Sekundärverzerrung stark würde, ist die
SFA-Grenze als Modellgrenze auszuweisen.

### 13.6 Status nach Phase 2 Teil 2

Stufe A ist damit **vollständig und konsistent formuliert** (mittlere
Strömung: eigene Herleitung Abschn. 10, bestätigt durch Z96; periodischer
Anteil: SFA nach Z96; Abnahmen K1/K2/K3 erfüllt, K4 revidiert erfüllt,
K6 per Parametrisierung). Offen bleiben K5 (Zielfall — jetzt eine
Entwurfsraum-/Konvergenzfrage: Vorauslegungs-Kopplung, B-Wahl,
Belastungsform, ggf. Stufe B für Restdrall) und als spätere Ausbaustufen
die Bernoulli-Flächen-Verzerrung (L4) sowie Stufe B (Nachlaufflächen).
*(Nachtrag: K5 ist noch am selben Abend erreicht — Abschn. 14.)*

## 14. K5 (30.08.2026, nachts): der ν-0,45-Zielfall konvergiert

Die Vorauslegungskette ist ans Wirbelmodell gekoppelt
(`Referenz/_vorauslegung/vorauslegung.py`, Option `--entlastung`), und
damit ist der Zielfall erstmals durchgängig rechenbar:

    python Referenz\_vorauslegung\vorauslegung.py 15 21 180 --entlastung=0.45 --stufe=mittel

**H = 15 m, Q = 21 m³/s, n = 180 min⁻¹, ν = 0,45 (Hausstandard),
Entlastung a = 0,45 → B = 7 (automatisch), konvergiert in 22 Durchläufen
(mittel); Wächter „mittlerer Anteil" 0,00 %, Linearisierungsrest −0,87 %,
Leistung 2837 kW (Soll 2842, +0,16 % daneben), c_θ/u an der Nabe 0,89 < 1,
Export läuft durch, Austrittszustand ausgewiesen** (drallfrei, geschert;
kinetischer Mehrgehalt der Abströmung 17,8 % von g·H vor Saugrohrmischung
— der Preis der Entlastung, teils im Saugrohr rückgewinnbar).
Zweite konvergierende Auslegung: a = 0,45, B = 8, c_L (1,0/0,85/0,6) —
19 Durchläufe, Leistung 2842 kW (Soll exakt), Rest −0,69 %.

### 14.1 Was dafür zu bauen war

1. **Kettenkopplung:** `zustrom_zustand` liefert rcu(r) und die lokalen
   Meridiangeschwindigkeiten aus dem radialen Gleichgewicht (dieselben
   voll ausgebildeten 1D-Profile, die der Löser als Randwerte setzt);
   die c_L-Regel rechnet mit lokalem Drall und **sehnengemitteltem** c_m
   (Ein-/Austritt — die Stufe-A-Umverteilung ändert c_m am Kranz um
   Faktor ~2 über die Sehne). Machbarkeitswächter im Protokoll: c_θ/u an
   der Nabe (< 1) und Abström-c_z am Kranz (> 0, Befund-5-Grenze).
2. **Zwei neue Entwurfsregeln** (beide im Modul dokumentiert):
   - Die Spannwinkel-Kappe gilt an **allen drei** Stationen — mit
     Entlastung dreht sich das Solidity-Problem um (beobachtet: φ_Kranz
     105° bei φ_Nabe 66°), der Kranz übernimmt Arbeit bei fallendem c_m.
   - **B-Untergrenze = Nechleba-Anhalt** bei aktiver Entlastung: die
     Kappe allein ließe B = 4…5 zu, deren VK-Störamplitude
     (~ Belastung je Schaufel ~ 1/B) auf mittlerem Gitter reißt
     (gemessen: B = 5 bricht ab, B = 7/8 konvergiert).
3. **Grenzzyklus-Brecher** in `run_design` (nur bei `free_vorticity`,
   Standardpfad bitgleich): Stagnation von df über vier Durchläufe wird
   erkannt und durch Mittelung mit der Voriteration gebrochen
   (protokollierter Begrenzer). Wirkung: statt Einfrieren bei
   df ≈ 0,39° konvergiert der Zielfall in 22–33 Durchläufen.
4. **Leistungsnormierung iterativ** (`kern.entwerfen`, bis 3 Runden,
   Abbruch < 0,1 %): mit der Stufe-A-Umverteilung verschiebt sich die
   Durchflussgewichtung je Runde mit; eine Runde ließ ~1 % stehen.
   Exponent-Diagnosepfad unverändert (eine Runde, Basiszahlen bitgleich).

### 14.2 Das Entwurfsfenster (mittel, Stand heute)

| a (Entlastung) | Befund |
|---|---|
| < 0,45 | VK-Abbruch an der Nabe (c_θ/u ≳ 0,95) |
| **0,45–0,50** | **konvergiert** (B ≥ 7; bei 0,50 Kranz-Abström nur noch 1,5 m/s) |
| ≥ 0,55 | Kranzseite reißt (HK-nah) bzw. Befund-5-Grenze |

Das Fenster ist real, aber schmal, und der Austritts-Mehrgehalt bei
a = 0,45 beträchtlich (17,8 % von g·H als kinetische Scherenergie).
**Stufe B (Restdrall an der Nabe) bleibt der benannte Weg, beide Enden
zu entspannen** — weniger nötige Entlastung *und* mildere
Austrittsscherung; dann als eigenes Paket.

**Feinstufe (101×33, 3 Harm.): noch offen.** Die VK-Spitze schärft sich
mit der Auflösung weiter zu (dasselbe Verhalten wie in Befund 1) und
bleibt bei den mittel-konvergenten Konfigurationen hauchdünn negativ
(C_ξ = −0,04 bei B = 8/a = 0,45); Ausweichversuche laufen in den
**BlockageError der Vorlagendicke** (B ≥ 8 mit langen Sehnen — die
Dickenverteilung stammt weiter aus der MHN-Vorlage und skaliert nicht:
genau Lücke 2.2, „Dickenfamilie ohne Vorlage", Arbeitspunkt 3 der
Übergabe). Die Feinstufe hängt damit an zwei benannten eigenen
Baustellen (Dickenfamilie; ggf. Stufe B/L4 für die VK-Spitze), nicht an
der Stufe-A-Formulierung.

### 14.3 K5-Status (durch 14.4 überholt — dort der gültige Stand)

Konvergenz ✓ auf grob und mittel (fein offen, s. o.), Nabe unter der
Warnschwelle ✓, Leistung durchflussgewichtet getroffen ✓ (0,16 % bzw.
exakt), Export ✓, Austrittszustand ausgewiesen ✓. Die CFD-Reife ist
damit **nicht** mitbehauptet: der periodische Anteil rechnet die SFA
(Grenze 13.5), und die Geometrie ist ein erster Punkt im schmalen
Fenster, keine optimierte Auslegung.

### 14.4 Revision B (30.08.2026, spät): lokalisierte Entlastung — Anwenderbefund korrigiert den Erstentwurf

**Anwenderbefund an der 3D-Ansicht: „das Laufrad ist richtig schlecht" —
und das stimmt.** Der Erstentwurf hatte eine invertierte Umschlingung
(Kranz 72°, Nabe 18°), weil die Vollspannweiten-Rampe des
Entlastungsprofils die Arbeit monoton nach außen schiebt und die
durchflussgewichtete Normierung den Kranz dabei auf **117 % des
Freiwirbelniveaus** hebt (rcu 8,85 statt 7,54 m²/s) — der Kranz machte
*mehr* als beim Freiwirbel, genau dort, wo Spalt und Kavitation sitzen
und die Abströmung schon fast stand (1,9 m/s; 17,8 % g·H
Austrittsscherung). Dabei sitzt das Solidity-Problem (Befund 1) allein
an der Nabe.

**Korrektur:** `Drall("nabenentlastung")` hat jetzt den Parameter
`breite` (Spannweitenanteil der Entlastungszone; 1,0 = bisherige Rampe,
bitgleich): die glatte Stufe läuft nur über die nabenseitige Zone,
darüber bleibt das Profil flach auf dem Außenniveau. K6 gilt weiter
(Nullsteigung an beiden Wänden, glatter Zonenübergang; Testwächter
`test_entlastungszone_lokalisiert_und_erfuellt_k6`). Die Kette reicht
`--breite` durch (Vorgabe 0,4; für H15 gewählt: 0,3).

**Ergebnis (a = 0,40, Zone 0,3, B = 7):**

| Größe | Erstentwurf (Rampe) | Revision B |
|---|---|---|
| rcu Kranz | 8,85 m²/s (117 % FW) | 7,49 (99 % FW) |
| Umschlingung N/M/K | 17,5/48,3/**72,2°** | 20,6/**56,3**/47,2° |
| Austritts-Mehrgehalt | 17,8 % g·H | **3,7 %** g·H |
| Abström-c_z Kranz | 1,9 m/s | 5,2 m/s |
| c_θ/u Nabe | 0,89 | 0,82 |
| Konvergenz mittel | 22 Durchläufe | **15** |
| Rest (mittel) | −0,87 % | +0,43 % |
| **fein (101×33, 3 H.)** | **Abbruch (VK)** | **konvergiert, 22 Dl., Wächter 0,01 %, P 2841,8 kW (Soll exakt)** |

Die milderen Felder lösen nebenbei den Feinstufen-Blocker aus 14.2 —
**K5 ist damit auf allen drei Gitterstufen erfüllt** (Leistung exakt,
Export ✓, Austrittsausweis ✓; CFD-Reife weiterhin nicht mitbehauptet —
SFA-Grenze 13.5, Dicke aus der Vorlage). Export ersetzt in
`ausgabe_vorauslegung_H15_nu045/` (Revision B, `PROTOKOLL.txt`).
Merksatz für die Entwurfsregeln: **die Entlastung gehört dorthin, wo
das Problem sitzt** — eine Vollspannweiten-Rampe beantwortet ein
Nabenproblem mit einem Kranzproblem.

### 14.5 Revision C (31.08.2026): harmonisierte Blattform — die Nabensehne gehört zur Entlastung dazu

**Zweiter Anwenderbefund an der 3D-Ansicht (zu Recht): Revision B hat
eine „chaotische" Mittelfläche — Umschlingung 21/56/47° mit bis zu
9,5°/Schnitt am Zonenrand.** Ursache: Die entlastete Nabe arbeitet bei
c_θ/u ≈ 0,9 fast axial (wenig f-Steigung), und die c_L-Regel mit
cl_Nabe = 1,2 gab ihr obendrein die kürzeste Sehne — beides zusammen
drückt die Naben-Umschlingung auf 21° gegen 56° in der Mitte. Milder
oder breiter entlasten ändert daran wenig (gemessen: Spread bleibt
2,4–3,0). **Der wirksame Hebel ist die Sehnenverteilung:** das c_L-Ziel
der entlasteten Nabe gehört gesenkt (sie hat die Reserve ja), damit die
Nabensehne wächst und die Umschlingung anschließt.

**Revision C: a = 0,40, Zone 0,30, c_L (0,65/0,90/0,65), B = 7 —
fein konvergent** (17 Durchläufe, Wächter 0,00 %, P 2845,5 kW,
c_θ/u = 0,84): Nabensehne 0,86 m (Solidity 2,0), Umschlingung
**38 → 58 → 47° als glatter Bogen** (max. 3,9°/Schnitt, kein
Zonenknick). Export jetzt auf **fein** ersetzt (Revision C,
`PROTOKOLL.txt` mit Revisionshistorie).

Dabei korrigiert: die früher berichteten „99 % Freiwirbelniveau am
Kranz" waren die **Vorgabeform vor der Leistungsnormierung**; nach der
Normierung liegt der Kranz bei ≈ 107 % (Revision B wie C — gegenüber
117 % der Vollrampe weiterhin die halbe Überhöhung). Merksatz als
Ergänzung zu 14.4: **Entlastung, Zonenbreite und Naben-c_L-Ziel sind
ein Tripel** — wer die Nabe vom Drall entlastet, muss ihr Sehne
zurückgeben, sonst reißt die Blattform auf.

### 14.6 Stand am Sitzungsende 31.08.2026: Blattform-Abnahme offen

**Auch Revision C hat der Anwender an der 3D-Ansicht verworfen** —
dritter Verwurf in Folge (A: Kranz-Überlast/invertierte Umschlingung;
B: Zonenknick/Nabensehne zu kurz; C: Form insgesamt noch nicht gut,
ohne dass die Beanstandung weiter präzisiert wurde — Fortsetzung in der
nächsten Sitzung vereinbart). Präziser Status damit:

- **K5 im Sinne der festgelegten Kriterien ist erfüllt** (Konvergenz
  auf allen Stufen, c_θ/u < 1, Leistung, Export, Austrittsausweis) —
  aber die Kriterien messen Rechenbarkeit, nicht Blattgüte. **Die
  Entwurfs-/Formabnahme durch den Anwender steht aus** und ist der
  eigentliche Maßstab.
- Verbleibende bekannte Abweichungen vom klassischen Kaplan-Bild:
  Umschlingungs-Maximum in der Mitte statt monoton fallend von der
  Nabe (inhärente Stufe-A-Signatur der entlasteten Nabe), Kranz nach
  Normierung ≈ 107 % FW, Dicke aus der MHN-Vorlage (Lücke 2.2),
  Sehnenverteilung aus groben c_L-Dreipunktzielen.

**Kandidaten für die nächste Sitzung** (Reihenfolge = Vorschlag):

1. **Formreferenz klären:** Die gebaute ν-0,45-Maschine des Anwenders
   als *Blattform-Referenz* heranziehen (Umschlingungs- und
   Sehnenverlauf der realen Schaufel neben den Entwurf legen). Das ist
   **kein** Verstoß gegen D14 — kalibriert wird nichts am Modell; es
   wird nur das Entwurfsziel (Form) präzisiert, statt es aus
   Dreipunkt-c_L-Zielen zu raten. Dazu vom Anwender: Was genau stört an
   Revision C (Nabenpartie? Mittenbuckel? Verwindung? Sehnenverlauf?).
2. **Stufe B (Restdrall an der Nabe):** weniger nötige Entlastung →
   Nabe arbeitet wieder → monotonere Umschlingung, mildere
   Austrittsscherung. Der seit Phase 0 benannte Weg, wenn Stufe A an
   die Formgrenze stößt — die Herleitung (Neumann-Austritts-RB,
   Nachlaufflächen, F5) ist skizziert (Abschn. 5).
3. **c_L-/Belastungsziele als glatte Spannweitenprofile** statt
   Dreipunkt-Tripel (die Kette blendet heute N/M/K — feinere Kontrolle
   über den Sehnenverlauf).
4. Dickenfamilie (Lücke 2.2) — unabhängig fällig.
