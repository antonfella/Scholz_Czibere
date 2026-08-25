# Orakelabgleich gegen die Referenzimplementierung

Stand 14.08.2026. Die GPL-Referenz wird **ausgeführt** und Zahl gegen Zahl gestellt; ihr
Quelltext dient nicht als Vorlage. Das ist nach Entscheidung D4 ausdrücklich vorgesehen und löst
keine Verteilungspflicht aus (`PHASE0_Referenzimplementierung.md`, Abschnitt 1). Die eigene
Implementierung war zum Zeitpunkt dieses Abgleichs bereits fertig.

## Aufbau

| | |
|---|---|
| Laufzeitumgebung | GNU Octave 11.3.0, portabel unter `C:\Users\Mr.X\Tools\octave-11.3.0-w64` |
| Treiber | `_orakel/run_oracle.m` — Parameterblock aus `Design_Turbine_Francis.m`, Kernschleife ohne Ausgabeteil |
| Ersatzfunktion | `_orakel/nanmean.m` (fehlt in Octave, wird von `checkConv.m` gebraucht) |
| Ergebnisdatei | `_orakel/orakel_francis.mat` |
| Fall | n_q = 0,2396, Q = 40 m³/s, H = 380 m, ω = 53,856 s⁻¹, B = 13, Auflösung R = 5 |
| Gitter | 161 × 33, Schaufel auf den ξ-Linien 32…80, 4 Harmonische |
| Lauf | 16 Iterationen, 111,5 s |

Der Ausgabeteil (`outputResults.m`) wurde übersprungen: er wird für den Zahlenvergleich nicht
gebraucht und verlangt `interp1` mit `makima`, das Octave nicht kennt.

---

## Ergebnis 1 — Die Koeffizientenformeln stimmen bitweise

Mit **derselben** Metrik und **denselben** Ableitungen wie das Orakel:

| Größe | Wertebereich im Orakel | maximale relative Abweichung |
|---|---|---|
| µ | −18,8 … +39,4 | **1,8·10⁻¹⁶** |
| ν | −53,4 … +3,2 | **6,7·10⁻¹⁷** |
| µ̃ | −30,4 … +38,0 | **0** |
| ν̃ | −18,3 … +52,5 | **0** |

Maschinengenauigkeit. Die aus LA20 Gl. (23)/(24) und (32)/(33) hergeleiteten Formeln sind
identisch mit denen der validierten Referenz.

**Die Vorzeichenfalle ist damit unabhängig bestätigt.** Die Gegenprobe

```
µ̃ − µ  =  2 · (∂ξ/∂r) / r        (nach Herausrechnen der ln(1/B_f)-Terme)
```

geht mit einer relativen Abweichung von 1,8·10⁻¹⁶ auf. Fallstrick 4.1 — der 1/r-Term trägt bei µ
ein Minus, bei µ̃ ein Plus, weil die mittlere Strömung dem Stokes'schen Stromfunktionsoperator und
der periodische Anteil dem gewöhnlichen Laplace-Operator folgt — ist damit nicht nur hergeleitet,
sondern am fremden Code gemessen.

---

## Ergebnis 2 — Der offene Prüfpunkt ist entschieden: **B_f steht auf der rechten Seite**

Das war die einzige verbliebene Sachdifferenz zwischen Zangeneh 1991 und Leguizamón & Avellan
2020 (`GLEICHUNGSABGLEICH.md`, Ergebnis 6.3): Z91 Gl. (46) führt den Blockagefaktor im Quellterm
**nicht**, LA20 Gl. (22) **schon**.

Die Referenz speichert ihren Quellterm; der Vergleich ist damit direkt:

| Variante | maximale relative Abweichung zum Orakel |
|---|---|
| **mit B_f** (LA20 Gl. 22) | **0,000·10⁰ — exakt null** |
| ohne B_f (Z91 Gl. 46) | 1,58·10⁻¹ |

Der Unterschied beträgt im Schaufelgebiet bis zu **15,8 %** des Quellterms; der Blockagefaktor
liegt dort zwischen 0,836 und 1,000.

> **Festlegung: B_f wird auf der rechten Seite der Ψ-Gleichung mitgeführt.** Der Schalter
> `blockage_on_rhs` in `inverse_design.meanflow.solve_mean_flow` bleibt bestehen, seine
> Voreinstellung `True` ist damit belegt und nicht mehr nur begründet.

Anmerkung zur Einordnung: Z91 gibt nur die krummlinige Endform im Anhang an, während LA20 die
Herleitung ausschreibt und gegen Navier-Stokes validiert. Der Befund spricht dafür, dass Z91 an
dieser Stelle unvollständig gesetzt ist — dieselbe Art Mangel wie der Satzfehler in β
(`GLEICHUNGSABGLEICH.md`, Ergebnis 6.2). Er ist damit **nicht** bewiesen, aber die Beweislast hat
sich verschoben.

---

## Ergebnis 3 — Die Stromfunktion stimmt

Gelöst mit den Randwerten und dem Quellterm des Orakels, damit die Abweichung allein aus der
Diskretisierung des elliptischen Operators und dem linearen Löser stammt. Bezugsgröße ist die
Spanne von Ψ (0 … 6,3662 = Q/2π).

| verwendete Metrik | maximale Abweichung | Effektivwert |
|---|---|---|
| Metrik des Orakels | **4,8·10⁻⁵** | 6,8·10⁻⁶ |
| eigene Metrik | 8,0·10⁻⁴ | 1,1·10⁻⁴ |

Mit identischer Metrik reproduziert der eigene Assemblierer die Referenzlösung auf fünf Stellen.
Die zehnfach größere Abweichung mit eigener Metrik ist die Diskretisierungsdifferenz — siehe
Ergebnis 4.

---

## Ergebnis 4 — Die Metrik weicht ab, und zwar genau dort, wo es vorhergesagt war

| Größe | maximale relative Abweichung |
|---|---|
| γ | 1,1·10⁻³ |
| β | 9,3·10⁻³ |
| α | 3,5·10⁻² |
| τ | 4,2·10⁻² |
| σ | 5,7·10⁻² |

Die größten Abweichungen liegen auf den ξ-Linien **79, 81, 33, 80, 31, 32** — die Schaufel reicht
von 32 bis 80. Also **exakt an Vorder- und Hinterkante**, und dort wechselt die Gitterschrittweite
(nachgeprüft: Sprünge in dξ bei den Indizes 30…37).

Das ist Fallstrick 4.5, am realen Gitter gemessen: die Referenz verwendet im Inneren die
Zweipunktform ohne Mittelterm, die auf nicht-äquidistantem Gitter nur erster Ordnung ist, und ihr
ξ-Gitter ist zonenweise verschieden mit Sprüngen genau an den Kanten. Vorhergesagt aus der
Codeanalyse in Phase 0, jetzt quantifiziert.

**Zur Güte der eigenen Metrik auf diesem Gitter:** das Laplace-Residuum einer harmonischen
Funktion hat einen Median von 0,5 % (bezogen auf k²·|f|); die Ausreißer sitzen isoliert in der
Ecke Hinterkante–Kranz, wo der Schrittweitensprung auf die Wand trifft. Das Gitter selbst ist
gutartig — Streckungsverhältnis 2,0, Schiefe bis 0,62.

---

---

## Ergebnis 5 — Die Bausteine des periodischen Anteils stimmen

Mit den gespeicherten Ableitungen des Orakels:

| Größe | maximale relative Abweichung |
|---|---|
| ζ nach LA20 Gl. (34) | **exakt null** |
| ∇²(rC̄θ) nach LA20 Gl. (31) | 1,5·10⁻² max, 3,0·10⁻³ rms — **ohne die je vier Randlinien** |

Die ζ-Formel ist damit bestätigt. Beim Laplace-Operator liegen die Abweichungen wieder auf den
ξ-Linien 80, 32, 34, 78, 79, 33 — Vorder- und Hinterkante, also erneut Fallstrick 4.5.

---

## Ergebnis 6 — **Ungelöst: ein Faktor B in der rechten Seite des periodischen Anteils**

Das ist der gewichtigste und zugleich unabgeschlossene Befund dieses Abgleichs.

### Der Sachverhalt

Löst man die Gleichung für Φⁿ mit den Randwerten und den Bausteinen des Orakels, aber mit der
rechten Seite **nach Borges Gl. (10a)/(11a)**, so ist das Ergebnis systematisch um den Faktor
B = 13 größer:

| Harmonische | Verhältnis eigen zu Orakel |
|---|---|
| n = 1, cos / sin | 12,64 / 13,88 |
| n = 2, cos / sin | 13,51 / 12,80 |

Mit einem zusätzlichen Faktor 1/B auf der rechten Seite sinkt die Abweichung auf 1,4–2,2 % rms —
also auf das Niveau der Diskretisierungsdifferenz. **Der Faktor ist exakt B.**

### Was die Quellen sagen

Die veröffentlichten Gleichungen enthalten **kein** 1/B:

* **Borges Gl. (10a)/(11a)**, aus dem Faksimile abgelesen (`_abgleich/Borges_S348_rechts.png`).
* **LA20 Gl. (11) bzw. (30)**: RHS = e^(−inBf)/(inB)·∇²rC̄θ − e^(−inBf)·ζ.
* **Eigene Herleitung**, unabhängig geführt: aus Borges Gl. (8a) mit
  δ_p(α) = Σ_m e^(imBα) und S(α) = Σ_(m≠0) e^(imBα)/(imB), Entwicklung nach e^(ikBθ) und
  Übergang zur reellen Form über a_k = 2·Re(Φ_k), b_k = −2·Im(Φ_k). Das reproduziert Borges
  (10a)/(11a) termgenau — ohne 1/B.

Der Referenzcode trägt das 1/B dagegen in beiden Reihen.

### Was der physikalische Test sagt — und er widerspricht

Prüfstein ist die Drallbilanz: das aus der Druckdifferenz integrierte Drehmoment muss das aus
Euler treffen. Drallbilanz: **2 762 059 Nm** (148,75 MW).

| Skalierung des periodischen Anteils | Drehmoment aus Δp | Abweichung |
|---|---|---|
| ohne periodischen Anteil | 2 748 586 Nm | −0,49 % |
| **Orakel** (mit 1/B) | 2 739 341 Nm | **−0,82 %** |
| **Borges** (ohne 1/B, B-fach größer) | 2 628 406 Nm | **−4,84 %** |

Die Borges-Skalierung verschlechtert die Drallbilanz um das Sechsfache. Das spricht dafür, dass
der periodische Anteil klein sein **muss** — also für die Skalierung des Orakels.

Zur Größenordnung: beim Orakel erreicht c_θ,bl bis 4,5 % der mittleren Meridiangeschwindigkeit,
mit Borges-Skalierung 59 %.

### Bewertung

**Der Widerspruch ist nicht aufgelöst.** Beide Seiten haben Gewicht:

* Für Borges: zwei unabhängige Veröffentlichungen und eine eigene Herleitung sagen dasselbe.
* Für das Orakel: der einzige verfügbare physikalische Prüfstein fällt deutlich zu seinen Gunsten
  aus, und der Code ist gegen Navier-Stokes validiert.

Möglichkeiten, die ich **nicht** ausschließen kann: eine Normierungskonvention für Φ, die ich in
keiner der beiden Arbeiten gefunden habe; ein Fehler in meiner Ablesung oder Herleitung; oder ein
Fehler im Referenzcode, der in der Validierung nicht auffiel, weil sie überwiegend die mittlere
Strömung prüft.

> **Vorgehen bis zur Klärung:** Die eigene Implementierung folgt den **veröffentlichten
> Gleichungen** (ohne 1/B), weil sie aus zwei Quellen und einer eigenen Herleitung übereinstimmend
> belegt sind. Der Faktor ist über einen Schalter zugänglich zu machen, damit beide Fassungen
> gerechnet werden können — **nicht** stillschweigend eine wählen.
>
> **Entschieden wird die Frage durch die AGARD-Abnahme.** Der periodische Anteil *ist* die Wirkung
> der endlichen Schaufelzahl; im 2D-Grenzfall hängt die Umlenkung eines Gitters unmittelbar davon
> ab. Ein Vergleich gegen Schlichtings Abwindtafeln beziehungsweise das durchgerechnete Beispiel
> in AGARD-AG-220 trennt die beiden Fassungen um Größenordnungen. Das hebt die Dringlichkeit von
> `PHASE3_Verifikationsdaten.md` deutlich an.

---

## Was noch aussteht

1. **Periodischer Anteil und Mittelfläche** gegen das Orakel. Die Felder liegen in
   `orakel_francis.mat` (Φ-Harmonische ab Spalte 30, v_bl in 25…27, f in Spalte 7 — 1-basiert).
2. **Drehmoment** gegen den Orakelwert — der Ausgabeteil müsste dafür in Octave lauffähig gemacht
   werden (`makima` durch `pchip` ersetzen).
3. Der Abgleich ersetzt **nicht** die Abnahme gegen AGARD-AG-220. Das Orakel ist eine
   Implementierung derselben Methodenfamilie; es findet Rechenfehler, nicht Denkfehler. Die
   unabhängige Prüfung gegen ein anderes Verfahren steht weiterhin aus
   (`PHASE3_Verifikationsdaten.md`).

## Reproduktion

```powershell
$oct = "C:\Users\Mr.X\Tools\octave-11.3.0-w64\mingw64\bin\octave-cli.exe"
cd Referenz\_orakel
& $oct --no-gui --quiet run_oracle.m
```
