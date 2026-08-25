# CFD-Plan MHN-1680

Stand **14.08.2026**. Rechenplan zur Validierung des Inversentwurfs aus
[`Referenz/_mhn/CFD_UEBERGABE.md`](../Referenz/_mhn/CFD_UEBERGABE.md). Dieses
Dokument legt Gebiete, Netz, Randbedingungen, Läufe und **die Annahmekriterien
vor der ersten Rechnung** fest.

---

## 1. Was diese Rechnung beantworten soll

Genau eine Frage, und sie steht in `CFD_UEBERGABE.md` §5:

> **Ist der Austrittsdrall r·c_θ hinter der Hinterkante über den ganzen Radius
> null?**

Alles andere ist Beiwerk. Wirkungsgrad und Fallhöhe stimmen bei fast jedem
vernünftigen Laufrad ungefähr und können das Verfahren nicht widerlegen. Die
radiale Verteilung des Restdralls dagegen ist punktweise vorgegeben, und ihre
*Signatur* — gleichmäßig, mittig, oder wandnah — ordnet eine Abweichung
unmittelbar einer Ursache zu.

Zweitfrage: die Druckdifferenz über der Sehne gegen `MHN1680_belastung.csv`.
Drittfrage: der hydraulische Wirkungsgrad — dazu Abschnitt 10, er ist ohne
Saugrohr **nicht vollständig zu beantworten**.

## 2. Gebiete — was wir brauchen

**Ein einziges Rechengebiet: ein Schaufelkanal, 60°-Sektor, Ringraum.**

| | |
|---|---|
| Gebiet | Ringkanal r ∈ [0,378 ; 0,840] m, 60°-Sektor, **eine** Schaufel |
| Nabe und Kranz | exakte Zylinder, **konstanter Radius über die ganze Länge** |
| Achsiale Erstreckung | z = 2,1968 … 4,4639 m (Solverkonvention, Abschnitt 3), Länge 2,267 m |
| Vorderkante | z = 2,7071 (Nabe) … 2,9037 (Kranz) — 0,197 m Pfeilung |
| Hinterkante | z = 3,2858 (Kranz) … 3,3057 (Nabe) — nahezu radial |
| Zellzonen | eine, `cellZone all`, komplett rotierend (MRF) |

Dass Nabe und Kranz **exakt zylindrisch** sind, ist der Glücksfall dieser
Aufgabe: das Meridiangebiet ist ein gerader Ringspalt, es gibt keine Kontur zu
treffen. Ein- und Auslaufebene werden deshalb an die Enden der gelieferten
Kontur gelegt (`MHN1680_kanal.csv`), ohne jede Extrapolation.

**Abstand zur Schaufel, in Teilungen gerechnet** — das ist das Maß, das zählt,
weil die Potentialstörung der Schaufelreihe wie exp(−2π·x/Teilung) abklingt:

| | Teilung | Abstand | in Teilungen | Reststörung |
|---|---|---|---|---|
| Einlauf → VK, Kranz | 0,880 m | 0,704 m | 0,80 | 0,6 % |
| Einlauf → VK, Nabe | 0,396 m | 0,510 m | 1,29 | 0,03 % |
| HK → Auslauf, Kranz | 0,880 m | 1,178 m | 1,34 | — |
| HK → Auslauf, Nabe | 0,396 m | 1,158 m | 2,93 | — |

Ausreichend. Eine Verlängerung ist nicht nötig.

### Was wir ausdrücklich **nicht** brauchen

| Gebiet | Warum nicht |
|---|---|
| **Leitapparat / Spirale** | Das Drallprofil am Eintritt ist genau das, was der Leitapparat zu liefern hätte. Als Randbedingung vorzugeben hält Leitapparatverluste aus dem Vergleich heraus — das ist für eine Laufradvalidierung **sauberer**, nicht bequemer. |
| **Spaltströmung am Kranz** | Der Entwurf kennt keinen Spalt. Ein Spalt würde ausgerechnet die kranznahe r·c_θ-Verteilung verwischen — eine der drei Diagnosesignaturen. |
| **Volle 360°-Rechnung** | Zulauf axialsymmetrisch und stationär, Geometrie periodisch. Der 60°-Sektor ist für dieses Problem nicht genähert, sondern **exakt**. |
| **Instationär / Rotor-Stator** | Eine einzige Reihe, kein Stator, keine Umfangsstörung stromauf. MRF hat hier seine übliche Schwäche (Abhängigkeit von der eingefrorenen Rotorlage) **nicht** — es gibt keine Relativlage. |
| **Saugrohr** | Für die Hauptfrage nicht nötig. Für η_h der *Maschine* dagegen unentbehrlich — siehe Abschnitt 10, das ist eine offene Entscheidung. |

## 3. Koordinatensystem — hier liegt die Falle

`PROJEKTSTAND.md` Fallstrick 5: die `.rtzt`-Datei hält die Drehrichtung nicht
fest, und beim Umdrehen der Achse müssen **z und θ gemeinsam** gespiegelt
werden, sonst wechselt die Händigkeit (empirisch 68,8° Abweichung statt 6,1°).

**Die Regel für die CFD lautet deshalb: gar nicht transformieren.** Die
Geometrie wird nicht aus der `.rtzt` zurückgerechnet, sondern direkt aus den
Auslegungsfeldern `mesh.z` und `erg.f` gebaut — also aus genau dem System, in
dem die Drehmomentbilanz mit +26 879 Nm aufgeht. Umgesetzt in
`Referenz/_mhn/als_curve.py` und `als_stl.py`.

| Größe | Wert im CFD-System |
|---|---|
| Durchströmrichtung | **+z** |
| Drehachse, Drehrate | `axis (0 0 1)`, ω = **+20,944 rad/s** (`omega 200 [rpm]`) |
| Eintrittsdrall r·c_θ | **+2,2399 m²/s** (gleicher Sinn wie die Drehung) |
| Umschlingung an der HK | **−65,40° / −63,43° / −58,53°** (Nabe / Mitte / Kranz) |
| Drehmoment auf das Laufrad um +z | **+26 879 Nm** gesamt, **+4 480 Nm je Schaufel** |

**Korrektur gegenüber der ersten Fassung dieses Dokuments:** dort stand die
Umschlingung mit **positivem** Vorzeichen, hergeleitet über ein zusätzliches
`flipped_axis()`. Das ist falsch. `entwurf_final.als_rtzt` spiegelt beim
Schreiben **nur z** (`theta_Datei = f_Entwurf`), nicht θ — im Auslegungssystem
ist die Umschlingung deshalb ebenso negativ wie in der Datei. Die Schaufel
wickelt entgegen der Drehrichtung, was für ein Axiallaufrad der Normalfall ist.
Gemessen, nicht angenommen.

**Drei Zwangsprüfungen im Konverter** (als `assert`, nicht als Kommentar):

1. Umschlingungswinkel des vernetzten Blattes gegen +67,21° / +63,83° / +57,06°.
2. Eintrittsdrall und ω haben **dasselbe** Vorzeichen (sonst wäre es eine Pumpe).
3. Nach dem Lauf: das CFD-Drehmoment um +z ist **positiv**. Kommt der Betrag
   richtig und das Vorzeichen falsch heraus, ist die Händigkeit gekippt — genau
   Fallstrick 5.

## 4. Schaufeldaten, gemessen

Direkt aus `MHN1680_inverse.rtzt` (20 Schnitte × 120 Punkte):

| span | r [m] | Δz_ax | wahre Sehne | Teilung | Solidität | d_HK | d_max |
|---|---|---|---|---|---|---|---|
| 0,00 | 0,3780 | 0,598 | 0,764 | 0,396 | **1,93** | 9,91 mm | 72,6 mm |
| 0,21 | 0,4753 | 0,531 | 0,777 | 0,498 | 1,56 | 9,72 | 64,6 |
| 0,47 | 0,5968 | 0,466 | 0,816 | 0,625 | 1,30 | 10,35 | 54,8 |
| 0,74 | 0,7184 | 0,417 | 0,858 | 0,752 | 1,14 | 9,45 | 45,6 |
| 1,00 | 0,8400 | 0,382 | 0,921 | 0,880 | **1,05** | 9,23 | 36,4 |

Achtung bei der Sehnendefinition: `PROJEKTSTAND.md` §2 nennt die stumpfe
Hinterkante „1,7…2,4 % der Sehne" — das bezieht sich auf die **meridionale**
Sehne Δz_ax. Auf die **wahre** Sehne (Bogenlänge) bezogen sind es 1,0…1,3 %.
Beides ist richtig, es sind zwei Bezugsgrößen.

Strömungskennzahlen, daraus:

| r [m] | u = ωr | c_θ,ein | w_1 | w_2 | Re_Sehne | u_τ | y(y⁺=1) | y(y⁺=30) |
|---|---|---|---|---|---|---|---|---|
| 0,378 | 7,92 | 5,93 | 7,07 | 10,43 | 6,1·10⁶ | 0,390 | 3,4 µm | 101 µm |
| 0,597 | 12,50 | 3,75 | 11,07 | 14,22 | 8,9·10⁶ | 0,517 | 2,5 µm | 76 µm |
| 0,840 | 17,59 | 2,67 | 16,40 | 18,86 | 1,3·10⁷ | 0,666 | 2,0 µm | 59 µm |

(ν = 1,31·10⁻⁶ m²/s bei 10 °C, ρ = 1000 kg/m³ und g = 9,81 m/s² wie in der
Auslegung.)

## 5. Netz

### Werkzeugentscheidung, Stand 15.08.2026

**Vernetzt wird unstrukturiert — snappyHexMesh (vorhanden) bzw. cfMesh
(nachzuinstallieren), nicht SchaufelNetzer.** Entscheidung des Anwenders,
nachdem der strukturierte Weg zwar den O-Block sauber hinbekam, aber an den
H-Blöcken hängenblieb.

Was der Umweg trotzdem eingebracht hat: die beiden **Geometriefehler** aus
Abschnitt 5d wurden nur deshalb gefunden, weil ein strenger Vernetzer hart
abbricht statt still zu verschmieren. Die reparierte Geometrie
(`als_curve.py` → `als_stl.py`) ist die Grundlage für **jeden** Vernetzer.

Was der Wechsel kostet:

- **`cyclicAMI` statt `cyclic`.** Weder snappyHexMesh noch cfMesh erzeugt
  knotengleiche periodische Ränder. Die beiden Flächen sind geometrisch exakt um
  −60° gegeneinander gedreht (geprüft: 3,4·10⁻¹³ mm), die AMI-Zuordnung ist also
  wohldefiniert; bei gleicher Verfeinerung beiderseits liegen die Gewichte nahe 1.
  **Zu protokollieren, nicht zu fürchten** — aber die Abweichung von 1 geht
  unmittelbar in die gemessene Umfangsgröße r·c_θ ein und gehört deshalb in
  `CFD_ERGEBNIS.md`.
- Kein O-Netz um die Schaufel, also mehr Zellen für dieselbe Wandauflösung.

Der Restblocker des strukturierten Wegs war eingegrenzt und nicht behoben: alle
vier H-Blöcke degenerieren an der Nabe (min. Orthogonalität 0,01…0,08°), der
O-Block ist einwandfrei (+2,8·10⁻⁷, 44°). Die O-Block-Dicke war nachweislich
**nicht** die Ursache. Nächster Verdacht wäre die Gebietslänge gewesen: die
Referenz-Config des Werkzeugs fährt 8 mm Ein- und Auslauf, wir brauchen 700 bzw.
1200 mm. Das ist eine offene Spur, kein erledigter Punkt.

### Was SchaufelNetzer geboten hätte

Unter
`C:\Users\Mr.X\Documents\GitHub\SchaufelNetzer` liegt ein fertiger
strukturierter Turbomaschinen-Vernetzer (v0.2.0, 08.07.2026), der genau diese
Aufgabe löst. Nachgeprüft am 14.08.2026: **10/10 Regressionstests grün in
102 s.**

Was er kann und was uns das erspart:

| | |
|---|---|
| Topologie | **O4H** — O-Block um die Schaufel plus vier H-Blöcke, rotatorisch periodisch |
| Arbeitsebene | konform abgerollt, `m′ = ∫dm/r` — Winkel bleiben erhalten, Periodizität ist eine reine Verschiebung |
| Periodenränder | **knotengleich per Konstruktion** (R7): unterer Rand = oberer − Teilung, eine Subtraktion je Knoten, Test mit `atol 1e-12` |
| gekrümmte Periodenränder | vorhanden — genau der Fall Umschlingung > Teilung (dort 49° > 33°, **bei uns 67,2° > 60°**) |
| O-Block | In-House hyperbolischer Marschierer, konkav-limitierte Front-Dissipation, wandorthogonal, erste Zellhöhe ±5 % vom y⁺-Ziel |
| Glättung | gekoppelte Multiblock-Winslow-Glättung mit Hilgenstock-Randkontrolle — Knick an Blockgrenzen p95 ≈ 4°, Zellhöhensprung 1,2× |
| Qualität | hartes Gate (Jacobian > 0 nicht abschaltbar), Abbruch statt stillem Durchwinken |
| Reproduzierbarkeit | Config-Hash + Mesh-Hash (SHA-256 über alle Knoten), Determinismus bit-identisch getestet |

Das ist deutlich mehr, als ein Wegwerfskript erreicht hätte — insbesondere der
hyperbolische Marschierer und die gekoppelte Glättung. Die knotengleiche
Periodizität, das Hauptargument für ein strukturiertes Netz, ist dort bereits
das tragende Konstruktionsprinzip.

**Unser Fall ist leichter als sein Testfall.** Dort: Diagonalmaschine, 11
Schaufeln, gekrümmte Meridiankontur. Bei uns sind Nabe und Kranz exakte Zylinder,
die Stromflächen also konzentrische Zylinder mit r = const — dann ist
`m′ = z/r` und die konforme Abbildung wird trivial.

**Rückfallweg**, falls die Anpassung klemmt: snappyHexMesh nach der Vorlage
`etc/templates/inflowOutflowRotating` mit `cyclicAMI` statt `cyclic`. Dann aber
die AMI-Konservativität (`AMIWeights`) mitprotokollieren — und die
Umfangsrichtung, in der wir den Drall messen, ist genau die verschmierte.

### Topologie

Je Zylinderschnitt r = const, abgewickelt in (z, r·θ):

- **O-Block** um die Schaufel — trägt die Grenzschichtlagen, fasst die gerundete
  Vorderkante und die stumpfe Hinterkante sauber.
- **H-Blöcke** stromauf, stromab und beidseits bis zu den Periodenrändern.

**Wichtig:** die Periodenränder sind **keine θ = const-Flächen**. An der Nabe
umschlingt die Schaufel 67,2°, mehr als die Teilung von 60° — eine gerade
θ-Schnittfläche würde das Blatt durchschneiden. Die Periodenränder folgen
deshalb der (stromauf und stromab verlängerten) Skelettlinie, um ±30° versetzt.

Radial gestapelt mit Verdichtung an Nabe und Kranz.

### Größen — Obergrenze 750 000 Zellen je Periode

**Vorgabe des Anwenders: 500 000 bis 750 000 Zellen für den 60°-Sektor.** Das
ist die bindende Randbedingung der Netzauslegung und hat zwei harte Folgen
(Abschnitt 5b).

Auslegung auf ≈ 620 000 Zellen, in den Parameternamen von `blade.yaml`:

| Parameter | Wert | Bedeutung |
|---|---|---|
| `n_side` | 97 | Saug- = Druckseite (Periodizität erzwingt Gleichheit) |
| `n_pitch` | 25 | VK-/HK-Bogen und Ein-/Auslauflinie, **ungerade** (VK/HK exakt auf Knoten) |
| `n_layers` | 22 | O-Block wandnormal |
| `first_cell_height` | **0,25 mm** | y⁺ ≈ 37…63 — Wandfunktionen, **nicht** y⁺ ≈ 1 |
| `growth` | 1,125 | O-Block-Dicke damit ≈ 25 mm, letzte Lage 2,75 mm |
| `n_gap` | 21 | Konnektoren |
| `n_axin` / `n_axout` | 17 / 29 | Ein-/Auslaufblock |
| `n_span` *(neu, s. 5a-c)* | 57 | 56 Zellen radial, davon ~18 je Endwand geclustert |
| `first_cell_height_span` *(neu)* | 0,25 mm | Wachstum 1,25, Kernabstand ~17,6 mm |

Knotenbilanz je Schnitt: O-Block ≈ 240 × 23 = 5 520, h_top + h_bot = 2 × 97 × 21
= 4 074, h_in = 37 × 25 = 925, h_out = 49 × 25 = 1 225 — zusammen ≈ 11 700
Knoten, ≈ 11 000 Zellen. Mal 56 radiale Zellen: **≈ 620 000 Zellen.** Der
Vernetzer gibt die tatsächlichen Zahlen aus und schreibt sie mit dem Mesh-Hash
in `*.meta.json`.

**Wohin die Zellen gehen, und warum.** Gemessen wird r·c_θ **über dem Radius**,
umfangsgemittelt. Die Genauigkeit dieser Größe hängt an zwei Dingen: der
Auflösung der Schaufel und der Hinterkante (dort entsteht die Abweichung) und
der radialen Auflösung (dort wird gemessen — die Vorhersagedatei hat 33
Stationen, wir haben 56 Zellen). Beides bleibt im Budget erhalten. Gespart wird
am Einlaufblock (`n_axin = 17`; die Potentialstörung ist dort ohnehin auf 0,6 %
abgeklungen) und an der wandnormalen Auflösung.

### Drei Netzstufen für die Netzstudie

Die Obergrenze ist zugleich die **feinste** Stufe. Eine Richardson-Extrapolation
braucht kein Netz oberhalb des Produktionsnetzes — sie braucht drei Stufen mit
dem Produktionsnetz als feinstem und liefert dessen Diskretisierungsunsicherheit:

| Stufe | Zellen | Verhältnis |
|---|---|---|
| grob | ≈ 128 000 | |
| mittel | ≈ 280 000 | r = 1,30 |
| **fein = R1/R2** | **≈ 620 000** | r = 1,30 |

Verfeinerungsverhältnis 1,30 je Richtung liegt über der für GCI üblichen
Mindestgrenze von 1,3.

**Rechenzeit:** der Referenzlauf des Vernetzers braucht ~4 min für 21 Schnitte
und 271 000 Knoten, getrieben von 4000 Winslow-Iterationen je Schnitt. Bei 57
Schnitten und ~2,3-facher Knotenzahl je Schnitt sind **~25 min je Netz** zu
erwarten. Der Löser läuft bei 620 000 Zellen auf 12 Kernen in **30…60 min** je
Lauf. Damit ist alles Tagesgeschäft, keine Nachtrechnung.

Erste Zellhöhe 0,25 mm setzt den ersten Zellmittelpunkt auf y⁺ ≈ 37 (Nabe),
49 (Mitte), 63 (Kranz) — im Gültigkeitsbereich der stetigen Wandfunktionen von
k-ω SST.

Abnahme über `checkMesh`: Nichtorthogonalität < 65°, Schiefe < 4, keine
negativen Volumina, `AMIWeights` entfällt.

### Grenzschichtdicken zur Kontrolle

- **Schaufel**, an der Hinterkante: δ ≈ 0,37·c/Re^0,2 ≈ 12 mm. Die 25 mm dicke
  O-Schicht deckt sie mit Reserve; 22 Lagen ergeben ~17 Zellen innerhalb δ.
- **Nabe und Kranz**, über die Kanallänge von 2,27 m entwickelt: δ ≈ 32 mm.
  Die radiale Clusterung reicht mit 18 Zellen bis 54 mm, also **~15 Zellen
  innerhalb δ**. Ausreichend für die *Signatur* des Endwandeffekts, zu grob für
  eine belastbare Endwand-**Verlustzahl** (Abschnitt 11).

## 5a. Die vier Lücken zwischen SchaufelNetzer und dieser Rechnung

Der Vernetzer ist fertig, aber nicht anschlussfertig. Vier Dinge fehlen, in der
Reihenfolge ihrer Härte.

### (a) Geometrie-Schnittstelle: `.curve` statt `.rtzt` — und warum R9 nicht im Weg steht

SchaufelNetzer liest **CFX-BladeGen-Export**: eine `.inf` plus drei
`.curve`-Dateien (Profil, Nabe, Kranz), kartesisch in **mm**, Drehachse Z, mit
`le`- und `te`-Marken an den betreffenden Punktzeilen. Sein `rtzt.py` wurde
**bewusst gelöscht** (Regel R9).

Der Grund für R9 steht in seiner `CLAUDE.md` §2: das dortige Meanline-File hatte
`t → 0` an **beiden** Kanten, VK und HK waren damit **scharfe Cusps mit Radius
null** — daran entartet der O-Block. **Dieser Grund trifft auf MHN-1680 nicht
zu.** Nachgemessen an `MHN1680_inverse.rtzt`:

| Schnitt | VK-Exponent p in t ~ (s/c)^p | Deutung | HK-Dicke |
|---|---|---|---|
| Nabe | 0,496 | **rund** (0,5 = Parabel-/Ellipsennase) | 9,91 mm, stumpf |
| Mitte | 0,527 | rund | 10,35 mm, stumpf |
| Kranz | 0,447 | rund | 9,23 mm, stumpf |

Ein Cusp hätte p ≈ 1. Unsere Vorderkante folgt dem √s-Gesetz, ist also eine
echte Rundung, und die Hinterkante ist ohnehin stumpf.

**Vorgehen, das R9 respektiert:** der Konverter kommt **auf unsere Seite** —
`Referenz/_mhn/als_curve.py` schreibt `.inf` + drei `.curve`. In SchaufelNetzer
wird kein Meanline-Import wieder eingeführt; er sieht weiterhin nur echte
Oberflächen. Das ist genau die Grenze, die R9 ziehen wollte.

### (b) Kantenauflösung — der harte Befund

Das ist die Stelle, an der es sonst schiefgeht. Nasenradius gegen Punktabstand
an der Vorderkante, gemessen:

| Schnitt | Nasenradius R | Punktabstand an der VK | R / Abstand |
|---|---|---|---|
| Nabe | 10,41 mm (1,36 % Sehne) | 5,22 mm | 2,0 |
| Mitte | 4,84 mm (0,59 %) | 7,88 mm | 0,6 |
| **Kranz** | **1,79 mm (0,19 %)** | **10,95 mm** | **0,16** |

**Am Kranz liegt der erste Punkt sechs Nasenradien von der Nase entfernt — die
Vorderkante ist im Export schlicht nicht aufgelöst.** Der O-Block-Marschierer
bekäme dort keine Nase zu sehen, sondern einen Knick, und die
konkav-limitierte Front-Dissipation (R2) hätte nichts, woran sie greifen kann.

Damit ändert sich eine Einstufung: **die in `PROJEKTSTAND.md` §6 unter
„Zurückgestellt" geführte Punktverdichtung im Export ist keine Bequemlichkeit
für den Vernetzer mehr, sondern Vorbedingung der ganzen Rechnung.**

Machbar ist sie sauber, weil beides vorliegt:

- **Dicke** ist ein PCHIP-Interpolant (`fields.thickness_profile`), also an
  jedem m̂ **exakt auswertbar** — nicht nachinterpoliert.
- **Skelettlinie** ist glatt (keine Singularität an der VK, die sitzt allein in
  der Dicke) und lässt sich formerhaltend verfeinern.

Konkret: in `entwurf_final.als_rtzt` das `np.linspace(0, 1, n_points)` durch
eine an VK und HK verdichtete Verteilung ersetzen (Vinokur oder Kosinus), die
Dicke dort neu auswerten statt aus dem Auslegungsgitter zu interpolieren, und
auf ~400 Punkte je Schnitt gehen. Ziel: mindestens 8 Punkte innerhalb des ersten
Nasenradius, am Kranz also Abstände ~0,2 mm an der Nase.

**Ehrlich dazu:** das Auslegungsgitter hat `n_blade = 101` Knoten über der
Sehne, rund 1 % Sehne Abstand. Die Verfeinerung interpoliert die Auslegung, sie
verfeinert sie nicht. Für die *Geometrie* ist das in Ordnung (die Skelettlinie
ist glatt), für die Sauberkeit aber besser: den Auslegungslauf einmal mit
`n_blade = 201` wiederholen und prüfen, dass Drehmoment, Versperrung und
Austrittsdrall unverändert bleiben. Das ist zugleich eine Gitterkontrolle des
Entwurfsverfahrens selbst und kostet Sekunden.

### (c) Spannweitige Verdichtung fehlt

SchaufelNetzer stapelt auf den **gelieferten** Schnitten (`pipeline.build_mesh`:
`np.stack` über `geo.sections`) — keine Interpolation, **keine Clusterung an
Nabe und Kranz**. Das ist sein eigener offener Punkt (`CLAUDE.md` §6.2).

Für uns ist das nicht optional: 20 Schnitte sind 19 Zellen radial, und die
Endwandgrenzschichten an Nabe und Kranz sind **eine der drei Diagnosesignaturen**
(Abschnitt 7, Lauf R2). Ohne aufgelöste Endwände ist R2 wertlos. Ziel sind 57
Schnitte mit Clusterung, nicht 20 gleichverteilte.

Nötig: `n_span` und `first_cell_height_span` als Config-Parameter, Profilkontur
spannweitig interpoliert (alle Schnitte haben gleiche Punktzahl und gleiche
VK-/HK-Indizes — die Interpolation ist damit knotenweise und unkritisch), und
`StreamSurface` kann ohnehin jedes t. Bei uns zusätzlich einfach: die
Stromflächen sind konzentrische Zylinder.

### (d) Kein OpenFOAM-Export

`export.py` schreibt Plot3D (ASCII), VTK-MultiBlock und Metadaten-JSON. CGNS
fehlt (sein offener Punkt §6.1), OpenFOAM ebenfalls. Zwei Wege:

1. **`plot3dToFoam` + `createPatch`** — beide in OF13 vorhanden. Nachteil: alle
   Randflächen landen in `defaultFaces` und müssen anschließend **geometrisch
   zurückgeraten** werden. Für Ein-/Auslass und Nabe/Kranz geht das; für die
   beiden **gekrümmten** Periodenränder ist es fehlerträchtig — und
   ausgerechnet die kennt der Vernetzer exakt.
2. **Nativer `polyMesh`-Writer in `export.py`** — Punkte, Faces, Owner,
   Neighbour, Boundary direkt. Der Vernetzer weiß, welche Blockfläche welcher
   Rand ist, und die Blöcke teilen ihre Kanten knotengleich. Patchnamen und der
   `cyclic`-Eintrag mit `transform rotational` fallen damit direkt an.

**Empfehlung: Weg 2.** Weg 1 wirft genau die Information weg, die den ganzen
Ansatz trägt.

### Und ein Risiko, das früh geprüft gehört

Der Vernetzer akzeptiert eine minimale Orthogonalität von **4,15°** an den
„virtuellen Ecken" (dokumentiert, Gate steht auf 4°). Ein Kreuzungswinkel von 4°
entspricht in OpenFOAMs flächenbasiertem Maß einer Nichtorthogonalität von
**~86°** — deutlich über der Schwelle, ab der `checkMesh` warnt. Betroffen sind
wenige Zellen an bekannten Stellen.

Deshalb: **`checkMesh` gleich nach dem ersten Export laufen lassen und die Zahl
der betroffenen Faces zählen**, nicht erst wenn der Löser divergiert. Gegenmittel
stehen bereit (Abschnitt 6): `laplacianSchemes  Gauss linear limited corrected 0.33`
und `nNonOrthogonalCorrectors 2`. Sind es mehr als eine Handvoll Faces, ist
`counts.foot_shift_te` der dokumentierte Hebel (R13).

## 5b. Was die Obergrenze von 750 000 Zellen kostet

Zwei Dinge, beide klar benennbar.

### Der wandaufgelöste Lauf R4 entfällt

Bei Re_Sehne = 6,1·10⁶ (Nabe) bis 1,3·10⁷ (Kranz) verlangt y⁺ ≈ 1 eine erste
Zellhöhe von 2,0…3,4 µm. Vom heutigen Wandfunktionsnetz aus sind das rund
+20 Lagen an jeder der drei Wandgruppen (Schaufel, Nabe, Kranz), plus die
tangentiale Verfeinerung, die eine Zellstreckung von ~10⁵ sonst unbrauchbar
macht. Das landet bei mehreren Millionen Zellen — **innerhalb von 750 000 nicht
darstellbar, auch nicht mit geschickter Verteilung.**

**Folge:** Die Verluste bleiben wandfunktionsbasiert. Das ist eine solide
Schätzung, aber keine belastbare Absolutzahl. Der Verlust ist kleiner, als er
klingt, denn η_h der *Maschine* ist ohnehin nicht abschließend zu bestimmen —
dafür fehlt das Saugrohr (Abschnitt 10). Wir verlieren also Genauigkeit bei einer
Größe, die schon aus einem anderen Grund nur eingegrenzt werden kann.

**Nicht betroffen ist die Hauptfrage.** Der Austrittsdrall wird von der
Schaufelumlenkung bestimmt, nicht von der Wandschubspannung. Die Auflösung an
Schaufeloberfläche, Hinterkante und in radialer Richtung bleibt erhalten.

Nebenbemerkung: SchaufelNetzer ist ausdrücklich auf „RANS mit aufgelöster
Grenzschicht, y⁺ ≈ 1" ausgelegt (`CLAUDE.md` §1), und seine Referenz-Config
steht auf `first_cell_height: 0.002` mm. Wir fahren ihn hier bewusst mit
0,25 mm. Angenehmer Nebeneffekt: das Seitenverhältnis im wandnächsten O-Block
sinkt um zwei Größenordnungen, das Qualitäts-Gate `max_aspect_ratio` wird
unkritisch.

### Die Endwandverluste werden nur qualitativ erfasst

15 Zellen innerhalb einer 32-mm-Endwandgrenzschicht mit Wandfunktionen zeigen
**dass** und **wo** ein Endwanddefizit sitzt, aber nicht zuverlässig **wieviel**.
Für die Diagnose nach `CFD_UEBERGABE.md` §5 („Restdrall nur an Nabe oder
Kranz") genügt das — die Zuordnung ist eine Ortsfrage, keine Betragsfrage, und
der Vergleich R1 gegen R2 (Haftbedingung gegen `slip`) beantwortet sie durch
Differenzbildung, nicht durch Absolutwerte.

**R2 ist von der Obergrenze gar nicht betroffen** — gleiches Netz, nur zwei
geänderte Randbedingungen. Der wichtigste Zusatzlauf bleibt vollständig
erhalten.

## 5c. Befund vom 15.08.2026 — die Auslegung ist über der Sehne nicht gitterkonvergent

Beim Bau der CFD-Geometrie gefunden und sonst nirgends dokumentiert. Der
gelieferte Entwurf rechnet mit `n_blade = 101` Knoten über der Sehne
(`entwurf_final.auslegen`). Wiederholung mit feineren Gittern:

| n_blade | M aus Druck [Nm] | Blockage min | Umschl. Nabe | Mitte | Kranz |
|---|---|---|---|---|---|
| **101 (geliefert)** | 26 778,9 | 0,7829 | −67,21° | −63,40° | −57,06° |
| 151 | **Abbruch** (BackflowError) | | | | |
| 201 | **Abbruch** (BlockageError, 0,125) | | | | |
| 251 | **Abbruch** (BackflowError) | | | | |
| 301 | 26 772,7 | 0,7965 | −66,03° | −63,88° | −59,45° |
| 401 | 26 795,7 | 0,7915 | −65,53° | −63,59° | −58,77° |
| 501 | 26 797,0 | 0,7908 | −65,40° | −63,43° | −58,53° |

Drei Aussagen daraus, in der Reihenfolge ihrer Bedeutung:

**1. Die Integralgrößen sind gitterunabhängig.** Das Drehmoment aus dem
Druckintegral streut über 101…501 um 0,09 %, die Drallbilanz ist exakt konstant,
der Austrittsdrall bleibt null, die Versperrung ändert sich um 1 %. **Die
gelieferten Kennwerte — 562,9 kW, 26 879 Nm, 0,37 % Abweichung — stehen
unverändert.**

**2. Der Umschlingungswinkel ist es nicht.** Von 101 auf 501 wandert er an der
Nabe um **+1,8°**, am Kranz um **−1,5°**, und läuft gegen etwa
−65,3 / −63,4 / −58,4. Die Schrittfolge 301 → 401 → 501 halbiert sich jeweils
etwa, das sieht nach erster Ordnung aus.

Das berührt den zentralen physikalischen Befund in `PROJEKTSTAND.md` §5. Mit den
konvergenten Werten liest sich der Vergleich mit der bestehenden Schaufel so:

| Station | Entwurf 101 | Entwurf konvergent | bestehend | Differenz konvergent |
|---|---|---|---|---|
| Nabe | −67,2° | −65,4° | −64,9° | **−0,5°** (statt −2,3°) |
| Mitte | −63,4° | −63,4° | −69,3° | **+5,9°** (statt +6,3°) |
| Kranz | −57,1° | −58,5° | −56,7° | **−1,8°** (statt −0,4°) |

**Die Kernaussage bleibt und wird eher schärfer:** Nabe und Kranz werden
getroffen, der Mittelschnitt nicht — und die Nabenübereinstimmung verbessert sich
von −2,3° auf −0,5°. Die Einzelzahlen in §5 verschieben sich aber um bis zu 1,8°,
und das liegt in derselben Größenordnung wie die dort diskutierten Differenzen.
**Das gehört in `PROJEKTSTAND.md` nachgetragen.**

**3. Drei von sieben Gitterstufen brechen ab.** 151, 201 und 251 laufen nicht
durch — zweimal `BackflowError` (die Charakteristik kommt nicht von stromauf),
einmal `BlockageError` mit einer Versperrung von 0,125 gegen 0,78 bei den
Nachbarstufen. Das ist kein Vernetzungsproblem, sondern eine
**Robustheitslücke im Auslegungsverfahren**: die Lage der VK-/TE-Indizes und die
Abbildung der Dickenverteilung reagieren empfindlich auf die Knotenzahl.
Verdächtig ist `auslegung.gitter_und_vorgaben`, das die Dicke der bestehenden
Schaufel über `m_alt = np.linspace(0, 1, 240)` zuordnet, obwohl deren 240 Punkte
**nicht** gleichverteilt sind (gemessenes Abstandsverhältnis 1,5…1,7). Das
verschiebt die Dicke an der Vorderkante um bis zu 26 % der lokalen Schrittweite.
Nicht dringend, aber es gehört auf die Liste.

**Konsequenz für die CFD:** vernetzt wird die **gitterkonvergente** Schaufel
(`--nblade 501`, Voreinstellung in `als_curve.py` und `als_stl.py`). Die CFD soll
das Verfahren prüfen, nicht dessen Diskretisierungsfehler; eine Geometrie mit
1,8° eigenem Gitterfehler zu validieren würde die Methode für einen
Netzfehler haftbar machen. Die gelieferte `MHN1680_inverse.rtzt` bleibt davon
unberührt — sie ist weiterhin der 101-Knoten-Entwurf.

## 5d. Geometriebau: zwei Konstruktionsfehler, die den Vernetzer gekostet haben

Beide gefunden, weil ein Vernetzer hart abgebrochen ist, und beide keine
Tuningfragen:

**Die Vorderkante war im Export nicht vorhanden.** Nicht nur zu grob aufgelöst —
zwischen dem Skelettpunkt mit t = 0 und dem ersten Nachbarknoten linear
interpoliert ergibt das einen **Keil**, keine Nase. Am Kranz eine Keilspitze von
rund 110° Öffnung statt einer Rundung von 2 mm Radius. Behoben durch das
Potenzgesetz `t = A·m̂^p` (angepasst, gemessen p = 0,45…0,56) im vorderen
Sehnenbereich statt Interpolation.

**Die stumpfe Hinterkante darf nicht mit einem Halbkreis um den Skelettpunkt
geschlossen werden.** Bei veränderlicher Dicke steht der Berührpunkt der
Oberfläche **nicht** senkrecht über dem Skelettpunkt; ein Halbkreis bei ±90°
trifft die zulaufenden Seitenflächen unter einem **konkaven** Knick. Gemessener
Krümmungsradius 1,9 mm — der hyperbolische Marschierer kreuzt dort in Layer 1,
**unabhängig von der ersten Zellhöhe** (geprüft bis 0,002 mm). Behoben durch die
Hüllkurvenkonstruktion

    P± = c + ρ·(−ρ′·T ± √(1−ρ′²)·N),   ρ = t_n/2,  ρ′ = dρ/ds

also die Einhüllende der einbeschriebenen Kreisschar statt des Normaloffsets.
Damit sind **beide** Kappen tangentenstetig per Konstruktion, und die Nase ergibt
sich von selbst als der Kreis an der Station ρ′ = 1. Schärfste Konkavität danach
22…73 mm statt 1,9 mm. Nasenradius 1,95 mm (Kranz) bis 11,6 mm (Nabe).

Beides steckt in `Referenz/_mhn/als_curve.py`; `als_stl.py` baut darauf auf.

## 6. Aufsetzung in OpenFOAM 13

Version geprüft: `/opt/openfoam13`, `foamRun`, Modul `incompressibleFluid`.
**Achtung, OF 11+:** `simpleFoam` und `SRFSimpleFoam` gibt es nicht mehr.

```
system/controlDict     solver incompressibleFluid;  endTime 3000; deltaT 1;
constant/momentumTransport   simulationType RAS; RAS { model kOmegaSST; turbulence on; }
constant/physicalProperties  viscosityModel constant; nu [0 2 -1 0 0 0 0] 1.31e-06;
constant/MRFProperties       SRF { cellZone all; origin (0 0 0); axis (0 0 1); omega 200 [rpm]; }
```

`cellZone all` braucht **kein** `topoSet` — das ganze Gebiet rotiert. Das
entspricht der Vorlage `tutorials/incompressibleFluid/rotor2DSRF`.

**p ist kinematisch** ([0 2 −2 0 0 0 0], also p/ρ). Alle Drücke und Momente aus
der Rechnung sind mit ρ = 1000 zu multiplizieren, bevor sie gegen 57,8 kPa und
26 879 Nm gehalten werden. Das ist die häufigste stille Fehlerquelle bei OpenFOAM
im Wasserbau.

### Randbedingungen

| Patch | U | p | k, ω |
|---|---|---|---|
| `inlet` (z = 2,1968) | `codedFixedValue`: c_z = +6,788, c_θ = +2,2399/r, c_r = 0 | `zeroGradient` | `fixedValue` k = 0,086, ω = 8,3 |
| `outlet` (z = 4,4639) | `pressureInletOutletVelocity` | `entrainmentPressure`, p₀ = 0 | `inletOutlet` |
| `hub` | **`MRFnoSlip`** (dreht mit) | `zeroGradient` | Wandfunktionen |
| `blade` | **`MRFnoSlip`** | `zeroGradient` | Wandfunktionen |
| `shroud` | **`noSlip`** (steht im Absolutsystem) | `zeroGradient` | Wandfunktionen |
| `per1`/`per2` | **`cyclicAMI`**, `transform rotational`, Achse (0 0 1), 60° | | |

Der Unterschied zwischen `MRFnoSlip` und `noSlip` ist der ganze Trick: MRF
speichert die **absolute** Geschwindigkeit, also ist `noSlip` genau die im
Absolutsystem stehende Wand (Kranz), `MRFnoSlip` die mitdrehende (Nabe,
Schaufel). Nebeneffekt und Hauptgrund für MRF statt SRF: die Vergleichsgröße
r·c_θ ist die **absolute** Umfangskomponente und wird ohne jede
Systemumrechnung ausgelesen.

Freiwirbelprofil am Eintritt: `codedFixedValue` rechnet je Randfläche aus dem
Flächenmittelpunkt. Rückfall ohne Laufzeitübersetzung: `nonuniformFixedValue`
mit einer vom Netzskript erzeugten Werteliste.

k = 1,5·(0,03·8)² = 0,086 m²/s², ω = √k/(C_µ^0,25·l) = 8,3 s⁻¹ mit
l = 0,07·D_h und D_h = 2·(0,84 − 0,378) = 0,924 m. Die Empfindlichkeit
gegenüber diesen Werten ist bei anliegender Strömung gering; in R1 einmal mit
I = 5 % gegenprüfen.

### Numerik

Die Schemata der Vorlage passen unverändert: `steadyState`,
`bounded Gauss linearUpwind limited` für div(phi,U), `bounded Gauss limitedLinear 1`
für die Turbulenz, `Gauss linear corrected`, GAMG für p. Relaxation p 0,3 /
U 0,7. Zerlegung `decomposePar` mit `scotch`, 12 Bereiche.

**Nichtorthogonalität:** meldet `checkMesh` Werte über 70° (siehe das Risiko am
Ende von 5a — die virtuellen Ecken des O4H können dort landen), auf
`laplacianSchemes  Gauss linear limited corrected 0.33`,
`snGradSchemes  limited corrected 0.33` und `nNonOrthogonalCorrectors 2`
umstellen. Nicht vorsorglich — das kostet Genauigkeit; erst nach `checkMesh`.

**Konvergenzkriterium ist nicht das Residuum.** Abgebrochen wird, wenn
*Drehmoment* und *massengemittelter Austrittsdrall* über 500 Iterationen unter
0,1 % flach liegen. Residuen < 10⁻⁴ sind Nebenbedingung, kein Nachweis.

## 7. Läufe

| # | Netz | Aufsetzung | Zweck |
|---|---|---|---|
| **R0** | grob (128 k) | 1. Ordnung, Wandfunktionen | läuft es, stimmen Vorzeichen und Größenordnung — Drehmoment ≈ +4,5 kNm je Schaufel |
| **R1** | fein (620 k) | 2. Ordnung, k-ω SST, Wandfunktionen | **Hauptlauf.** r·c_θ(r), Δp(m̂), Drehmoment |
| **R2** | fein (620 k) | wie R1, aber **`slip` an Nabe und Kranz** | trennt Endwandgrenzschicht vom Verfahrensfehler |
| **R3** | 128 k / 280 k / 620 k | wie R1 | Netzstudie, GCI auf Drehmoment und auf den Effektivwert von r·c_θ |
| ~~R4~~ | — | wandaufgelöst y⁺≈1 | **entfällt** — innerhalb 750 k nicht darstellbar (Abschnitt 5b) |
| R5 | fein | Blatt neu mit `reference_normalisation=True` | Faktor-B-Frage — siehe Vorbehalt unten |

R0 und R3-grob sind dasselbe Netz; R1 ist zugleich die feinste Stufe von R3.
Es sind also drei Netze und fünf Löserläufe.

**R2 ist der wichtigste Zusatzlauf und kostet fast nichts** (dasselbe Netz, zwei
geänderte Randbedingungen). Das Inversverfahren ist reibungsfrei; Nabe und Kranz
sind darin Stromflächen. Bleibt der Restdrall in R2 bestehen, liegt er am
Verfahren. Verschwindet er, war es die Endwandgrenzschicht. Ohne R2 ist die
dritte Signatur aus `CFD_UEBERGABE.md` §5 („Restdrall nur an Nabe oder Kranz")
nicht sauber von der ersten zu trennen.

**Vorbehalt zu R5:** der Unterschied zwischen den beiden Skalierungen beträgt
0,96° Effektivwert im Umschlingungswinkel, an der Hinterkante 0,05…0,55°. Das
liegt in derselben Größenordnung wie die Auflösungsgrenze aus Abschnitt 9.
R5 wird die Faktor-B-Frage **wahrscheinlich nicht entscheiden**. Er lohnt nur,
wenn R1 einen Restdrall deutlich über der Grenze zeigt und die Richtung passt.

## 8. Auswertung

1. **r·c_θ(r) hinter der Hinterkante** — Schnittebene bei z = 3,336 m
   (≈ 30 mm hinter der stromabwärtigsten HK, ~3 % Sehne). `surfaces`-Objekt,
   `interpolate false`, Format `raw`; die Radialmittelung in Python über 40
   Ringbänder. **Massengemittelt** als Hauptgröße (nur die massengemittelte
   Größe erhält den Drallfluss), flächengemittelt zusätzlich zum Vergleich.
   Gegen `MHN1680_vorhersage.csv`.
2. **Δp(m̂) an Nabe, Mitte, Kranz** — Schaufeldruck auf drei r = const-Schnitten,
   Druck- und Saugseite getrennt, ×ρ, gegen `MHN1680_belastung.csv`.
   Kutta-Kontrolle: Δp → 0 an der HK (mit dem Vorbehalt aus Abschnitt 9).
3. **Drehmoment** — `forces`-Objekt auf Patch `blade`, `CofR (0 0 0)`,
   `rhoInf 1000`; z-Komponente **×6**. Gegen 26 779 / 26 879 Nm.
4. **Wirkungsgrad** — Abschnitt 10.
5. **Nabenvorderkante** — c_p-Verteilung und wandnahe Stromlinien auf Ablösung
   prüfen (`CFD_UEBERGABE.md` §6: dort ist die Spanne zwischen Schaufel- und
   Mittelströmungswinkel mit 8,2° gegen 16,3° am größten). Mit Wandfunktionen
   ist das ein **Verdachtsbefund**, keine Ablösungsvorhersage — dafür fehlt R4.
   Am Kranz zusätzlich hinsehen: dort ist der Nasenradius mit 1,79 mm
   (0,19 % Sehne) am schärfsten.
6. **y⁺-Karte** und `wallShearStress` als Netzabnahme.
7. Nebenprodukt: p_min auf der Schaufel → σ. Nur protokollieren; die
   Kavitationsbetrachtung ist auf Wunsch zurückgestellt.

Auswertung als `CFD/auswertung.py`, Ergebnis als `CFD/CFD_ERGEBNIS.md`.

## 9. Annahmekriterien — **vor** der ersten Rechnung festgelegt

Bezugsgröße ist der Eintrittsdrall 2,2399 m²/s.

| Effektivwert von r·c_θ über die Spannweite | Deutung |
|---|---|
| < 2 % (0,045 m²/s) | **unterhalb der Auflösungsgrenze**, siehe unten |
| 2 – 5 % | Verfahren bestätigt |
| 5 – 15 % | Minderumlenkung systematisch unterschätzt; Signatur nach §5 zuordnen |
| > 15 % | Verfahrens- oder Umsetzungsfehler; erst suchen, dann deuten |

Drehmoment: innerhalb 3 % von 26 879 Nm.

### Die Auflösungsgrenze von ~2 %

Zwei Effekte erzeugen Minderumlenkung, die das reibungsfreie Entwurfsverfahren
gar nicht abbilden kann und die deshalb **nicht** gegen es zählen dürfen:

- **Stumpfe Hinterkante.** 9,2…10,4 mm sind 1,0…1,5 % der Teilung. Die
  Kutta-Bedingung ist dort nicht scharf; die Ablenkung im Basisbereich ergibt
  überschlägig 0,3…0,5° Fehlwinkel.
- **Verdrängungsdicke der Schaufelgrenzschicht** an der HK, gleiche
  Größenordnung.

Bei c_m ≈ 6,7 m/s und Mittelschnittradius entspricht 0,5° Fehlwinkel einem
r·c_θ von rund 0,035 m²/s = **1,6 %** des Eintrittsdralls. Ein Restdrall
unterhalb von etwa 2 % ist damit **dem Verfahren nicht zuzuschreiben** — das
gehört vor dem ersten Ergebnis festgehalten, nicht danach.

**Dritter Beitrag seit der 750 k-Grenze: der Diskretisierungsfehler.** Er ist
nicht zu schätzen, sondern zu messen — genau dafür ist R3 da. Die
Auflösungsgrenze lautet deshalb **max(2 %, GCI aus R3)**, und der GCI-Wert wird
mitberichtet. Liegt er über 2 %, ist die 2-%-Zeile der obigen Tabelle
entsprechend anzuheben; das ist dann keine Ausrede, sondern eine gemessene
Schranke.

## 10. Was diese Rechnung nicht liefert: η_h der Maschine

**Die Austrittsgeschwindigkeitshöhe beträgt c_m²/2g = 2,35 m — das sind 45 % der
Nettofallhöhe von 5,2 m.** Diese Energie holt im echten Betrieb das **Saugrohr**
zurück. Bei einer Schnellläufer-Axialmaschine mit n_q ≈ 200 ist das Saugrohr
keine Randerscheinung, sondern fast die halbe Energiebilanz.

Folge: Das Laufradgebiet allein kann η_h = 0,92 (D12) **nicht prüfen**. Es
liefert sauber

- η_Laufrad = T·ω / (ρ·Q·Δp_tot,ein→aus) — die laufradeigene Verlustzahl, und
- die Austrittsenergie, die ein Saugrohr zurückzugewinnen hätte.

Aus beidem lässt sich η_h **eingrenzen**, aber nicht bestimmen. Für einen
belastbaren Wert wäre ein zweites Gebiet nötig — Saugrohr, angeflanscht an die
Austrittsebene, mit dem Auslass am Unterwasser.

**Das ist eine Entscheidung, die ansteht:** Gibt es eine Saugrohrgeometrie der
MHN-Anlage? Wenn ja, ist sie ein zweites, achsensymmetrisches (oder volles)
Gebiet und kann anschließend an den ausgerechneten Laufradaustritt gehängt
werden. Wenn nein, bleibt η_h eine Annahme mit engeren Schranken — und das ist
dann so zu berichten und **nicht** stillschweigend als bestätigt zu führen.

## 11. Weitere ehrliche Vorbehalte

- **Stationäre RANS** über einer stumpfen Hinterkante ergibt eine stehende
  Rückströmzone statt einer Wirbelstraße. Für den *mittleren* Drall ist das
  vertretbar, für den Basisdruck nicht.
- **Wandfunktionen überall.** Die Zellobergrenze schließt den wandaufgelösten
  Lauf aus (5b). Verluste, Endwanddefizit und Ablösungsneigung an der
  Vorderkante sind damit qualitativ, nicht quantitativ. Die Hauptfrage —
  Austrittsdrall — ist davon nicht betroffen.
- **MRF ist hier keine Näherung** (Abschnitt 2) — dieser sonst übliche Vorbehalt
  entfällt.
- **Kein Spalt** heißt: die Rechnung prüft den Entwurf, nicht die Maschine.

## 12. Reihenfolge und Aufwand

| Schritt | Stand |
|---|---|
| 1. Kantenverdichtung + Nasenmodell im Export (5d) | **erledigt**, `als_curve.py` |
| 2. Gitterstudie der Auslegung, `n_blade` (5c) | **erledigt** |
| 3. Hüllkurvenkonstruktion, tangentenstetige Kappen (5d) | **erledigt** |
| 4. STL-Flächensatz, 7 Patches, periodische Flächen (5) | **erledigt**, `als_stl.py` |
| 5. snappyHexMesh-Fall, `cyclicAMI`, `checkMesh` | **läuft** |
| 6. Netz auf 500–750 k einstellen, Netzabnahme | offen |
| 7. Fallvorlage `CFD/case/`, R0 | offen, 0,5 Tag |
| 8. R1 und R2 | offen, je 30–60 min Rechenzeit (12 Kerne) |
| 9. `CFD/auswertung.py`, Vergleichsbilder | offen, 0,5 Tag |
| 10. R3 Netzstudie (zwei gröbere Netze) | offen, ~2 h |
| 11. `CFD/CFD_ERGEBNIS.md`, Rückwirkung auf `PROJEKTSTAND.md` | offen, 0,5 Tag |

Der cfMesh-Weg liegt parallel bereit (`CFD/cfmesh/`), braucht aber eine
Installation von ESI-OpenFOAM — OpenFOAM 13 von openfoam.org bündelt cfMesh
nicht.

**Nachzutragen in `PROJEKTSTAND.md`**, unabhängig von der CFD:

- §5, Vergleichstabelle: die Entwurfswerte sind nicht gitterkonvergent (5c).
- §6 „Zurückgestellt": die Punktverdichtung im Export ist erledigt, und sie war
  keine Bequemlichkeit, sondern Vorbedingung (5d).
- §7 Fallstricke: der konkave Knick an einer halbkreisförmig geschlossenen
  stumpfen Hinterkante gehört auf diese Liste — er hat einen Vernetzer gekostet
  und äußerte sich nicht als offensichtlicher Geometriefehler.
- Robustheitslücke der Auslegung bei 151/201/251 Sehnenknoten (5c, Punkt 3).

R4 und R5 erst nach Sichtung von R1–R3 entscheiden.

Zeigt R1 einen Restdrall über 5 % mit dem in `PROJEKTSTAND.md` §5 vermuteten
Vorzeichen, ist der erste Korrekturhebel bereits benannt: **N_C an der Nabe nach
unten, SLOPE ins Negative** — die bestehende Maschine ist an der Nabe deutlich
vorderlastiger als unser Entwurfssatz.
