# CFD-Ergebnis MHN-1680

Stand **16.08.2026**. Auswertung der Läufe nach [`CFD_PLAN.md`](CFD_PLAN.md).
Dieses Dokument sagt, was gemessen wurde und was daraus folgt — einschließlich
dessen, was **nicht** folgt.

---

## 1. Das Ergebnis in einem Absatz

**Korrektur der Auswertung vom 16.08.2026:** Der Austrittsdrall muss mit dem
lokalen Zellflächen-Massenstrom gewichtet werden. Die frühere Punktmittelung
ließ die Zellflächen weg. Korrekt ergeben sich auf dem feinsten Netz 4,1 % des
Eintrittsdralls, eine formale GCI-Unsicherheit von ±0,4 % und eine
Richardson-Extrapolation auf **3,79 %**. Der Restdrall ist damit klein, aber
von null unterscheidbar; die frühere Aussage „innerhalb der Auflösung null“ ist
zurückgezogen. Das Drehmoment liegt mit 4337 Nm je Schaufel weiterhin 3,2 %
unter dem Entwurfswert von 4480 Nm. Zwei Größen bleiben offen:
der hydraulische Wirkungsgrad der **Maschine** (der erste parametrische
Saugrohrfall besteht die Energiebilanz noch nicht) und
das Verhalten im äußersten Kranzband, wo der reibungsfreie Lauf R2 eine echte
Unterumlenkung zeigt.

## 2. Die Läufe

| # | Netz | Aufsetzung | Zweck |
|---|---|---|---|
| R1 | 549 144 Zellen | SRF, k-ω SST, Wandfunktionen | Hauptlauf |
| R2 | dasselbe Netz | zusätzlich **slip** an Nabe und Kranz | trennt Endwand vom Verfahren |
| R3 | 317 431 / 549 144 / 958 168 | wie R1 | Netzstudie, GCI |

Alle mit **SRFSimpleFoam** (ESI-OpenFOAM v2406), Netz mit **cfMesh**,
Geometrie aus `Referenz/_mhn/als_stl.py`. Fälle unter `CFD/lauf_srf*`.

## 3. Der Austrittsdrall

Ebene z = 3,336 m, rund 30 mm hinter der stromabwärtigsten Hinterkante,
massengemittelt in Ringbändern. Sollwert des Entwurfs: **0 über den ganzen
Radius**. Bezugsgröße für die Prozentangaben ist der Eintrittsdrall
2,2399 m²/s.

| Netz | Zellen | Effektivwert innen | in % |
|---|---|---|---|
| grob | 317 431 | 0,1501 m²/s | 6,7 % |
| mittel | 549 144 | 0,1073 m²/s | 4,8 % |
| **fein** | **958 168** | **0,0925 m²/s** | **4,1 %** |
| extrapoliert | — | 0,0850 m²/s | **3,79 %** |

Der Wert fällt **monoton** mit der Verfeinerung. Beobachtete Ordnung p = 5,86,
Verfeinerungsverhältnis r = 1,20.

**Formale Diskretisierungsunsicherheit am feinen Netz: ±0,0094 m²/s = ±0,4 %
des Eintrittsdralls** (GCI nach ASME V&V 20, Fs = 1,25). Die hohe beobachtete
Ordnung und das kleine Verfeinerungsverhältnis machen diesen Wert eher zu
einer Diagnose als zu einer scharfen Vertrauensgrenze. Trotzdem extrapoliert
die Folge nicht gegen null. Damit gilt:

> Das Verfahren erreicht einen kleinen Restdrall unter 5 % des
> Eintrittsdralls, aber die CFD belegt nicht `r*c_theta = 0`.

Das vorab festgelegte technische Kriterium „unter 5 %“ wird auf dem Feinnetz
erfüllt. Das bestätigt die praktische Minderumlenkungsaussage, nicht jedoch
die stärkere mathematische Behauptung eines numerisch verschwindenden Dralls.

### Die radiale Verteilung

Die korrigierte Flächenwichtung lässt die qualitative Endwandaussage bestehen;
für deren Trennung wurde R2 gerechnet:

| | R1 (Haftbedingung) | R2 (slip) | Deutung |
|---|---|---|---|
| Nabenband r ≈ 0,384 | **+0,172** | −0,085 | **Endwandeffekt.** Wechselt ohne Grenzschicht das Vorzeichen. |
| Kranzband r ≈ 0,835 | −0,060 | **+0,644** | **Befund auf Verfahrensebene.** Siehe unten. |
| Innenbereich | 4,8 % | 4,9 % | vom Wandmodell praktisch unabhängig |

**Der Nabenausreißer ist zugeordnet:** er ist die dritte Signatur aus
`CFD_UEBERGABE.md` §5 („Restdrall nur an Nabe oder Kranz → Endwandeffekt").
Ohne R2 wäre er nicht von einem Verfahrensfehler zu trennen gewesen.

**Am Kranz steckt dagegen etwas Echtes.** Reibungsfrei unterdreht die Strömung
im äußersten Band um +0,644 m²/s — das sind 29 % des Eintrittsdralls, lokal.
Die Grenzschicht verdeckt das in R1 weitgehend (dort −0,060). Das ist keine
Netzeigenschaft und kein Wandeffekt. Es ist genau die Stelle, an der die offene
Faktor-B-Frage sitzt: der gemessene Unterschied der beiden Skalierungen ist am
Kranz mit 0,55° an der Hinterkante am größten (`PROJEKTSTAND.md` §6).

## 4. Drehmoment und Leistung

| Netz | M je Schaufel | Maschine | Leistung |
|---|---|---|---|
| grob | 4252,5 Nm | 25 515 Nm | 534,4 kW |
| mittel | 4332,2 Nm | 25 993 Nm | 544,4 kW |
| fein | 4337,2 Nm | 26 023 Nm | 545,0 kW |
| extrapoliert | 4337,5 Nm | 26 025 Nm | 545,1 kW |
| **Entwurf** | **4480 Nm** | **26 879 Nm** | **562,9 kW** |

**Abweichung −3,2 %.**

Die beobachtete Ordnung von p = 15,2 ist **nicht zu glauben** — sie kommt
daher, dass mittel und fein sich nur um 0,12 % unterscheiden, während grob
1,8 % darunter liegt. Die drei Punkte liegen also nicht auf einer sauberen
asymptotischen Kurve, und der ausgewiesene GCI von 0,01 % unterschätzt die
Unsicherheit entsprechend. Belastbar ist nur die Aussage, dass sich zwischen
mittel und fein nichts mehr bewegt.

Kontrolle über zwei Wege (mittleres Netz): Druckintegral 4332 Nm gegen
Drallbilanz 4326 Nm, **0,14 % auseinander**. Zum Vergleich: bei der
fehlerhaften MRF-Aufsetzung waren es 98 %.

## 5. Totaldruckhöhe und Wirkungsgrad

Massengemittelt, H = (p + c²/2)/g, mittleres Netz:

| Ebene z [m] | H_tot | H_stat | H_kin | |
|---|---|---|---|---|
| 2,300 | 7,360 | 4,289 | 3,071 | stromauf VK |
| 2,600 | 7,348 | 4,276 | 3,072 | stromauf VK |
| 3,336 | 2,411 | 0,006 | 2,405 | hinter HK |
| 4,200 | 2,376 | 0,006 | 2,369 | Auslauf |

- Gefälle über das Laufrad: **4,950 m**
- Euler-Arbeit des Entwurfs: ω·r·c_θ,ein/g = **4,782 m**
- Wellenarbeit aus dem CFD-Drehmoment: **4,626 m**
- Differenz zur Wellenarbeit = Verluste im Laufrad: 0,324 m
- **η_Laufrad = 4,626 / 4,950 = 93,5 %**

Der Entwurf setzt η_h = 0,92 an (D12). Der gemessene Wert liegt 1,5
Prozentpunkte darüber — **aber das ist nicht dieselbe Größe.** η_Laufrad
enthält nur die Laufradverluste; η_h der Maschine hängt zusätzlich daran, wie
viel von der Austrittsgeschwindigkeitshöhe das Saugrohr zurückgewinnt. Die
beträgt hier **2,41 m**, also 46 % der Nettofallhöhe von 5,2 m. Ohne
Saugrohrgeometrie ist η_h damit **eingegrenzt, nicht bestimmt** — genau wie in
`CFD_PLAN.md` Abschnitt 10 vorhergesagt.

Stromauf der Vorderkante verliert die Totalhöhe 0,012 m. Das Vorzeichen ist
richtig; in einem Kanal konstanten Querschnitts darf dort nur Reibung wirken.

## 6. Was schiefging und wie es gefunden wurde

Der erste Löserfall lief mit **MRF** und lieferte 9303 Nm je Schaufel — den
2,08-fachen Sollwert. Die Fehlersuche in der Reihenfolge, in der sie trug:

1. **Volumenstrom** gemessen: Eintritt −1,9999 m³/s, Austritt +1,9979 bei Soll
   2,000. Nicht die Ursache.
2. **Totaldruckhöhe** ausgewertet: sie **stieg** zwischen z = 2,300 und 2,600
   um 1,74 m — stromauf der Vorderkante, in einem Kanal konstanten
   Querschnitts. Dort darf keine Arbeit zugeführt werden.
3. **Kontrolllauf mit ω = 0**: an derselben Stelle −0,34 m, also der erwartete
   Verlust. Damit war die Energiezufuhr der MRF-Aufsetzung zugeordnet.
4. `nonRotatingPatches (shroud)` statt `(shroud inlet outlet)`: **divergiert**.
5. **SRFSimpleFoam**: 4473 Nm schon nach 170 Iterationen.

MRF bettet eine rotierende Zone in eine ruhende Umgebung ein. Hier rotiert das
ganze Gebiet — es gibt keine ruhende Umgebung, und in Verbindung mit den
`cyclicAMI`-Rändern erzeugte die Aufsetzung Arbeit aus dem Nichts. SRF rechnet
direkt im mitrotierenden System.

**Die Impulsbilanz war der ehrlichere Zeuge.** Sie zeigte schon beim MRF-Lauf
4692 Nm gegen den Sollwert 4480, während das Druckintegral 9272 Nm meldete. Wer
nur eine der beiden Größen ausgewertet hätte, hätte den Fehler übersehen — oder
für einen Verfahrensfehler gehalten.

## 7. Vorbehalte

- **Wandfunktionen überall.** y⁺ im Median: Schaufel 107, Nabe 123, Kranz 287.
  Das obere Ende am Kranz (p95 = 611) liegt über dem Gültigkeitsbereich. Ein
  wandaufgelöster Lauf war innerhalb der Zellobergrenze nicht darstellbar.
- **Netzstudie schwach.** Verfeinerungsverhältnis nur 1,20 statt der
  empfohlenen 1,3; die beobachtete Ordnung ist beim Drehmoment unbrauchbar
  (p = 15) und beim Drall ebenfalls unplausibel hoch (p = 5,86). Der formale
  GCI von ±0,4 % unterschätzt die methodische Unsicherheit wahrscheinlich —
  eine schärfere Aussage bräuchte ein Netz mit
  deutlich größerem Abstand.
- **Netzqualität.** Schiefe bis 18, Nichtorthogonalität bis 84 (cfMesh,
  Lagenübergänge). Gerechnet wurde mit `limited corrected 0.33`,
  `skewCorrected` und zwei Nichtorthogonalitätskorrektoren.
- **`cyclicAMI` statt `cyclic`.** AMI-Gewichte min 0,918 / max 1,064 /
  **Mittel 0,99988** — die Kopplung ist praktisch konservativ. Die Sorge aus
  dem Plan war unbegründet.
- **Kein Saugrohr, kein Spalt, kein Leitapparat** — wie im Plan festgelegt.
- **Stationäre RANS** über einer stumpfen Hinterkante ergibt eine stehende
  Rückströmzone statt einer Wirbelstraße.

## 8. Was daraus folgt

**Für das Verfahren:** Das Inversverfahren
erzwingt schaufelkongruente Strömung, rechnet die Wirkung der endlichen
Schaufelzahl über den periodischen Anteil aus und braucht keine empirische
Minderumlenkungs-Zugabe. Die CFD findet einen kleinen, aber auflösbaren
Restdrall von 4,1 % auf dem Feinnetz. Der in `PROJEKTSTAND.md` §5
festgehaltene Befund, dass die 6,3° Mittelschnittdifferenz zur bestehenden
Maschine ein Unterschied zweier Entwurfsphilosophien ist und kein Mangel, wird
dadurch gestützt.

**Für die Auslegung MHN-1680:** Drehmoment und Leistung liegen 3,2 % unter der
Vorhersage. η_Laufrad = 93,5 % auf dem mittleren Netz.

**Offen bleibt:**

1. **η_h der Maschine.** Eine erste parametrische Erweiterung mit Nabenkonus
   und konischem Saugrohr wurde gerechnet, besteht die Energiebilanz am nahen
   Druckauslass aber nicht. Befund und notwendige Korrekturen stehen in
   [`SAUGROHR_VALIDIERUNG.md`](SAUGROHR_VALIDIERUNG.md). D12 bleibt bis zu
   einem passiven, netzunabhängigen Saugrohrfall eine Annahme.
2. **Das Kranzband.** +0,644 m²/s reibungsfrei ist ein Befund, keine
   Netzeigenschaft. Nächster Schritt wäre R5: dieselbe Rechnung mit
   `reference_normalisation=True` (Faktor B). Der Plan stuft das als
   wahrscheinlich nicht entscheidbar ein — nach diesem Ergebnis ist es das
   vielleicht doch, weil der Effekt am Kranz konzentriert auftritt und dort
   auch der Faktor-B-Unterschied am größten ist.
3. **Schärfere Netzstudie**, weil die formale Ordnung p = 5,86 und das kleine
   Verfeinerungsverhältnis die Unsicherheit des 4,1-%-Befunds unterschätzen.

## 9. Nachzutragen in `PROJEKTSTAND.md`

- §1 und §6: die CFD-Validierung ist **nicht mehr der blockierende Engpass**.
- §5: die Entwurfswerte der Umschlingungstabelle sind nicht gitterkonvergent
  (`CFD_PLAN.md` 5c) — Nabe −65,4° statt −67,2°, Kranz −58,5° statt −57,1°.
- §6 „Zurückgestellt": die Punktverdichtung im Export ist erledigt und war
  Vorbedingung, keine Bequemlichkeit.
- §7 Fallstricke: der konkave Knick an einer halbkreisförmig geschlossenen
  stumpfen Hinterkante; die Randartefakte von `tangential_thickness` auf den
  letzten beiden Sehnenknoten; MRF gegen SRF bei vollständig rotierendem
  Gebiet.
- Robustheitslücke der Auslegung bei 151/201/251 Sehnenknoten.

## 10. Wie man es nachrechnet

```
python Referenz\_mhn\als_stl.py            # Geometrie -> STL
cd CFD\cfmesh && ./vernetzen.sh 12         # Netz
cd CFD && ./aufsetzen_srf.sh && ./rechnen_srf.sh 12
python CFD\auswertung.py CFD\lauf_srf      # Drall, Totalhöhe, Bilanz
python CFD\gci.py                          # Netzstudie
python CFD\wandaufloesung.py CFD\lauf_srf  # y+
python CFD\durchfluss.py CFD\lauf_srf      # Volumenstrom
```

Ansehen in ParaView: [`PARAVIEW.md`](PARAVIEW.md). **Achtung: SRF speichert
`Urel`**, die Vergleichsgrößen sind absolut.
