# Erweiterungsrechnung mit Nabenkonus und konischem Saugrohr

Stand **16.08.2026**. Dieses Dokument beschreibt die Ergänzung des
MHN-1680-Laufrads um einen rotierenden Nabenkonus und ein gerades konisches
Saugrohr. Es hält Geometrieannahmen, numerische Aufsetzung, Abnahmekriterien und
Ergebnisse so fest, dass der Fall reproduziert und fachlich eingeordnet werden
kann.

## 1. Ziel und Aussagegrenze

Die Rechnung schließt die wichtigste offene Energiebilanz aus
[`CFD_ERGEBNIS.md`](CFD_ERGEBNIS.md): Die Austrittsgeschwindigkeitshöhe wird
nicht mehr in einem geraden Ringkanal abgeführt, sondern in einem Diffusor
teilweise in statischen Druck zurückgewonnen.

Die ergänzte Kontur ist eine **parametrische Referenzgeometrie**, keine
rekonstruierte Bestandskontur der realen Maschine. Die Rechnung kann deshalb

- die Implementierung und die Vorzeichen der erweiterten Energiebilanz prüfen,
- die Wirkung dieses konkret definierten Konus/Saugrohr-Modells quantifizieren,
- Drehmoment und Laufradabströmung mit dem validierten Basisfall vergleichen,

aber noch keinen abschließenden Anlagenwirkungsgrad oder eine Freigabe eines
realen Saugrohrs liefern. Für die Erweiterung liegt bislang nur eine Netzstufe
vor; die GCI des Laufrad-Basisfalls darf nicht ungeprüft auf das Saugrohr
übertragen werden.

**Kurzurteil:** Geometrieerzeugung, Netz, Randzuordnung und Laufradvergleich
sind lauffähig und bilanziell plausibel. Die hydraulische Saugrohrabnahme ist
hingegen **nicht bestanden**: Im letzten Abschnitt entsteht Rückstrom, die
Totalhöhe steigt numerisch an und der stationäre Löser erreicht nur stabile
Integralgrößen, nicht das gemeinsame Residuenkriterium. Ein daraus berechneter
Gesamtwirkungsgrad wäre unphysikalisch und wird nicht als Ergebnis freigegeben.

## 2. Geometrie

Die Geometrie wird nur mit der expliziten Option `--saugrohr` erzeugt. Der
bisherige STL-Export ohne diese Option bleibt unverändert.

| Größe | Wert |
|---|---:|
| größte Schaufel-Hinterkantenlage | z = 3,3059 m |
| Beginn von Konus und Saugrohr | z = 3,4059 m |
| zylindrischer Abstand hinter der Hinterkante | 0,1000 m |
| numerischer Auslass | z = 4,4639 m |
| Saugrohrlänge ab Diffusorbeginn | 1,0580 m |
| Eintrittsradien Nabe / Kranz | 0,3780 / 0,8400 m |
| äußerer Saugrohr-Halbwinkel | 4,00° |
| Außenradius am Auslass | 0,9140 m |
| rechnerische Nabenkonusspitze | z = 4,6500 m |
| Nabenradius am numerischen Auslass | 0,0565 m |
| Nabenkonus-Halbwinkel | 16,90° |
| Flächenverhältnis A<sub>aus</sub>/A<sub>ein</sub> | 1,479 |
| ideale Rückgewinnung bei Q = 12 m³/s | 1,275 m |

Die rechnerische Konusspitze liegt bewusst **hinter** dem numerischen Auslass.
Ein innerhalb des 60°-Sektors auf der Achse endender Konus ließ die beiden
periodischen Flächen auf eine Linie kollabieren; die Folge waren AMI-Gewichte
von null und offene Zellen. Der gerechnete Konus ist daher am Auslass mit einer
kleinen Stirnfläche abgeschnitten. Das vermeidet die Achsensingularität, muss
bei der Ergebnisinterpretation aber als Modellannahme erhalten bleiben.

Geometriequellen:

- [`draft_tube.py`](../src/inverse_design/draft_tube.py): geprüfte
  Parametrisierung, Flächen- und Idealrückgewinnungsrechnung.
- [`als_stl.py`](../Referenz/_mhn/als_stl.py): Einbau in den MHN-1680-Sektor
  und Erzeugung der getrennten Randflächen.
- `Referenz/_mhn/_stl_saugrohr/patches/`: erzeugte STL-Patches.

## 3. Netz und Netzabnahme

Das Netz wurde mit cfMesh/cartesianMesh auf einer zum mittleren Basisnetz
vergleichbaren Stufe erzeugt. Schaufelzellen sind 6 mm, Nabenkonuszellen 10 mm
und Saugrohrwandzellen 16 mm groß. An Schaufel, Nabe, Konus, Kranz und
Saugrohrwand werden drei bis vier prismatische Lagen verwendet.

| Kennzahl | Erweiterter Fall | Basisfall R1, soweit dokumentiert |
|---|---:|---:|
| Zellen | 599 453 | 549 144 |
| Punkte | 684 750 | — |
| Flächen | 1 883 849 | — |
| max. Nichtorthogonalität | 85,35° | 84,35° |
| mittlere Nichtorthogonalität | 12,84° | 15,44° |
| max. Schiefe | 12,78 | 18,31 |
| stark schiefe Flächen | 1 620 | 7 221 |
| kleine Determinante | 586 Zellen | 2 746 Zellen |
| konkave Zellen | 277 | 47 |
| kleine Interpolationsgewichte | 8 Flächen | 60 Flächen |
| kleine Volumenverhältnisse | 12 Flächen | 37 Flächen |

`checkMesh` meldet sechs Qualitätsprüfungen außerhalb der empfohlenen Grenzen,
aber keine offenen Zellen, keine negativen Volumina und keine falsch
orientierten Flächen. Wie im Basisfall werden deshalb begrenzte Gradienten,
`limited corrected 0.33`, schiefekorrigierte Interpolation und zwei
Nichtorthogonalitätskorrektoren verwendet. Der höhere Anteil konkaver Zellen
ist ein Vorbehalt für eine spätere Netzstudie.

Die mittleren AMI-Gewichtssummen liegen nahe eins:

| AMI-Paar | Quelle min / mittel / max | Ziel min / mittel / max |
|---|---|---|
| Laufrad `per1/per2` | 0,9741 / 1,0001 / 1,0193 | 0,4426 / 1,0000 / 1,0056 |
| Saugrohr `per1_draft/per2_draft` | 0,9966 / 1,0003 / 1,0096 | 0,9971 / 1,0003 / 1,0141 |

Am Laufrad-Zielrand besitzt genau eine Randlage eine rohe Gewichtssumme von
0,4426. Dafür ist die dokumentierte `lowWeightCorrection 0.5` aktiv. Alle
übrigen Mittelwerte bestätigen eine praktisch konservative periodische
Kopplung.

Die geometrische Wandabstandsabschätzung ergibt:

| Patch | erste Zellhöhe, Median | y⁺ Median | y⁺ p95 |
|---|---:|---:|---:|
| Schaufel | 0,536 mm | 105,7 | 208,0 |
| Nabe | 0,905 mm | 134,5 | 661,6 |
| Nabenkonus | 0,914 mm | 136,0 | 398,1 |
| Kranz | 1,168 mm | 297,2 | 1 277,8 |
| Saugrohrwand | 1,100 mm | 292,7 | 723,9 |

Die Mediane liegen im beziehungsweise am oberen Rand des üblichen
Wandfunktionsbereichs von y⁺ = 30…300. Die hohen p95-Werte an Kranz und
Saugrohrwand begrenzen die Aussage zu lokalen Reibungsverlusten; die
Erweiterungsrechnung ist nicht wandaufgelöst.

## 4. Rechenmodell und Randbedingungen

| Bestandteil | Modell |
|---|---|
| Löser | `SRFSimpleFoam`, stationär |
| OpenFOAM | ESI-OpenFOAM v2406 |
| Turbulenz | k-ω SST mit Wandfunktionen |
| Dichte / kinematische Viskosität | 1000 kg/m³ / 1,31·10⁻⁶ m²/s |
| Drehzahl | 200 min⁻¹, ω = 20,944 s⁻¹ |
| Sektor | 60°, eine von sechs Schaufeln |
| Eintritt | Q = 12 m³/s gesamt, Freiwirbel r·cθ = 2,2399 m²/s |
| Schaufel, Nabe, Nabenkonus | rotierend; `noSlip` im Relativsystem |
| Kranz und äußere Saugrohrwand | absolut ruhend; `SRFVelocity` |
| Auslass | p = 0 als Druckreferenz |
| Periodizität | zwei getrennte `cyclicAMI`-Paare |

Gespeichert wird `Urel`. Sämtliche Geschwindigkeits-, Drall- und
Energieauswertungen rechnen deshalb zuerst
`U_abs = Urel + omega × r`.

## 5. Vorab festgelegte Abnahme

Die Erweiterungsrechnung gilt numerisch als verwendbar, wenn

1. der Löser regulär endet und keine Feldgröße divergiert,
2. der Sektorvolumenstrom nahe 2,000 m³/s liegt und die Ein-/Auslassbilanz um
   höchstens 0,5 % abweicht,
3. das Drehmoment gegen Ende nicht mehr systematisch driftet,
4. die Druckrückgewinnung positiv und kleiner als der ideal verfügbare
   Geschwindigkeitsabbau ist,
5. Totalhöhe im Saugrohr verloren geht, nicht erzeugt wird.

Für einen belastbaren Vergleich werden außerdem Drehmoment, Leistung und
Restdrall gegen den mittleren Basisfall R1 gestellt. Eine neue Aussage zur
Gitterkonvergenz setzt mindestens zwei weitere sinnvoll abgestufte Netze voraus.

## 6. Ergebnisse

### 6.1 Solver und Konvergenz

Der Lauf endete regulär bei der vorgegebenen Obergrenze von 2 000
SIMPLE-Iterationen; der automatische Residuenabbruch von 10⁻⁵ wurde nicht
erreicht. In der letzten Iteration lagen die anfänglichen Residuen unter
anderem bei 2,33·10⁻³ für `Urel_z`, 1,45·10⁻² für den ersten Druckkorrektor und
9,45·10⁻⁴ für `k`. Die linearen Endresiduen derselben Iteration lagen bei
2,04·10⁻⁵, 1,87·10⁻⁶ beziehungsweise 1,22·10⁻⁵.

Die Integralgröße Drehmoment ist trotzdem stationär: In den elf Messpunkten
zwischen Iteration 1 800 und 2 000 lag das Blattmoment zwischen 4 351,14 und
4 351,57 N·m, eine Spannweite von nur **0,010 %** um den Mittelwert. Der Befund
ist daher „integral konvergiert, Feld nicht streng konvergiert“. Lokales
Begrenzen von `omega` und die langsame Residuenoszillation passen zum unten
gezeigten Rückstromgebiet.

### 6.2 Laufradvergleich

| Größe | Erweiterter Fall | mittlerer Basisfall R1 | Änderung |
|---|---:|---:|---:|
| Sektorvolumenstrom, Schnittebene | 1,9979 m³/s | ca. 2,000 m³/s | −0,1 % |
| Blattmoment je Schaufel | 4 351,5 N·m | 4 332,2 N·m | +0,45 % |
| Blattleistung der Maschine | 546,8 kW | 544,4 kW | +0,44 % |
| Restdrall innen | 0,1162 m²/s = 5,2 % | 0,1073 m²/s = 4,8 % | leicht größer |
| Moment Drallbilanz / Druckintegral | 4 305 / 4 351 N·m | 4 326 / 4 332 N·m | 1,07 statt 0,14 % Abweichung |

Die unabhängige Randflächenintegration ergibt −1,9999 m³/s am Eintritt und
+2,0060 m³/s am Auslass. Die Abweichung von rund 0,30 % erfüllt das
0,5-%-Kriterium. Das Gesamtmoment von Schaufel, Nabe und Nabenkonus beträgt
4 337,3 N·m je Sektor; die rotierenden Nabenflächen vermindern das nutzbare
Blattmoment damit um 14,2 N·m.

Die Ergänzung ändert das Blattmoment gegenüber der vergleichbaren Basisstufe
kaum. Der höhere Restdrall zeigt jedoch, dass die Rückwirkung der
Abstromgeometrie auf die Laufradabströmung nicht vernachlässigt werden darf.
Mangels eigener Netzstudie ist diese Differenz noch nicht als geometrischer
Effekt von einer Diskretisierungsänderung zu trennen.

Die Vergleichswerte wurden mit der im Zuge dieser Arbeit korrigierten
Zellflächen-Massenstromwichtung neu berechnet. Die früher dokumentierten 3,1 %
des mittleren Basisnetzes stammten aus einer lediglich
geschwindigkeitsgewichteten Punktmittelung und sind nicht direkt vergleichbar.
Die erneute Drei-Netz-Auswertung des Basisfalls ergibt grob/mittel/fein
0,1501/0,1073/0,0925 m²/s, formal p = 5,86, eine Extrapolation auf
0,0850 m²/s und GCI ±0,0094 m²/s. Damit ist auch der Basis-Restdrall klein,
aber nicht von null ununterscheidbar; [`CFD_ERGEBNIS.md`](CFD_ERGEBNIS.md) ist
entsprechend korrigiert.

### 6.3 Axiale Energiebilanz

Alle Höhen sind mit dem vorzeichenbehafteten Netto-Energiestrom gewichtet;
Rückströmung wird also nicht aus der Bilanz entfernt.

| z [m] | H_tot [m] | H_stat [m] | H_kin [m] | Rückstrom [m³/s] |
|---:|---:|---:|---:|---:|
| 3,336, hinter Laufrad | 2,2988 | −0,1025 | 2,4013 | 0,0000 |
| 3,600 | 2,2882 | 0,3642 | 1,9240 | 0,0000 |
| 3,800 | 2,2883 | 0,6163 | 1,6721 | 0,0011 |
| 4,000 | 2,2971 | 0,7112 | 1,5859 | 0,0062 |
| 4,200 | 2,3438 | 0,7181 | 1,6257 | 0,0001 |
| 4,300 | 2,3879 | 0,5667 | 1,8212 | 0,0248 |
| 4,434, 30 mm vor Auslass | 2,4106 | 0,1602 | 2,2505 | 0,1298 |

Bis etwa z = 3,8 m arbeitet der Diffusor plausibel: 0,719 m statischer
Druckgewinn stehen 0,729 m abgebauter Geschwindigkeitshöhe und 0,011 m
Totalhöhenverlust gegenüber. Ab etwa z = 4,0 m kehrt sich die Tendenz um. Am
letzten Schnitt beträgt der Rückstrom 0,1298 m³/s, also rund 6,5 % des
Sektorvolumenstroms. Gegenüber dem Laufradaustritt ergeben sich dort

- nur noch 0,263 m statische Druckrückgewinnung,
- 0,151 m abgebaute Geschwindigkeitshöhe,
- **−0,112 m Totalhöhenverlust**, also eine unzulässige Erzeugung von
  Totalhöhe,
- ein formal berechneter Diffusorwirkungsgrad von 1,74.

Der formale Modellwert aus Gesamtrotormoment und Totalhöhengefälle wäre 95,6 %.
Weil seine Energiebilanz die Passivitätsbedingung verletzt, ist dieser Wert
**kein hydraulischer Wirkungsgrad** und darf nicht weiterverwendet werden.

### 6.4 Abnahmeurteil

| Kriterium | Ergebnis | Urteil |
|---|---|---|
| reguläres Solverende ohne Divergenz | Ende bei Iteration 2 000, aber Residuenkriterium nicht erreicht | teilweise |
| Volumenstrom und Bilanz ≤ 0,5 % | 1,9999 / 2,0060 m³/s | bestanden |
| stabiles Drehmoment | Spannweite 0,010 % in Iteration 1 800…2 000 | bestanden |
| physikalische Druckrückgewinnung | nur bis etwa z = 3,8 m plausibel | nicht bestanden |
| kein Totalhöhenanstieg im Saugrohr | +0,112 m am letzten Schnitt | nicht bestanden |

Damit ist die **technische Implementierung der Erweiterung verifiziert**, aber
die **hydraulische Validierung des Saugrohrs nicht abgeschlossen**. Der Befund
darf nicht durch Auswahl einer günstigeren Schnittebene kaschiert werden.

### 6.5 Erforderlicher nächster Rechenschritt

Vor einer Netzstudie muss zuerst der Auslass von der Diffusion entkoppelt
werden:

1. Diffusor um einen geraden Beruhigungsabschnitt verlängern und den kleinen
   Konusstumpf nicht unmittelbar am Druckauslass enden lassen.
2. Auslass-Randbedingung im SRF-System für Rückströmung überprüfen; insbesondere
   muss der rückströmende Wert konsistent zur Absolut-/Relativgeschwindigkeit
   sein.
3. Den verlängerten Fall erneut stationär rechnen. Bleibt die
   Residuenoszillation, ist URANS statt einer erzwungenen stationären Lösung zu
   verwenden.
4. Erst nach passiver Energiebilanz drei Netzstufen für Saugrohrverlust,
   Rückgewinnung und Gesamtwirkungsgrad rechnen.

Die Auswertung enthält dafür nun getrennte Blatt- und Gesamtrotormomente sowie
flächen- und nettoflussgewichtete Energie-, Drall- und Rückstromgrößen.

## 7. Reproduktion

Aus dem Projektwurzelordner:

```powershell
# Meridianschnitt; Halbwinkel und mittlere Austrittsgeschwindigkeit sind Vorgaben
python Referenz\_mhn\meridianschnitt_csv.py `
  --halbwinkel 4.0 --austrittsgeschwindigkeit 4.60

python Referenz\_mhn\als_stl.py --saugrohr

wsl -d Ubuntu-24.04 bash -lc `
  "cd /mnt/c/Users/Mr.X/Documents/GitHub/Scholz_Czibere/CFD/cfmesh_saugrohr && bash ./vernetzen.sh 12"

wsl -d Ubuntu-24.04 bash -lc `
  "cd /mnt/c/Users/Mr.X/Documents/GitHub/Scholz_Czibere/CFD && bash ./aufsetzen_srf.sh cfmesh_saugrohr lauf_srf_saugrohr && bash ./rechnen_srf.sh 12 lauf_srf_saugrohr"

python CFD\auswertung.py CFD\lauf_srf_saugrohr
python CFD\wandaufloesung.py CFD\lauf_srf_saugrohr
python CFD\durchfluss.py CFD\lauf_srf_saugrohr
```

Die maßgeblichen Eingaben sind
[`meshDict`](cfmesh_saugrohr/system/meshDict),
[`aufsetzen_srf.sh`](aufsetzen_srf.sh) und
[`rechnen_srf.sh`](rechnen_srf.sh). Der Basisvergleich bleibt in
[`CFD_ERGEBNIS.md`](CFD_ERGEBNIS.md) unverändert erhalten.
