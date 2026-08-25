# Entwurfsoberfläche

```
python app/oberflaeche.py
```

Reines tkinter mit eingebettetem matplotlib — **keine zusätzlichen Pakete**.
Läuft mit derselben Python-Umgebung wie die Bibliothek und die Tests.

## Aufbau

| Datei | Rolle |
|---|---|
| `kern.py` | Rechenkern, vollständig parametrisiert. Weiß nichts von der Oberfläche. |
| `oberflaeche.py` | tkinter-Fenster, Bilder, Ein- und Ausgabe. Enthält keine Physik. |

Die Trennung ist Absicht: `kern.py` lässt sich ohne Fenster benutzen, etwa für
Parameterstudien oder Optimierungsläufe.

```python
from kern import Betriebspunkt, Belastung, Rechenoptionen, entwerfen, cfd_paket
e = entwerfen(Betriebspunkt(d_a=1.68, n_rpm=200, h=5.2, q=12.0, b=6, eta_h=0.92),
              Belastung(), Rechenoptionen.stufe("fein"))
print(e.kennzahlen)
cfd_paket(e, "ausgabe")
```

## Bedienung

**Links** Betriebspunkt und Belastungsparameter, **rechts** die Bilder.

Ein Entwurf braucht auf grobem Gitter rund 1,5 Sekunden. Deshalb ist
*automatisch neu rechnen* voreingestellt: nach jeder Änderung wird gerechnet und
man sieht unmittelbar, was ein Parameter bewirkt. Für die Ausgabe an die CFD auf
**fein** umstellen und neu rechnen — davor warnt die Oberfläche auch selbst.

Die Rechnung läuft in einem eigenen Faden. Das Fenster bleibt bedienbar, und
unmögliche Eingaben erscheinen als Klartext im Ergebnisfeld, statt das Programm
zu beenden.

### Ansichten

1. **Übersicht** — Meridianschnitt, Drall, Belastung, Schaufelwinkel
2. **Schaufel** — Meridianschnitt, Axialprojektion, abgewickelte Profile mit Dicke
3. **3D-Ansicht** — das Laufrad räumlich, mit der Maus drehbar. Umschaltbar auf
   eine einzelne Schaufel und auf Anzeige ohne Nabe.
4. **Belastung und Drall** — zusätzlich Druckdifferenz und Versperrungsfaktor
5. **Vergleich mit der Vorlage** — Entwurf gegen die Vorlageschaufel
6. **Konvergenz** — Änderung je Durchlauf und die Relaxationsfaktoren

Die matplotlib-Leiste unter den Bildern erlaubt Zoomen und das Sichern als PNG.

### Zur 3D-Ansicht

Druck- und Saugseite sind **getrennte** Flächen, nicht eine geschlossene. Grund:
mplot3d hat keinen Tiefenpuffer und sortiert nur je Fläche nach mittlerer Tiefe.
Bei 72 mm Schaufeldicke auf 1,68 m Durchmesser liegen beide Seiten so dicht
beieinander, dass in einer gemeinsamen Fläche die abgewandten Facetten
durchschlagen und ein Gittermuster erzeugen. Getrennt sortieren sie sauber, und
man erkennt nebenbei an der Helligkeit, welche Seite man sieht. Vorder- und
Hinterkante schließen zwei schmale Bänder.

Die Ansicht wird zur Anzeige ausgedünnt (höchstens rund 70 × 26 Knoten je
Schaufel) und braucht dann etwa eine Sekunde — sie bleibt damit drehbar, auch
wenn auf feinem Gitter gerechnet wurde. Für den Export zählt immer das volle
Gitter, nie die ausgedünnte Ansicht.

## Was die Oberfläche nicht kann, und warum

**Meridiankontur und Dickenverteilung erzeugt sie nicht.** Das Inversverfahren
liefert die Wölbung; Kantenlage, Sehnenlängen und Profildicke müssen von außen
kommen. Sie stammen aus einer **Vorlageschaufel** im `.rtzt`-Format
(`Referenz/_mhn/vorlage_MHN1550.rtzt`), die auf den eingestellten
Außendurchmesser skaliert wird. Wer eine andere Meridiankontur braucht, gibt
eine andere Vorlage vor.

**η_h und σ sagt sie nicht vorher.** Das Verfahren ist reibungsfrei. Der
hydraulische Wirkungsgrad ist eine Eingabe, keine Ausgabe, und die Thoma-Zahl
lässt sich aus der Schaufeldruckverteilung dieses Verfahrens nicht belastbar
bestimmen (`src/inverse_design/loads.py`, Abschnitt „Grenze des Verfahrens").
Beide Größen liefert erst die CFD.

## Ausgabe

*.rtzt speichern* schreibt nur die Schaufel. *CFD-Paket schreiben* legt zusätzlich
Kanalkontur, Eintrittsprofil und die Sollverteilungen zum Abgleich ab — dieselben
Dateien wie `Referenz/_mhn/cfd_paket.py`, beschrieben in
`Referenz/_mhn/CFD_UEBERGABE.md`.

*Parameter sichern* und *laden* legt Betriebspunkt und Belastung als JSON ab, um
Entwurfsstände wiederzufinden.
