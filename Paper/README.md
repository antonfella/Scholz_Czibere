# Paper

`inversentwurf.tex` — Aufsatz über Verfahren, Verifikation und Anwendung.
13 Gleichungen, 5 Tabellen, 1 Abbildung, 7 Literaturstellen, rund 3800 Wörter.

**Umfang:** geschätzt sieben Seiten in `10pt`. Die Schätzung ist grob und **nicht
verifiziert**, weil kein TeX zum Kompilieren vorhanden ist. `10pt` ist gewählt, um
die Obergrenze von acht Seiten sicher einzuhalten; `11pt` liest sich angenehmer und
kostet etwa eine Seite mehr.

## Übersetzen

```
pdflatex inversentwurf
pdflatex inversentwurf        # zweiter Lauf wegen der Querverweise
```

**Auf diesem Rechner ist kein TeX installiert** (weder MiKTeX noch TeX Live), die
Datei ist deshalb **nicht kompiliert und nicht im Satz geprüft**. Die Struktur wurde
maschinell geprüft: Umgebungen paarweise, Klammerbilanz, Mathemodus, alle 22 Labels
aufgelöst, alle sieben Literatureinträge zitiert, die eingebundene Grafik vorhanden.
Satzfehler wie überlange Tabellen oder ungünstige Umbrüche können trotzdem auftreten.

MiKTeX portabel gibt es unter <https://miktex.org/download>; benötigt werden
`babel-german`, `siunitx`, `booktabs`, `microtype`, `lmodern`, `hyperref` — alles in
einer Standardinstallation enthalten.

## Vor dem Weitergeben zu erledigen

- **Autor und Zugehörigkeit eintragen.** Das Feld ist bewusst leer
  (`\author{\textit{[Autor, Zugehörigkeit]}}`).
- Die eingebundene Grafik liegt unter `../Referenz/_bilder/6_vergleich_schaufeln.png`.
  Beim Verschieben des `.tex` den Pfad mitziehen.
- Wenn mehr Platz da ist: `\documentclass[11pt,a4paper]` liest sich besser und
  kostet rund eine Seite.

## Inhaltliche Grundlage

Alle Zahlen stammen aus reproduzierbaren Läufen dieses Projekts, nicht aus der
Literatur:

| Angabe im Aufsatz | Herkunft |
|---|---|
| Ordnungen (Tab. 1) | eigene Ordnungsmessung, 14.08.2026 |
| Gitterstudie (Tab. 2) | `app/kern.py` über drei Netzstufen |
| Auslegungspunkt (Tab. 3) | `Referenz/_mhn/auslegung.py` |
| Belastungsparameter (Tab. 4) | `Referenz/_mhn/entwurf_final.py` |
| Umschlingungswinkel (Tab. 5) | `Referenz/_bilder/plot_vergleich_schaufeln.py` |
| zurückgerechnete Belastung | `Referenz/_bilder/plot_belastung_alt.py` |

Ein Punkt im Aufsatz ist **neu** und steht sonst nirgends: der krummlinige
Laplace-Operator erreicht im Inneren zweite Ordnung (2,02), am Rand aber nur erste
(1,00). Ursache ist der gemischte Term als zweifach angewandte erste Ableitung. Der
vorhandene Test misst nur `slice(2,-2)` und sieht das nicht. Betroffen ist der
Quellterm ∇²(r·c̄_θ) an Nabe und Kranz; auf die Integralgrößen wirkt es sich nicht
sichtbar aus. Siehe `../PROJEKTSTAND.md`.
