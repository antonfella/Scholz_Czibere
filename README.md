# Inverses 3D-Entwurfsverfahren für axiale und diagonale Wasserturbinen

Verfahren vom Zangeneh-Typ: vorgegeben wird die **Schaufelbelastung** als Verteilung
der Drehimpulsdichte r·c̄_θ über Meridiankoordinate und Spannweite, gesucht ist die
**Schaufelmittelfläche**. Umgesetzt als eigenständige Python-Bibliothek mit
Desktop-Oberfläche.

**Einstieg und aktuell verifizierter Stand: [`ONBOARDING.md`](ONBOARDING.md).**
Der ältere, ausführliche Entwicklungsstand steht in
[`PROJEKTSTAND.md`](PROJEKTSTAND.md); das neuere CFD-Ergebnis in
[`CFD/CFD_ERGEBNIS.md`](CFD/CFD_ERGEBNIS.md). Die Erweiterungsrechnung mit
Nabenkonus und konischem Saugrohr ist in
[`CFD/SAUGROHR_VALIDIERUNG.md`](CFD/SAUGROHR_VALIDIERUNG.md) dokumentiert.

---

## Schnellstart

```
python app/oberflaeche.py     # Entwurfsoberfläche
python -m pytest -q           # 152 Tests (verifiziert am 17.08.2026)
```

Python 3.14 mit NumPy, SciPy und matplotlib. Sonst nichts — die Oberfläche ist
tkinter, das zur Standardbibliothek gehört.

Ohne Fenster:

```python
import sys; sys.path.insert(0, "app")
from kern import Betriebspunkt, Belastung, Rechenoptionen, entwerfen, cfd_paket
e = entwerfen(Betriebspunkt(d_a=1.68, n_rpm=200, h=5.2, q=12.0, b=6, eta_h=0.92),
              Belastung(), Rechenoptionen.stufe("fein"))
print(e.kennzahlen)
cfd_paket(e, "ausgabe")
```

## Wo was liegt

| Pfad | Inhalt |
|---|---|
| `src/inverse_design/` | die Bibliothek, 15 Module, acht Schichten |
| `tests/` | 152 Tests, u. a. Ordnungsmessungen der Diskretisierung |
| `app/` | Rechenkern und Oberfläche — [`app/README.md`](app/README.md) |
| `Referenz/` | Herleitungsabgleich, Architektur, Auswertungen |
| `Referenz/_mhn/` | die Auslegung MHN-1680 und das CFD-Paket |
| `Literatur/` | Quellen und Beschaffungsstand |
| [`FAHRPLAN.md`](FAHRPLAN.md) | Phasenplan mit Abnahmekriterien |

Die wichtigsten Einzeldokumente:

- [`Referenz/PHASE0_Referenzimplementierung.md`](Referenz/PHASE0_Referenzimplementierung.md) — Gleichungssatz, elf Fallstricke, Testfallbasis
- [`Referenz/GLEICHUNGSABGLEICH.md`](Referenz/GLEICHUNGSABGLEICH.md) — acht Ergebnisse zum Abgleich Borges / Zangeneh / Yang / Leguizamón
- [`Referenz/ARCHITEKTUR.md`](Referenz/ARCHITEKTUR.md) — Schichten, Datenmodell, Konventionsregister
- [`Referenz/_mhn/CFD_UEBERGABE.md`](Referenz/_mhn/CFD_UEBERGABE.md) — Randbedingungen und Vorhersagen für die Validierung
- [`Referenz/_mhn/MHN1680_meridianschnitt_saugrohr.csv`](Referenz/_mhn/MHN1680_meridianschnitt_saugrohr.csv) — Meridianschnitt von Laufrad, Nabenkonus und Saugrohr

## Rechtliche Grenze — bitte beachten

Die Referenzimplementierung von Leguizamón & Avellan (`Referenz/Leguizamon2020_MATLAB/`)
steht unter **GPL-3.0**. Der eigene Code ist **Clean-Room**: aus den publizierten
Gleichungen geschrieben, ohne den MATLAB-Quelltext als Vorlage zu lesen. Der
GPL-Code wurde ausschließlich **ausgeführt**, um Zahlen zum Vergleich zu erzeugen
(`Referenz/_orakel/`, Ergebnisse in `Referenz/ORAKELABGLEICH.md`).

**Diese Trennung ist beim Weiterarbeiten einzuhalten.** Sie ist der Grund, warum die
eigene Bibliothek unter einer freien Lizenz weitergegeben werden kann. Wird der
GPL-Quelltext als Vorlage gelesen, ist das dahin.

Der Aufsatz selbst steht unter CC BY und darf zitiert und verwendet werden — die
Beschränkung betrifft nur den Quelltext.
