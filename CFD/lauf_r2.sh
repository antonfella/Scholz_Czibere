#!/bin/bash
#
# R2: wie R1, aber Nabe und Kranz REIBUNGSFREI (slip).
#
# Zweck (CFD_PLAN.md Abschnitt 7): das Inversverfahren ist reibungsfrei, Nabe
# und Kranz sind darin Stromflaechen. Bleibt ein Restdrall an den Endwaenden
# auch mit slip bestehen, liegt er am Verfahren; verschwindet er, war es die
# Endwandgrenzschicht. Gleiches Netz wie R1 -- der Vergleich ist eine reine
# Differenz der Randbedingung.
#
# Gestartet wird aus dem GLEICHFOERMIGEN Anfangsfeld (0/), nicht aus dem
# konvergierten R1-Ergebnis: dessen Felder liegen binaer vor, und
# foamDictionary zerlegt sie beim Umschreiben der Randbedingungen
# ("Expected a '(' while reading VectorSpace").
#
# Turbulenzgroessen an den slip-Waenden: zeroGradient. Wandfunktionen haben
# dort nichts zu suchen, es gibt keine Wandschubspannung.
set +e
for k in /usr/lib/openfoam/openfoam2*/etc/bashrc; do [ -f "$k" ] && source "$k"; done
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
QUELL="$HIER/lauf_srf"
ZIEL="$HIER/lauf_srf_r2"
KERNE="${1:-12}"

rm -rf "$ZIEL"
mkdir -p "$ZIEL"
cp -r "$QUELL/0" "$QUELL/constant" "$QUELL/system" "$ZIEL/"
cd "$ZIEL"
rm -rf processor* log.* postProcessing dynamicCode

python3 - <<'PY'
s = open("0/Urel").read()
s = s.replace("""    blade   { type noSlip; }
    hub     { type noSlip; }

    // steht im Absolutsystem still -> im Relativsystem -omega x r
    shroud  { type SRFVelocity; inletValue uniform (0 0 0); relative no;
              value uniform (0 0 0); }""",
"""    blade   { type noSlip; }

    // R2: reibungsfrei. Nabe und Kranz sind im Entwurfsverfahren
    // Stromflaechen; slip bildet genau das ab.
    hub     { type slip; }
    shroud  { type slip; }""")
open("0/Urel", "w").write(s)

ersatz = {
    "0/k":     '"(hub|shroud)" { type zeroGradient; }\n    blade',
    "0/omega": '"(hub|shroud)" { type zeroGradient; }\n    blade',
    "0/nut":   '"(hub|shroud)" { type calculated; value uniform 0; }\n    blade',
}
for f, neu in ersatz.items():
    s = open(f).read().replace('"(blade|hub|shroud)"', neu)
    open(f, "w").write(s)
print("slip gesetzt")
PY

for F in blade hub shroud; do
    printf '  %-8s %s\n' "$F" "$(grep -A1 "    $F " 0/Urel | grep -oP 'type \K[a-zA-Z]+' | head -1)"
done

sed -i 's/endTime   2000;/endTime   1500;/' system/controlDict

decomposePar -force > log.decomposePar 2>&1
mpirun -np "$KERNE" SRFSimpleFoam -parallel > log.SRFSimpleFoam 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1
echo "R2 fertig bei $(grep '^Time = ' log.SRFSimpleFoam | tail -1)"
