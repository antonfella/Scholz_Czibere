#!/bin/bash
# Kurzer Stand des laufenden oder beendeten Loeserlaufs.  ./stand.sh [FALL]
FALL="${1:-$(cd "$(dirname "$0")" && pwd)/lauf}"
cd "$FALL" || exit 1

echo "Iteration: $(grep '^Time = ' log.simpleFoam | tail -1)"
echo "laeuft:    $(pgrep -c -f simpleFoam) Prozesse"
echo
echo "AMI-Gewichte:"
grep -m2 'AMI: Patch .* sum(weights)' log.simpleFoam | sed 's/^/  /'
echo
D=$(ls -t postProcessing/kraefte/*/moment.dat 2>/dev/null | head -1)
if [ -n "$D" ]; then
    echo "Drehmoment um z, eine Schaufel [Nm]  (Soll 4480, Maschine x6 = 26879):"
    grep -v '^#' "$D" | awk '{print "  it " $1 "   M_z = " $4}' | tail -6
    LETZT=$(grep -v '^#' "$D" | tail -1 | awk '{print $4}')
    echo "  -> Maschine: $(echo "$LETZT" | awk '{printf "%.0f", $1*6}') Nm"
    echo "     Leistung: $(echo "$LETZT" | awk '{printf "%.1f", $1*6*20.944/1000}') kW   (Soll 562,9)"
fi
echo
echo "Letzte Residuen:"
grep -E 'Solving for (Ux|p)' log.simpleFoam | tail -2 | sed 's/^/  /'
