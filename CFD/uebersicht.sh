#!/bin/bash
# Welche Loeserlaeufe gibt es, wie weit sind sie?
HIER="$(cd "$(dirname "$0")" && pwd)"
cd "$HIER"
echo "simpleFoam-Prozesse: $(pgrep -c -f simpleFoam)"
echo
for F in lauf lauf_*; do
    [ -d "$F" ] || continue
    printf '%-16s' "$F"
    Z=$(ls -d "$F"/[0-9]* 2>/dev/null | xargs -n1 basename 2>/dev/null | paste -sd' ')
    printf 'Zeiten: %-16s' "${Z:-keine}"
    if [ -f "$F/log.simpleFoam" ]; then
        printf '%s' "$(grep '^Time = ' "$F/log.simpleFoam" | tail -1)"
    fi
    if [ -f "$F/constant/MRFProperties" ]; then
        printf '   MRF: %s' "$(grep -oP 'nonRotatingPatches\s+\K\([^)]*\)' "$F/constant/MRFProperties")"
        printf ' omega=%s' "$(grep -oP 'omega\s+\K[0-9.]+' "$F/constant/MRFProperties")"
    fi
    echo
done
