#!/bin/bash
#
# per1/per2 auf cyclicAMI setzen.
#
# `createPatch` taugt dafuer in OpenFOAM 13 nicht: existiert der Patch bereits,
# verschiebt es nur die Flaechen und meldet "type will remain the same".
# Der Typ wird deshalb direkt in constant/polyMesh/boundary gesetzt -- das ist
# bei Turbomaschinen das uebliche Vorgehen und vollstaendig nachvollziehbar.
#
set +e
source /opt/openfoam13/etc/bashrc
set -e
cd "$(cd "$(dirname "$0")" && pwd)"

B=constant/polyMesh/boundary
[ -f "$B" ] || { echo "FEHLER: $B fehlt"; exit 1; }
cp "$B" "${B}.vor_ami"
rm -rf 0/polyMesh 2>/dev/null || true

for paar in "per1 per2" "per2 per1"; do
    set -- $paar
    P=$1; N=$2
    foamDictionary "$B" -entry "entry0/$P/type"           -set cyclicAMI
    foamDictionary "$B" -entry "entry0/$P/neighbourPatch" -set "$N"
    foamDictionary "$B" -entry "entry0/$P/transform"      -set rotational
    foamDictionary "$B" -entry "entry0/$P/rotationAxis"   -set "(0 0 1)"
    foamDictionary "$B" -entry "entry0/$P/rotationCentre" -set "(0 0 0)"
    foamDictionary "$B" -entry "entry0/$P/inGroups"       -set "1(cyclicAMI)"
done

echo "== boundary nach der Aenderung =="
sed -n '/per1/,/}/p;/per2/,/}/p' "$B"

echo
echo "== checkMesh =="
checkMesh -allGeometry -allTopology > log.checkMesh 2>&1 || true
sed -n '/Mesh stats/,/^$/p' log.checkMesh
echo "--- AMI ---"
grep -i -E "AMI|weight" log.checkMesh | head -20 || echo "(keine AMI-Zeile)"
echo "--- Geometrie ---"
awk '/Checking geometry/,0' log.checkMesh | \
    grep -E "Overall domain|Max aspect|non-orthogonality|Max skewness|\*\*\*|Mesh OK|Failed"
