#!/bin/bash
#
# Restschritte nach snappyHexMesh + reconstructPar: periodische Raender
# koppeln, auf Meter skalieren, abnehmen. Setzt ein fertiges
# constant/polyMesh voraus.
#
KERNE=${1:-12}
HIER="$(cd "$(dirname "$0")" && pwd)"

set +e
source /opt/openfoam13/etc/bashrc
set -e
cd "$HIER"

ZELLEN=$(head -c 2000 constant/polyMesh/owner | grep -a -oP 'nCells:\K[0-9]+')
echo "Zellen in constant/polyMesh: $ZELLEN"
if [ "$ZELLEN" -lt 400000 ] || [ "$ZELLEN" -gt 900000 ]; then
    echo "FEHLER: passt nicht zum gesnappten Netz."; exit 1
fi
rm -rf processor*

echo "== createPatch: cyclicAMI =="
cat > system/createPatchDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    {
        name per1;
        patchInfo
        {
            type            cyclicAMI;
            neighbourPatch  per2;
            transform       rotational;
            rotationAxis    (0 0 1);
            rotationCentre  (0 0 0);
        }
        constructFrom patches;
        patches (per1);
    }
    {
        name per2;
        patchInfo
        {
            type            cyclicAMI;
            neighbourPatch  per1;
            transform       rotational;
            rotationAxis    (0 0 1);
            rotationCentre  (0 0 0);
        }
        constructFrom patches;
        patches (per2);
    }
);
EOF
createPatch -overwrite > log.createPatch 2>&1
grep -i -E "AMI|weight" log.createPatch | head -20 || true

echo "== transformPoints: mm -> m =="
transformPoints "scale=(0.001 0.001 0.001)" > log.transformPoints 2>&1

echo "== checkMesh =="
checkMesh -allGeometry -allTopology > log.checkMesh 2>&1 || true

echo
echo "---------------- Ergebnis ----------------"
sed -n '/Mesh stats/,/^$/p' log.checkMesh
echo "--- Patches ---"
sed -n '/patch  *[0-9]/,/^$/p' log.checkMesh | head -20
awk '/Checking geometry/,0' log.checkMesh | grep -E "Overall domain|Max aspect|non-orthogonality|Max skewness|\*\*\*|Mesh OK|Failed"
