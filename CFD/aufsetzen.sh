#!/bin/bash
#
# Loeserfall MHN-1680 aus dem cfMesh-Netz aufsetzen.
#
#   wsl -d Ubuntu-24.04
#   cd /mnt/c/Users/Mr.X/Documents/GitHub/Scholz_Czibere/CFD
#   ./aufsetzen.sh [NETZFALL] [ZIEL]
#
# Betriebspunkt (Solverkonvention, Stroemung +z, Drehachse +z):
#   omega  = +20,944 1/s        Q = 12,0 m3/s      H = 5,2 m
#   c_m    =  6,788 m/s         r*c_theta,ein = +2,2399 m2/s (Freiwirbel)
#   nu     =  1,31e-6 m2/s      rho = 1000 kg/m3
#   Sollwerte: M = 26 879 Nm gesamt = 4 480 Nm je Schaufel, P = 562,9 kW
#
# p ist kinematisch (m2/s2). Alle Druecke und Momente sind mit rho = 1000 zu
# multiplizieren, bevor sie gegen 57,8 kPa und 26 879 Nm gehalten werden.
set +e
BRC=""
for k in /usr/lib/openfoam/openfoam2*/etc/bashrc /opt/openfoam2*/etc/bashrc; do
    [ -f "$k" ] && BRC="$k"
done
source "$BRC"
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
NETZ="${1:-$HIER/cfmesh}"
ZIEL="${2:-$HIER/lauf}"

[ -d "$NETZ/constant/polyMesh" ] || { echo "FEHLER: kein Netz in $NETZ"; exit 1; }

rm -rf "$ZIEL"
mkdir -p "$ZIEL/system" "$ZIEL/constant" "$ZIEL/0"
cp -r "$NETZ/constant/polyMesh" "$ZIEL/constant/"
cd "$ZIEL"

# ---------------------------------------------------------------- constant
cat > constant/transportProperties <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel  Newtonian;
nu              1.31e-06;   // Wasser bei 10 Grad C
EOF

cat > constant/turbulenceProperties <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType  RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
EOF

# Das ganze Gebiet rotiert -- es braucht trotzdem eine benannte Zellzone.
# `cellZone all` ist KEIN Schlagwort; in der ESI-Vorlage rotatingCylinders
# heisst die vorhandene Zone zufaellig "all". Hier wird sie erzeugt.
cat > system/topoSetDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    {
        name    rotor;  type cellSet;     action new;
        source  boxToCell;
        box     (-1e6 -1e6 -1e6) (1e6 1e6 1e6);
    }
    {
        name    rotor;  type cellZoneSet; action new;
        source  setToCellZone;  set rotor;
    }
);
EOF

# nonRotatingPatches: der Kranz steht im Absolutsystem still (Laufrad einer
# Axialturbine dreht mit der Nabe, der Kranz ist der feststehende Laufradring),
# ebenso Ein- und Auslass. Schaufel und Nabe drehen mit -- MRF erledigt das,
# sie bekommen deshalb schlicht `noSlip`.
cat > constant/MRFProperties <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1
{
    cellZone            rotor;
    active              yes;
    nonRotatingPatches  (shroud inlet outlet);
    origin              (0 0 0);
    axis                (0 0 1);
    omega               20.944;
}
EOF

# ---------------------------------------------------------------------- 0
# Freiwirbel: c_theta = 2,2399/r, c_m = 6,788, c_r = 0, Stroemung +z.
# e_theta = (-y/r, x/r, 0).
cat > 0/U <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 6.788);

boundaryField
{
    inlet
    {
        type            codedFixedValue;
        value           uniform (0 0 6.788);
        name            freiwirbel;
        code
        #{
            const fvPatch& pp = patch();
            const vectorField& cf = pp.Cf();
            vectorField v(pp.size(), Zero);
            forAll(cf, i)
            {
                const scalar x = cf[i].x();
                const scalar y = cf[i].y();
                const scalar r = Foam::max(Foam::sqrt(x*x + y*y), SMALL);
                const scalar ct = 2.2399/r;
                v[i] = vector(-ct*y/r, ct*x/r, 6.788);
            }
            operator==(v);
        #};
    }
    outlet  { type pressureInletOutletVelocity; value uniform (0 0 6.788); }
    blade   { type noSlip; }
    hub     { type noSlip; }
    shroud  { type noSlip; }
    per1    { type cyclicAMI; }
    per2    { type cyclicAMI; }
}
EOF

cat > 0/p <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions      [0 2 -2 0 0 0 0];   // kinematisch, x rho fuer Pa
internalField   uniform 0;
boundaryField
{
    inlet   { type zeroGradient; }
    outlet  { type fixedValue; value uniform 0; }
    blade   { type zeroGradient; }
    hub     { type zeroGradient; }
    shroud  { type zeroGradient; }
    per1    { type cyclicAMI; }
    per2    { type cyclicAMI; }
}
EOF

# k = 1,5 (I |c|)^2 mit I = 3 % und |c| ~ 8 m/s
# omega = sqrt(k)/(C_mu^0,25 l), l = 0,07 D_h, D_h = 2(0,84-0,378) = 0,924 m
cat > 0/k <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object k; }
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0.0864;
boundaryField
{
    inlet   { type fixedValue; value uniform 0.0864; }
    outlet  { type inletOutlet; inletValue uniform 0.0864; value uniform 0.0864; }
    "(blade|hub|shroud)" { type kqRWallFunction; value uniform 0.0864; }
    per1    { type cyclicAMI; }
    per2    { type cyclicAMI; }
}
EOF

cat > 0/omega <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object omega; }
dimensions      [0 0 -1 0 0 0 0];
internalField   uniform 8.3;
boundaryField
{
    inlet   { type fixedValue; value uniform 8.3; }
    outlet  { type inletOutlet; inletValue uniform 8.3; value uniform 8.3; }
    "(blade|hub|shroud)" { type omegaWallFunction; value uniform 8.3; }
    per1    { type cyclicAMI; }
    per2    { type cyclicAMI; }
}
EOF

cat > 0/nut <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet   { type calculated; value uniform 0; }
    outlet  { type calculated; value uniform 0; }
    "(blade|hub|shroud)" { type nutkWallFunction; value uniform 0; }
    per1    { type cyclicAMI; }
    per2    { type cyclicAMI; }
}
EOF

# ------------------------------------------------------------------ system
cat > system/controlDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     simpleFoam;
startFrom       latestTime;   startTime 0;
stopAt          endTime;      endTime   3000;
deltaT          1;
writeControl    timeStep;     writeInterval 500;
purgeWrite      2;
writeFormat     binary;       writePrecision 8;
writeCompression off;
timeFormat      general;      timePrecision 6;
runTimeModifiable true;

functions
{
    // Drehmoment auf EINE Schaufel. Sollwert 4 480 Nm; mal 6 fuer die
    // Maschine, zu vergleichen mit 26 879 Nm.
    kraefte
    {
        type            forces;
        libs            ("libforces.so");
        writeControl    timeStep;   writeInterval 20;
        patches         (blade);
        rho             rhoInf;     rhoInf 1000;
        CofR            (0 0 0);
    }
    // Konvergenz wird an diesen beiden Groessen abgelesen, nicht an den
    // Residuen: massengemittelter Austrittsdrall und Drehmoment.
    residuen
    {
        type            solverInfo;
        libs            ("libutilityFunctionObjects.so");
        fields          (U p k omega);
        writeControl    timeStep;   writeInterval 1;
    }
    austritt
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;   writeInterval 20;
        regionType      patch;      name outlet;
        operation       weightedAreaAverage;
        writeFields     false;
        weightField     phi;
        fields          (U p);
    }
}
EOF

# Das cfMesh-Netz hat Schiefe ~18 und Nichtorthogonalitaet ~84. Ohne die
# begrenzten Schemata und zwei Nichtorthogonalitaetskorrektoren laeuft es
# nicht stabil; skewCorrected faengt die Lagenuebergaenge ab.
cat > system/fvSchemes <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes      { default steadyState; }
gradSchemes     { default cellLimited Gauss linear 1; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss limitedLinear 1;
    div(phi,omega)  bounded Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes     { default Gauss linear limited corrected 0.33; }
interpolationSchemes { default skewCorrected linear; }
snGradSchemes        { default limited corrected 0.33; }
wallDist             { method meshWave; }
EOF

cat > system/fvSolution <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p       { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel;
                    tolerance 1e-8; relTol 0.05; nSweeps 2; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 2;
    consistent      no;
    residualControl { p 1e-5; U 1e-5; "(k|omega)" 1e-5; }
}
relaxationFactors
{
    fields    { p 0.3; }
    equations { U 0.7; "(k|omega)" 0.7; }
}
EOF

cat > system/decomposeParDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 12;
method scotch;
EOF

echo "== topoSet: Zellzone rotor =="
topoSet > log.topoSet 2>&1
grep -E "Writing|cells" log.topoSet | tail -3

echo "Fall aufgesetzt: $ZIEL"
echo "Netz: $(head -c 2000 constant/polyMesh/owner | grep -a -oP 'nCells:\K[0-9]+') Zellen"
echo
echo "Starten mit:  ./rechnen.sh"
