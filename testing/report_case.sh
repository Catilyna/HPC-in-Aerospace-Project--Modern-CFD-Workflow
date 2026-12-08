#!/bin/bash
# Prepare real CFD input data in a disposable OpenFOAM checkout.
# Independent of the integration workflow; no changes to numerical settings.
source /opt/openfoam14/etc/bashrc || exit 1
set -eo pipefail
ulimit -c 0
test "$WM_PROJECT_VERSION" = 14
test "$(getconf _NPROCESSORS_ONLN)" -ge 2
for utility in getStlDim calculateWallLayers; do
    (cd "utilities/$utility" && wmake)
    command -v "$utility"
done
cd assets/ahmedBody
# main checks its default core count before parsing -c.
foamDictionary -entry nCores -set 2 system/workflowParams
./Allrun.pre -c 2 -m S
mpirun -np 2 checkMesh -parallel > log.reportCheckMesh 2>&1
grep -F 'Mesh OK' log.reportCheckMesh
./Allrun
for log in log.potentialFoam log.foamRun log.reconstructPar log.foamPostProcess; do
    test -s "$log"
    grep -Eq '^End[[:space:]]*$' "$log"
done
latest=$(foamListTimes -latestTime | tail -n 1)
[[ "$latest" =~ ^[0-9]+([.][0-9]+)?$ ]]
awk -v t="$latest" 'BEGIN {exit !(t > 0)}'
for field in U p k omega vorticity; do test -s "$latest/$field"; done
# Confirm that actual sampled data are available before running the report.
for pattern in 'wakePlanes/*/symmetryPlane.vtk' 'bodySurfaces/*/body.vtk' \
    'bodySurfaces/*/legs.vtk' 'velocityProfiles/*/*.xy' 'forces/*/forces.dat' 'probes1/*/U'; do
    find postProcessing -type f -path "postProcessing/$pattern" -size +0c -print -quit | grep -q .
done
echo 'PASS: CFD input data generated (not a convergence test)'
