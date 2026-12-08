#!/bin/bash
# Runs inside the OpenFOAM Docker image, only in a disposable checkout.
source /opt/openfoam14/etc/bashrc || exit 1
set -eo pipefail
# Explicitly propagate errors in pipelines; OpenFOAM environment is loaded above.
ulimit -c 0
case "${TEST_STAGE:-utilities}" in utilities|mesh|solver) ;; *) exit 2 ;; esac
printf 'OpenFOAM version: %s\n' "$WM_PROJECT_VERSION"
test "$WM_PROJECT_VERSION" = 14
printf 'Available processors: %s\n' "$(getconf _NPROCESSORS_ONLN)"
mpirun --version
for utility in getStlDim calculateWallLayers; do
    (cd "utilities/$utility" && wmake)
    command -v "$utility"
    echo "PASS: compiled $utility"
done
cd assets/ahmedBody
# Test actual utilities using the parameters from main, not the previous PR.
read_param() { foamDictionary -entry "$1" -value system/workflowParams; }
calculateWallLayers "$(read_param targetYPlus)" "$(read_param referenceVelocity)" \
    "$(read_param kinematicViscosity)" "$(read_param skinFrictionCoefficient)" \
    "$(read_param nSurfaceLayers)" "$(read_param expansionRatio)"
getStlDim constant/geometry/ahmedBody.stl "$(read_param backgroundMeshSize)"
# Check the analytic wall-layer formula with rounding tolerance.
python3 - <<'PY'
import math
import re
from pathlib import Path

def number(path, key):
    text = Path(path).read_text()
    return float(re.search(r'^\s*' + key + r'\s+([^;]+);', text, re.M)[1])

p = 'system/workflowParams'
l = 'system/layerParams'
u = number(p, 'referenceVelocity')
nu = number(p, 'kinematicViscosity')
y = number(p, 'targetYPlus')
cf = number(p, 'skinFrictionCoefficient')
n = number(p, 'nSurfaceLayers')
r = number(p, 'expansionRatio')
t = 2*y*nu/(u*math.sqrt(cf/2))
assert math.isclose(number(l, 'firstLayerThickness'), t, rel_tol=1e-5)
assert math.isclose(number(l, 'totalLayerThickness'), t*(r**n-1)/(r-1), rel_tol=1e-5)
assert number(l, 'nSurfaceLayers') == n
assert math.isclose(number(l, 'expansionRatio'), r, rel_tol=1e-5)
d = 'system/domainParams'
for key in ('domainVolume', 'refinementBoxVolume', 'surfaceArea'):
    assert number(d, key) > 0, key
for axis in 'xyz':
    assert number(d, axis + 'Max') > number(d, axis + 'Min'), axis
assert number(d, 'refinementBoxVolume') <= number(d, 'domainVolume')
assert math.isclose(number(d, 'backgroundCellSize'), number(p, 'backgroundMeshSize'), rel_tol=1e-5)
match = re.search(r'^\s*nCells\s+\((\d+)\s+(\d+)\s+(\d+)\);', Path(d).read_text(), re.M)
assert match and all(int(v) > 0 for v in match.groups()), 'Invalid nCells'
print('PASS: utility outputs and layer formula')
PY
if calculateWallLayers 0 30 1.5e-5 0.003 5 1.2 > log.invalidLayerInput 2>&1; then
    echo 'FAIL: invalid targetYPlus was accepted'; exit 1
fi
grep -F 'targetYPlus must be positive' log.invalidLayerInput
if getStlDim constant/geometry/ahmedBody.stl 0 > log.invalidStlInput 2>&1; then
    echo 'FAIL: invalid background cell size was accepted'; exit 1
fi
grep -F 'Target size must be positive' log.invalidStlInput
echo 'PASS: utilities reject invalid input'
# Remove the utility outputs: RunFunctions will create fresh ones during meshing.
rm -f system/layerParams system/domainParams
if [ "$TEST_STAGE" = utilities ]; then exit 0; fi
# The main script checks its default core count before parsing -c.
# Limit the test configuration to 2 MPI ranks in this disposable case.
test "$(getconf _NPROCESSORS_ONLN)" -ge 2
foamDictionary -entry nCores -set 2 system/workflowParams
echo "Running mesh S with 2 MPI ranks (temporary checkout only)"
./Allrun.pre -c 2 -m S
# Independent check: do not rely only on the wrapper's return code.
mpirun -np 2 checkMesh -parallel > log.ciCheckMesh 2>&1
cat log.ciCheckMesh
grep -F 'Mesh OK' log.ciCheckMesh
if grep -Eq 'Failed [1-9][0-9]* mesh checks' log.ciCheckMesh; then
    echo 'FAIL: checkMesh reported failed checks'; exit 1
fi
cells=$(awk '$1 == "cells:" { print $2; exit }' log.ciCheckMesh)
[[ "$cells" =~ ^[0-9]+$ ]]
[[ "$cells" -gt 0 && "$cells" -le "$(read_param maxCells)" ]]
echo "PASS: mesh quality and cell budget ($cells cells)"
if [ "$TEST_STAGE" = mesh ]; then exit 0; fi
# Run main's actual simulation script with no numerical changes.
./Allrun
for log in log.potentialFoam log.foamRun log.reconstructPar log.foamPostProcess; do
    test -s "$log"
    grep -Eq '^End[[:space:]]*$' "$log"
done
# Require reconstructed final solution and post-processing, not just exit code.
latest=$(foamListTimes -latestTime | tail -n 1)
[[ "$latest" =~ ^[0-9]+([.][0-9]+)?$ ]]
awk -v t="$latest" 'BEGIN {exit !(t > 0)}'
for field in U p k omega vorticity; do test -s "$latest/$field"; done
find postProcessing/forceCoeffs -name forceCoeffs.dat -size +0c -print -quit | grep -q .
echo "PASS: solver execution and reconstructed fields at $latest (not a convergence test)"
