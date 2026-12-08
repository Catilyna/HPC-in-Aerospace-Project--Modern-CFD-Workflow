#!/bin/bash
# The source tree is a disposable git archive, not the repository checkout.
source /opt/openfoam14/etc/bashrc || exit 1
set -eo pipefail
ulimit -c 0
case "$MAX_ITERATIONS" in 200|1000|1500) ;; *) exit 2 ;; esac
test "$WM_PROJECT_VERSION" = 14
test "$(getconf _NPROCESSORS_ONLN)" -ge 2
for utility in getStlDim calculateWallLayers; do
    (cd "utilities/$utility" && wmake)
    command -v "$utility"
done
cd assets/ahmedBody
foamDictionary -entry nCores -set 2 system/workflowParams
# Do not change relaxation factors, discretisation or physical parameters.
foamDictionary -entry endTime -set "$MAX_ITERATIONS" system/controlDict
foamDictionary -entry writeInterval -set "$MAX_ITERATIONS" system/controlDict
foamDictionary -entry ddtSchemes/default -value system/fvSchemes | tee log.cfdScheme
foamDictionary -entry SIMPLE/residualControl -value system/fvSolution > log.cfdTolerances
foamDictionary -entry targetYPlus -value system/workflowParams > log.cfdYPlusTarget
./Allrun.pre -c 2 -m S 2>&1 | tee log.cfdMeshWorkflow
mpirun -np 2 checkMesh -parallel > log.cfdCheckMesh 2>&1
grep -F 'Mesh OK' log.cfdCheckMesh
if grep -Eq 'Failed [1-9][0-9]* mesh checks' log.cfdCheckMesh; then exit 1; fi
cells=$(awk '$1 == "cells:" { print $2; exit }' log.cfdCheckMesh)
[[ "$cells" =~ ^[0-9]+$ ]]
[[ "$cells" -gt 0 && "$cells" -le "$(foamDictionary -entry maxCells -value system/workflowParams)" ]]
./Allrun 2>&1 | tee log.cfdSolverWorkflow
for log in log.potentialFoam log.foamRun log.reconstructPar log.foamPostProcess; do
    test -s "$log"
    grep -Eq '^End[[:space:]]*$' "$log"
done
latest=$(foamListTimes -latestTime | tail -n 1)
[[ "$latest" =~ ^[0-9]+([.][0-9]+)?$ ]]
printf '%s\n' "$latest" > log.cfdLatestTime
for field in U p k omega vorticity; do test -s "$latest/$field"; done
foamPostProcess -solver incompressibleFluid -latestTime -func yPlus > log.cfdYPlus 2>&1
cat log.cfdYPlus
grep -Eq '^End[[:space:]]*$' log.cfdYPlus
test -s "$latest/yPlus"
find postProcessing/forceCoeffs -name forceCoeffs.dat -size +0c -print -quit | grep -q .
find postProcessing/yPlus -name yPlus.dat -size +0c -print -quit | grep -q .
echo 'PASS: technical execution; numerical assessment follows on host'
