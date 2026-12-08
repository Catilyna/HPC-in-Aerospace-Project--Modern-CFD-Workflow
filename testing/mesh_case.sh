#!/bin/bash
# Inside a disposable Linux checkout, not the user's working tree.
source /opt/openfoam14/etc/bashrc || exit 1
set -eo pipefail
ulimit -c 0
case "${MESH_SIZE:-}" in S|M|L) ;; *) exit 2 ;; esac
test "$WM_PROJECT_VERSION" = 14
test "$(getconf _NPROCESSORS_ONLN)" -ge 2
printf 'OpenFOAM %s\n' "$WM_PROJECT_VERSION"
mpirun --version
for utility in getStlDim calculateWallLayers; do
    (cd "utilities/$utility" && wmake)
    command -v "$utility"
done
cd assets/ahmedBody
# The original script validates its default rank count before parsing -c.
foamDictionary -entry nCores -set 2 system/workflowParams
{
    printf 'size=%s\n' "$MESH_SIZE"
    printf 'mpiRanks=2\n'
    for key in maxCells nSurfaceLayers backgroundMeshSize; do
        printf '%s=%s\n' "$key" "$(foamDictionary -entry "$key" -value system/workflowParams)"
    done
} > log.meshConfig
# Preserve the return code, including an intentional preflight rejection.
rc=0
./Allrun.pre -c 2 -m "$MESH_SIZE" 2>&1 | tee log.meshWorkflow || rc=$?
printf '%s\n' "$rc" > log.meshExitCode
if [ "$rc" -eq 0 ]; then
    rc=0
    mpirun -np 2 checkMesh -parallel > log.ciCheckMesh 2>&1 || rc=$?
    cat log.ciCheckMesh
    printf '%s\n' "$rc" > log.checkExitCode
fi
# The host-side evaluator distinguishes expected rejection from real failures.
