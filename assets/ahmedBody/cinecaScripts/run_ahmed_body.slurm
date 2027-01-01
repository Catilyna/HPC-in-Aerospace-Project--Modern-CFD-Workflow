#!/bin/bash
#SBATCH --job-name=ahmed-body
#SBATCH --account=YOUR_ACCOUNT #TODO: Replace with your account name
#SBATCH --partition=dcgp_usr_prod
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=ahmed-body-%j.out
#SBATCH --error=ahmed-body-%j.err

module load gcc/12.2.0 openmpi/4.1.6--gcc--12.2.0-cuda-12.2 || {
    echo "Failed to load the required GCC/OpenMPI modules." >&2
    exit 1
}
source "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc" || {
    echo "Failed to source the OpenFOAM 14 environment." >&2
    exit 1
}

set -e

CASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$CASE_DIR"

if [ -z "${SLURM_NTASKS:-}" ]; then
    echo "SLURM_NTASKS is unset; submit this script with sbatch." >&2
    exit 1
fi

for utility in calculateWallLayers getStlDim; do
    if ! command -v "$utility" >/dev/null 2>&1; then
        echo "Required OpenFOAM utility '$utility' was not found in PATH." >&2
        echo "Build the project utilities and ensure FOAM_USER_APPBIN is on PATH." >&2
        exit 1
    fi
done

foamDictionary -entry nCores -set "$SLURM_NTASKS" system/workflowParams

echo "Case directory: $CASE_DIR"
echo "MPI tasks: $SLURM_NTASKS"
echo "workflowParams nCores: $(foamDictionary -entry nCores -value system/workflowParams)"
echo "OpenFOAM: $WM_PROJECT_VERSION"

./Allrun.pre -y
./Allrun
