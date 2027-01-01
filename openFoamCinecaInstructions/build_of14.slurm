#!/bin/bash
#SBATCH --job-name=build_of14
#SBATCH --account=<YOUR_ACCOUNT>
#SBATCH --partition=dcgp_usr_prod
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

# Load modules and expose local bison/yacc
module load gcc/12.2.0 openmpi/4.1.6--gcc--12.2.0-cuda-12.2
export PATH="$HOME/.local/bin:$PATH"

echo "=== Environment Check ==="
module list
which gcc g++ mpicc mpirun bison yacc flex cmake
gcc --version | head -n 1

# Source OpenFOAM 14 (keep 'set -e'/'set -u' off before this line)
source "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc"
export WM_NCOMPPROCS=${SLURM_CPUS_PER_TASK}
env | grep -E '^(WM_PROJECT_DIR|WM_THIRD_PARTY_DIR|WM_COMPILER|WM_MPLIB|WM_PROJECT_VERSION|WM_NCOMPPROCS)='

# Build ThirdParty-14 (Scotch / PT-Scotch; skips ParaView)
echo "=== Building ThirdParty-14 at $(date) ==="
cd "$WM_THIRD_PARTY_DIR" || exit 1
./Allwmake -j "${SLURM_CPUS_PER_TASK}" > log.Allwmake 2>&1
echo "ThirdParty exit code: $?"

# Build OpenFOAM-14
echo "=== Building OpenFOAM-14 at $(date) ==="
cd "$WM_PROJECT_DIR" || exit 1
./Allwmake -j "${SLURM_CPUS_PER_TASK}" > log.Allwmake 2>&1
echo "OpenFOAM exit code: $?"

echo "=== Finished at $(date) ==="