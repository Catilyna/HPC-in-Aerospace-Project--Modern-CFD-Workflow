# Installing OpenFOAM 14 from Source on CINECA Leonardo

Leonardo's module system provides OpenFOAM 12 rather than OpenFOAM 14 (OpenFOAM Foundation). This guide compiles **OpenFOAM 14** and **ThirdParty 14** from source inside `$HOME/OpenFOAM` using GCC 12.2.0 and OpenMPI 4.1.6 via a Slurm job on the CPU-only `dcgp_usr_prod` partition.

---

## 1. Check Storage and Quotas

OpenFOAM + ThirdParty require roughly 5–10 GB and tens of thousands of files. `$HOME` (50 GB) is ideal for the installation so it persists across project allocations; keep `$WORK` (1 TB+) for simulation cases and meshes. You may revert to installing in `$WORK` if not enough space is available in the `$HOME` workspace.

```bash
df -h $HOME $WORK
df -i $HOME $WORK
# Optional Lustre quota check
command -v lfs >/dev/null && lfs quota -h -u "$USER" "$HOME"
```

---

## 2. Load the Compiler and MPI Modules

Make sure no `openfoam/12` module is loaded in `$HOME/.bashrc` to avoid library conflicts. Add the required modules and reload your shell:

```bash
echo 'module load gcc/12.2.0 openmpi/4.1.6--gcc--12.2.0-cuda-12.2' >> "$HOME/.bashrc"
source "$HOME/.bashrc"

module list
gcc --version | head -n 1
```

Confirm all build tools are present:

```bash
for tool in git make g++ gcc mpicc mpirun flex bison cmake m4 tar gzip bzip2 xz; do
    command -v "$tool" || echo "MISSING: $tool"
done
```

Expected on Leonardo: `gcc/12.2.0` and `openmpi/4.1.6--gcc--12.2.0-cuda-12.2` resolve inside Spack module paths, `/usr/bin/m4` is present, and `bison` is reported `MISSING`.

---

## 3. Install GNU Bison Locally (`$HOME/.local`)

Since Leonardo does not provide a `bison` module and `m4` is already available, compile GNU Bison into `$HOME/.local` (used for building Scotch/PT-Scotch in `ThirdParty-14`). This script compiles and installs Bison 3.8.2, the lates release of `bison` as of January 2027.

```bash
# Confirm no bison module is available under your current profile
module avail -t 2>&1 | grep -i bison

# Download and extract Bison 3.8.2
mkdir -p "$HOME/src" && cd "$HOME/src"
BISON_VER=3.8.2 
curl -fLO "[https://ftp.gnu.org/gnu/bison/bison-$](https://ftp.gnu.org/gnu/bison/bison-$){BISON_VER}.tar.gz"
tar -xzf "bison-${BISON_VER}.tar.gz"
cd "bison-${BISON_VER}"

# Compile and install without root privileges
./configure --prefix="$HOME/.local"
make -j 4
make install
```

Add `$HOME/.local/bin` to your `PATH` and verify:

```bash
echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc"
source "$HOME/.bashrc"

command -v bison yacc
bison --version | head -n 1
```

Both `bison` and `yacc` should resolve inside `$HOME/.local/bin`, and `bison --version` should report `bison (GNU Bison) 3.8.2`.

Clean up the temporary source directory:

```bash
cd "$HOME"
rm -rf "$HOME/src/bison-"*
```

---

## 4. Clone OpenFOAM 14 and ThirdParty 14 (on the Login Node)

Compute nodes lack outbound internet access, so clone both repositories from a login node before submitting the build job:

```bash
mkdir -p "$HOME/OpenFOAM"
cd "$HOME/OpenFOAM"
git clone [https://github.com/OpenFOAM/OpenFOAM-14.git](https://github.com/OpenFOAM/OpenFOAM-14.git)
git clone [https://github.com/OpenFOAM/ThirdParty-14.git](https://github.com/OpenFOAM/ThirdParty-14.git)
```

Verify both `Allwmake` scripts exist and are executable:

```bash
ls -l "$HOME/OpenFOAM/OpenFOAM-14/Allwmake" "$HOME/OpenFOAM/ThirdParty-14/Allwmake"
```

---

## 5. Verify OpenFOAM Configuration

Check the active compiler and MPI settings in `etc/bashrc`:

```bash
grep -E '(WM_COMPILER_TYPE=|WM_COMPILER=|WM_MPLIB=)' "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc" | grep -v '^#'
```

Confirm they print:

```text
export WM_COMPILER_TYPE=system
export WM_COMPILER=Gcc
export WM_MPLIB=SYSTEMOPENMPI
```

Source the environment file and verify the resolved directories:

```bash
source "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc"
env | grep -E '^(WM_PROJECT_DIR|WM_THIRD_PARTY_DIR|WM_PROJECT_VERSION|WM_COMPILER|WM_MPLIB)='
```

`WM_PROJECT_DIR` should end in `/OpenFOAM/OpenFOAM-14` and `WM_THIRD_PARTY_DIR` in `/OpenFOAM/ThirdParty-14`.

---

## 6. Check Your Slurm Account and Partition

Compilation happens on a CPU-only partition (`dcgp_usr_prod`). Please make sure you have at least one active project which has access to such partition.

```bash
sacctmgr show associations where user=$USER format=Account%30,Partition,QOS
sinfo -s
```

---

## 7. Create and Submit the Slurm Build Job

Create `$HOME/OpenFOAM/build_of14.slurm` (replace `<YOUR_ACCOUNT>` with your full account name from the previous step):

```bash
cat <<'EOF' > "$HOME/OpenFOAM/build_of14.slurm"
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
EOF
```

Submit the job from `$HOME/OpenFOAM`:

```bash
cd "$HOME/OpenFOAM"
sbatch build_of14.slurm
squeue -u "$USER"
```

*(Note: `sbatch: no gres/tmpfs specified, using default: gres/tmpfs:10g` is a normal informational notice on Leonardo.)*

*Expect about 45 minutes of compilation time.*

---

## 8. Monitor and Verify the Build

While running (`ST: R`), follow progress live (`Ctrl+C` exits the viewer without canceling the job):

```bash
squeue -j <JOBID>
tail -f "$HOME/OpenFOAM/build_of14_<JOBID>.out"
tail -f "$HOME/OpenFOAM/ThirdParty-14/log.Allwmake"
tail -f "$HOME/OpenFOAM/OpenFOAM-14/log.Allwmake"
```

*(Note: `squeue -j <JOBID> --start` only shows pending `PD` jobs; omit `--start` once the job is running.)*

After the job disappears from `squeue`, verify completion, exit codes, Scotch libraries, and compile logs:

```bash
sacct -j <JOBID> --format=JobID,State,ExitCode,Elapsed
tail -n 20 "$HOME/OpenFOAM/build_of14_<JOBID>.out"
cat "$HOME/OpenFOAM/build_of14_<JOBID>.err"

# Check for compile/link errors
grep -iE "error:|undefined reference|Stop\." "$HOME/OpenFOAM/ThirdParty-14/log.Allwmake"
grep -iE "error:|undefined reference|Stop\." "$HOME/OpenFOAM/OpenFOAM-14/log.Allwmake"

# Confirm Scotch / PT-Scotch libraries were built
find "$HOME/OpenFOAM/ThirdParty-14/platforms" -name "*scotch*" 2>/dev/null
```

Expected: `sacct` shows `COMPLETED` (`0:0`), `.out` prints both `ThirdParty exit code: 0` and `OpenFOAM exit code: 0`, `.err` is empty, and `find` lists compiled Scotch/PT-Scotch libraries.

---

## 9. Add a Self-Contained `of14` Alias

Append a single alias to `$HOME/.bashrc` so one command loads the modules and sources OpenFOAM 14:

```bash
cat <<'EOF' >> "$HOME/.bashrc"
alias of14='module load gcc/12.2.0 openmpi/4.1.6--gcc--12.2.0-cuda-12.2 && source "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc"'
EOF
source "$HOME/.bashrc"
type of14
```

*(Optional: if you also switch between OpenFOAM 12 and 14, comment out the standalone `module load` line from Step 2 in `$HOME/.bashrc` so your shell stays clean until you run `of14`.)*


> [!WARNING]  
> Compute nodes CANNOT source user-defined aliases, thus the alias which has just been created can only be used on the login nodes, NOT when submitting jobs!

---

## 10. Test the Installation

Open a fresh SSH session, activate OpenFOAM 14, verify key executables, and run a quick `blockMesh` test on a copy of the `cavity` tutorial:

```bash
of14
which blockMesh decomposePar foamRun
echo "$WM_PROJECT_VERSION | $WM_MPLIB \vert{}$WM_COMPILER"

mkdir -p "$HOME/of14_test" && cd "$HOME/of14_test"
TUT_PATH=$(find "$FOAM_TUTORIALS" -maxdepth 4 -type d -name "cavity" | head -n 1)
cp -r "$TUT_PATH" ./cavity_test
cd cavity_test
blockMesh
```

Expected: all three `which` commands point into `$HOME/OpenFOAM/OpenFOAM-14/platforms/.../bin/`, the version line prints `14 | SYSTEMOPENMPI | Gcc`, and `blockMesh` finishes with `End`.

---

## 11. Running Future Simulations with Slurm

Bash does **not** expand aliases in non-interactive `sbatch` jobs, so do not put `of14` in a Slurm script. Include these two lines explicitly instead in each job requiring OpenFOAM:

```bash
module load gcc/12.2.0 openmpi/4.1.6--gcc--12.2.0-cuda-12.2
source "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc"
```
