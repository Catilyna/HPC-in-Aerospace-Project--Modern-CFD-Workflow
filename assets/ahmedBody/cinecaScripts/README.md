# Running the Ahmed body case on Leonardo

This case uses OpenFOAM Foundation 14. Leonardo's provided OpenFOAM module is
version 12, so first install OpenFOAM 14 as described in the repository's
[CINECA installation guide](../../../openFoamCinecaInstructions/README.md).

## Prepare the case

1. Copy the complete `assets/ahmedBody` directory to a directory on Leonardo's
   `$WORK` filesystem. Submit the job from that copied case directory; the
   solver and mesher generate large files there.
2. Build the project's `getStlDim` and `calculateWallLayers` utilities using
   OpenFOAM 14. See the repository's [utility build instructions](../../../README.md#utilities).
   In the job environment, both commands must be found on `PATH` (normally
   through `FOAM_USER_APPBIN`).
3. Edit `cinecaScripts/run_ahmed_body.slurm` and replace `YOUR_ACCOUNT` with
   the Leonardo account assigned to your project. The script loads the same
   GCC/OpenMPI modules used by the installation guide; adjust the OpenFOAM
   `source` path if you installed it somewhere else.

The batch request is one DCGP CPU node with 64 MPI tasks.
Before meshing, the script sets `nCores` in `system/workflowParams` to the
Slurm-allocated task count; `Allrun.pre` uses that value and updates the mesh
decomposition accordingly.

## Submit and monitor

From the case directory:

```bash
sbatch cinecaScripts/run_ahmed_body.slurm
squeue -u "$USER"
```

The job runs `./Allrun.pre` to generate and check the mesh, then `./Allrun` to
run the solver, reconstruct the results, and compute vorticity. The `-y` flag
allows the preprocessing script to continue non-interactively if its
pre-mesh layer-coverage heuristic warns about the configured layer thickness.
Review that warning and the final layer-coverage reports in the job output.

Slurm writes `ahmed-body-<jobid>.out` and `ahmed-body-<jobid>.err` in the
directory from which you submit. Monitor or check a completed job with:

```bash
tail -f ahmed-body-<jobid>.out
sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed
```

The script does not clean existing results before running. For a fresh
preprocessing and simulation run, load the OpenFOAM environment and run
`./Allclean` from the case directory before submitting; this removes generated
mesh and simulation output.

## Check Python libraries for reports

The solver job does not need these Python packages, but `makePdf.sh` and its
plot/image scripts use NumPy, SciPy, VTK, and Matplotlib. On a Leonardo login
node, load the modules and activate the Python environment that you intend to
use for `makePdf.sh`, then run:

```bash
module load gcc/12.2.0 openmpi/4.1.6--gcc--12.2.0-cuda-12.2
source "$HOME/OpenFOAM/OpenFOAM-14/etc/bashrc"
command -v python3
python3 --version
python3 - <<'PY'
import matplotlib
import numpy
import scipy
import vtk

print("NumPy", numpy.__version__)
print("SciPy", scipy.__version__)
print("Matplotlib", matplotlib.__version__)
print("VTK", vtk.vtkVersion.GetVTKVersion())
PY
```

If imports complete and print versions, those packages are available to that
Python interpreter. An `ImportError` or other traceback identifies an
unavailable package or a broken installation. If you need to verify the
compute-node environment specifically, start a short one-task allocation:

```bash
srun --account=YOUR_ACCOUNT --partition=dcgp_usr_prod --nodes=1 \
    --ntasks=1 --time=00:05:00 --pty bash -l
```

Then load the same modules, activate the Python environment, and run the
import check there. Also check `command -v pdflatex` if you intend to build
the PDF report; it is a separate non-Python dependency.