# HPC-in-Aerospace-Project--Modern-CFD-Workflow

High-performance CFD workflow built on OpenFOAM, optimized for scalable execution and resource efficiency on HPC clusters.

## Repository structure

```text
HPC-in-Aerospace-Project--Modern-CFD-Workflow/
├── LICENSE                        # Project license
├── README.md                      # Project overview and usage notes
├── .gitignore                     # Git ignore rules
├── assets/                        # Case assets and example simulation files
│   └── ahmedBody/                 # Ahmed body OpenFOAM case used for CFD setup
│       ├── 0.orig/                # Original boundary and initial conditions
│       │   ├── k                  # Turbulence kinetic energy field
│       │   ├── nut                # Turbulent viscosity field
│       │   ├── omega              # Specific dissipation rate field
│       │   ├── p                  # Pressure field
│       │   └── U.orig             # Velocity field template
│       ├── Allclean               # Removes generated case files
│       ├── Allrun                 # Main execution script for the case
│       ├── Allrun.pre             # Pre-processing steps before running the solver
│       ├── constant/              # Permanent flow properties and geometry
│       │   ├── geometry/          # Mesh geometry input, including the Ahmed body STL/mesh
│       │   ├── momentumTransport  # Turbulence model settings
│       │   └── physicalProperties # Fluid properties and material model data
│       └── system/                # Solver, discretization, and mesh configuration
│           ├── blockMeshDict      # Mesh generation settings
│           ├── controlDict        # Solver control parameters and runtime settings
│           ├── decomposeParDict   # Domain decomposition configuration for parallel runs
│           ├── fvSchemes          # Discretization schemes
│           ├── fvSolution         # Linear solver and algorithm settings
│           ├── meshQualityDict    # Mesh quality checks
│           ├── refineMeshDict     # Mesh refinement configuration
│           ├── snappyHexMeshDict  # SnappyHexMesh setup for geometry refinement
│           ├── surfaceFeaturesDict# Surface feature extraction settings
│           └── ...
├── src/                           # Source code folder for workflow components
│   └── (currently empty)          # Intended for future scripts or solver integrations
└── utilities/                     # Helper utilities and supporting tools
    ├── getStlDim/                 # Utility to extract STL and domain dimensions
    │   ├── getStlDim.C            # C++ source for dimension and mesh parameters
    │   └── Make/                  # OpenFOAM build files
    │       ├── files
    │       └── options
    └── calculateWallLayers/       # Utility to estimate near-wall layer parameters
        ├── calculateWallLayers.C  # C++ source for y+-based layer sizing
        └── Make/                  # OpenFOAM build files
            ├── files
            └── options
```

This repository is organized around a reusable OpenFOAM-based CFD workflow, with the simulation case under the `assets/ahmedBody` folder and supporting utilities under `utilities/` for preprocessing and geometry analysis.

## Requirements

The workflow requires access to:

- OpenFoam 14
- Python 3, with the following libraries installed: `numpy`, `matplotlib`, `scipy`, `vtk`, `pathlib`, `io`
- Optional LaTeX compiler (for PDF only), with packages `inputenc`, `graphicx`, `geometry`, `caption`.

## Running the workflow
Before running the workflow please make sure that OpenFoam in loaded in the envroment and all the supporting utilities have been compiled and are available for use.

The workflow must be executed in case directory:

```bash
cd assets/ahmedBody
```

The complete workflow can be executed through the following commands:

```bash
./Allrun.pre
./Allrun
./makePdf.sh
```

Edit `assets/ahmedBody/system/workflowParams` before preprocessing. It is the
single source of the free-stream speed (`referenceVelocity`), kinematic
viscosity, reference pressure and initial turbulence. `constant/caseSettings`
remains a compatibility include; the inlet, wall-layer utility, viscosity and
force coefficients use the same values. Changing these settings requires a new
case run, not just re-running post-processing.

### MPI and case storage

Use Open MPI with at least two ranks. `./Allrun.pre -c 4 -m S` requests four
ranks and no background refinement. The preflight counts physical cores
visible through CPU affinity and checks the actual MPI allocation using
`--map-by core --bind-to core --nooversubscribe`. For multi-node Slurm jobs
it relies on MPI's scheduler-aware allocation. Other launchers are not tested.
If explicit core binding crashes inside a virtualized environment (e.g. Docker
on macOS), run `export CFD_MPI_BIND_TO=none` before both `Allrun.pre` and
`Allrun`. The default remains `core`; the physical-core check, core mapping
and no-oversubscription policy remain active in either mode. Disabling binding
can affect performance and does not guarantee per-rank CPU affinity.
For Docker on macOS, use a case-sensitive Linux filesystem inside the container,
not the shared macOS directory (`phi` and `Phi` must be distinct). Use a fresh
case copy to avoid overwriting existing results.

### Cluster post-processing without LaTeX

```bash
./makePdf.sh --no-pdf       # generate images and plots only
./makePdf.sh --images-only  # VTK images only
./makePdf.sh --plots-only   # Matplotlib figures; VTK still needed for reading
./makePdf.sh --pdf          # explicitly require LaTeX
```

With no options, PDF compilation is skipped with a warning if `pdflatex`
is missing. Actual image/plot failures return non-zero and their logs remain.
Matplotlib uses Agg and does not invoke LaTeX. VTK rendering still requires
an OpenGL context (for VTK >= 9.4, e.g. EGL or OSMesa on a headless Linux node).
Depending on the cluster setup, `VTK_DEFAULT_OPENGL_WINDOW=vtkEGLRenderWindow`
or `vtkOSOpenGLRenderWindow` can select an installed backend; otherwise use
`--plots-only` or generate the VTK images on a suitable workstation. Check
`log.generateImages`, `log.generatePlots` and `log.pdflatex.*` for errors.

### Wall-layer diagnostics

After parallel meshing, `Allrun.pre` reads the `nSurfaceLayers` boundary cell
field from time zero of the decomposed case. It prints area-weighted coverage
for `body` and `legs` (at least one layer, all requested layers, mean count),
and writes `report/layerCoverage.csv` and `report/images/layerCoverage.png`.
The map uses face values, not point interpolation; Matplotlib draws two views
without a graphics context. Generate the diagnostic before the solve to avoid
losing the mesh-time field. If Python/VTK is unavailable on a compute node,
use `--no-layer-report` or run `python3 pythonScripts/layerCoverage.py --target 5`
from the decomposed case with the actual requested layer count. A diagnostic
failure is reported but does not invalidate an otherwise valid mesh.


## Utilities

### Building the utilities

A utility can be built as follows:

1. Load the OpenFOAM environment variables.
2. Navigate to the utility directory.
3. Clean the build environment:

```bash
wclean
```

4. Build the utility:

```bash
wmake
```

Once the build is complete, the executable can be invoked as a native OpenFOAM utility.

### Utilities created so far

- `getStlDim`: returns STL dimensions along $x$, $y$, $z$ axes and the dimensions of the refinement box. Requires an STL file to process and a target cell size.
- `calculateWallLayers`: estimates the first wall-layer thickness from a target $y^+$ and writes the result to `system/layerParams`.

#### `calculateWallLayers`

`calculateWallLayers` provides an initial estimate for the prism-layer mesh required by
`snappyHexMesh`. It is located in
`utilities/calculateWallLayers/` and writes the generated parameters to
`system/layerParams` relative to the current OpenFOAM case directory.

The utility requires the following parameters:

1. `targetYPlus`: desired dimensionless wall distance.
2. `referenceVelocity`: representative external-flow velocity $U$ in m/s.
3. `kinematicViscosity`: fluid kinematic viscosity $\nu$ in m²/s.
4. `skinFrictionCoefficient`: representative skin-friction coefficient $C_f$.
5. `nSurfaceLayers`: number of prism layers.
6. `expansionRatio`: ratio between successive layer thicknesses. It must be greater than one.

The friction velocity is estimated from the reference velocity and skin-friction
coefficient:

$$
u_{\tau} = U\sqrt{\frac{C_f}{2}}
$$

This is equivalent to the wall-stress definition:

$$
u_{\tau} = \sqrt{\frac{\tau_w}{\rho}}
$$

The distance from the wall to the centre of the first cell is then estimated from:

$$
y = \frac{y^+\nu}{u_{\tau}}
$$

Assuming that the first cell centre is approximately halfway through the first
layer, the required first-layer thickness is:

$$
t_1 \approx 2y = \frac{2y^+\nu}{u_{\tau}}
$$

For $N$ layers and expansion ratio $r$, the estimated total layer thickness is:

$$
T = t_1\frac{r^N-1}{r-1}
$$

Example:

```bash
cd assets/ahmedBody
./Allrun.pre
```

The workflow parameters are provided in the single user-editable file
`assets/ahmedBody/system/workflowParams`. Edit this file before running the
workflow; it contains the background mesh, parallel decomposition, maximum
cell count, and wall-layer inputs. `Allrun.pre` parses the entries and invokes
`calculateWallLayers` automatically. The utility writes a file containing
entries that are included in `system/snappyHexMeshDict`:

```foam
#include "${FOAM_CASE}/system/layerParams"
```

The generated file contains `nSurfaceLayers`, `expansionRatio`,
`firstLayerThickness`, and `totalLayerThickness`.

Before mesh generation, `Allrun.pre` compares the generated total layer
thickness with `addLayersControls/minThickness` in
`system/snappyHexMeshDict`. If the requested total is smaller, preprocessing
stops with an error instead of silently generating a mesh without the requested
wall layers. Resolve the mismatch by increasing the requested layer thickness
or lowering `minThickness`.

`maxCells` is a hard upper limit for the generated mesh. Before meshing, the
workflow estimates the final count from the generated domain volume, refinement
box volume, STL surface area, refinement levels, transition width, and prism
layer count. An adjustable safety multiplier (default 1.10, i.e. 10%) is included, and the workflow rejects
incompatible requests before starting `snappyHexMesh`. The configured
refinement and quality settings are otherwise left unchanged so the available
budget is used as effectively as possible. The final `checkMesh` result is also checked as a safety net. The estimate
adds only the *additional* refinement-box cells; the surface/layer term remains
empirical (`cellEstimateSurfaceFactor`). Full-domain background refinement is
an approximation of the configured refinement zone, and the surface and box
contributions may overlap. The estimate is not a guaranteed upper bound.
The actual mesh count, estimated count and signed relative error are recorded
in `report/cellEstimate.csv` for calibration against several real runs.

Note that the result of this utility is just an initial estimate. The local wall shear stress varies over the Ahmed body, and wherefore one fixed first-layer thickness cannot produce the target $y^+$ everywhere. After running the simulation, it is possible to calculate and inspect the actual wall-distance field with:

```bash
postProcess -func yPlus
```

The mesh should then be adjusted if the resulting $y^+$ distribution is outside
the range required by the selected wall treatment.

### Regression tests (no OpenFOAM execution)

```bash
cd assets/ahmedBody
python3 -m unittest discover -s tests -v
```

The tests exercise shell syntax, simulated MPI failures and CPU affinity,
initial-field preparation, report modes with no LaTeX, cell-estimate arithmetic,
and (with the report dependencies installed) VTK reading and layer coverage on a
synthetic two-processor case plus reference-velocity detection. A real OpenFOAM
14 mesh/solve and cluster job are still required for integration validation.
