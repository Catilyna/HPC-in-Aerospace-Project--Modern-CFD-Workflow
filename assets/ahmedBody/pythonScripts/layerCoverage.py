"""Area-weighted wall-layer diagnostics from snappyHexMesh's nSurfaceLayers.

Read the decomposed case at time zero before the solve. No OpenGL or LaTeX
is needed: VTK reads the mesh, Matplotlib Agg draws the actual surface.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

FIELD = 'nSurfaceLayers'
PATCHES = ('body', 'legs')


def patch_blocks(block):
    """Yield named leaf datasets from a VTK multiblock."""
    if isinstance(block, vtk.vtkMultiBlockDataSet):
        for i in range(block.GetNumberOfBlocks()):
            child = block.GetBlock(i)
            if child is None:
                continue
            if isinstance(child, vtk.vtkMultiBlockDataSet):
                yield from patch_blocks(child)
            else:
                meta = block.GetMetaData(i)
                yield meta.Get(vtk.vtkCompositeDataSet.NAME()), child


def triangulate(poly):
    """Return triangle vertices, area and original per-face layer count."""
    if not isinstance(poly, vtk.vtkPolyData):
        raise ValueError('Expected boundary polydata')
    f = vtk.vtkTriangleFilter()
    f.SetInputData(poly)
    f.PassVertsOff()
    f.PassLinesOff()
    f.Update()
    tri = f.GetOutput()
    data = tri.GetCellData().GetArray(FIELD)
    if data is None:
        raise ValueError(f'Missing boundary cell data {FIELD}; do not substitute interpolated point data')
    cells = vtk_to_numpy(tri.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    vertices = vtk_to_numpy(tri.GetPoints().GetData())[cells].astype(float)
    areas = np.linalg.norm(np.cross(vertices[:, 1] - vertices[:, 0],
                                    vertices[:, 2] - vertices[:, 0]), axis=1) / 2
    counts = vtk_to_numpy(data).astype(float)
    if len(areas) != len(counts) or not np.isfinite(counts).all() or not np.isfinite(areas).all():
        raise ValueError('Invalid geometry or layer array')
    if not np.allclose(counts, np.rint(counts)) or (counts < 0).any():
        raise ValueError('Layer field must contain non-negative integers')
    return vertices, areas, np.rint(counts).astype(int)


def statistics(areas, counts, target):
    total = float(areas.sum())
    if total <= 0 or target <= 0 or (counts > target).any():
        raise ValueError('Invalid surface area, layer target or actual layer count')
    return (total, 100 * areas[counts > 0].sum() / total,
            100 * areas[counts == target].sum() / total,
            np.dot(areas, counts) / total)


def read_patches(case):
    marker = case / 'case.foam'
    marker.touch()
    reader = vtk.vtkPOpenFOAMReader()
    reader.SetFileName(str(marker))
    reader.SetCaseType(0)  # decomposed; do not read stale background mesh in root
    reader.SkipZeroTimeOff()
    reader.CreateCellToPointOff()
    reader.UpdateInformation()
    times = reader.GetTimeValues()
    if times is None or not any(abs(times.GetValue(i)) < 1e-12 for i in range(times.GetNumberOfTuples())):
        raise RuntimeError('No time zero found in decomposed case')
    reader.DisableAllCellArrays()
    reader.SetCellArrayStatus(FIELD, 1)
    reader.DisableAllPatchArrays()
    for i in range(reader.GetNumberOfPatchArrays()):
        name = reader.GetPatchArrayName(i)
        if name.rsplit('/', 1)[-1] in PATCHES:
            reader.SetPatchArrayStatus(name, 1)
    reader.UpdateTimeStep(0.0)
    found = {name: [] for name in PATCHES}
    for name, block in patch_blocks(reader.GetOutput()):
        key = (name or '').rsplit('/', 1)[-1]
        if key in found and block.GetNumberOfCells() > 0:
            found[key].append(triangulate(block))
    result = {}
    for name, pieces in found.items():
        if not pieces:
            raise RuntimeError(f'No faces with {FIELD} found for {name}; check snappyHexMesh log and layerFields output')
        result[name] = tuple(np.concatenate([piece[i] for piece in pieces]) for i in range(3))
    return result


def render(patches, target, output):
    vertices = np.concatenate([p[0] for p in patches.values()])
    counts = np.concatenate([p[2] for p in patches.values()])
    cmap = plt.get_cmap('RdYlGn', target + 1)
    norm = BoundaryNorm(np.arange(-0.5, target + 1.5), cmap.N)
    fig = plt.figure(figsize=(12, 6), layout='constrained')
    low = vertices.min(axis=(0, 1)); high = vertices.max(axis=(0, 1))
    for i, azimuth in enumerate((-55, 125), 1):
        ax = fig.add_subplot(1, 2, i, projection='3d')
        ax.add_collection3d(Poly3DCollection(vertices, facecolors=cmap(norm(counts)), edgecolors='none'))
        ax.set_xlim(low[0], high[0]); ax.set_ylim(low[1], high[1]); ax.set_zlim(low[2], high[2])
        ax.set_box_aspect(np.maximum(high - low, 1e-6))
        ax.view_init(elev=25, azim=azimuth)
        ax.set_axis_off()
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=fig.axes,
                 ticks=np.arange(target + 1), shrink=0.65, label='Actual wall layers')
    fig.suptitle('Ahmed body — wall-layer coverage (two views)')
    fig.savefig(output, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--target', type=int, required=True)
    args = parser.parse_args()
    patches = read_patches(args.case.resolve())
    report = args.case / 'report'
    images = report / 'images'
    images.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, (_, areas, counts) in patches.items():
        rows.append((name, *statistics(areas, counts, args.target)))
    areas = np.concatenate([p[1] for p in patches.values()])
    counts = np.concatenate([p[2] for p in patches.values()])
    rows.append(('total', *statistics(areas, counts, args.target)))
    render(patches, args.target, images / 'layerCoverage.png')
    with (report / 'layerCoverage.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['patch', 'area_m2', 'coverage_any_percent', 'coverage_full_percent', 'mean_layers'])
        for name, *values in rows:
            writer.writerow([name, *(f'{x:.6g}' for x in values)])


if __name__ == '__main__':
    main()
