"""Independent regression tests for the post-processing code on main."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'assets/ahmedBody/pythonScripts'))
import generateImages as images
import generatePlots as plots


class PostProcessingTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)

    def test_numeric_time_order(self):
        for name in ('10', '2', '1.5', 'not_a_time'):
            (self.path / name).mkdir()
        (self.path / '99').write_text('not a directory')
        self.assertEqual([t for t, _ in plots.time_dirs(self.path)], [1.5, 2, 10])
        self.assertEqual(plots.latest_time_dir(self.path).name, '10')
        self.assertEqual(images.get_latest_time_dir(self.path).name, '10')

    def test_empty_time_directory(self):
        self.assertIsNone(plots.latest_time_dir(self.path))
        self.assertIsNone(images.get_latest_time_dir(self.path))

    def test_force_history_pressure_plus_viscous(self):
        file = self.path / 'forces.dat'
        file.write_text('# Time forces moments\n0 ((10 2 3) (2 0 0)) ((0 0 0) (0 0 0))\n1 ((-3e0 0 0) (5e-1 0 0)) ((0 0 0) (0 0 0))\n')
        np.testing.assert_allclose(plots.read_force_history(file), [[0, 12, 2], [1, -2.5, 0.5]])

    def test_empty_force_history_rejected(self):
        file = self.path / 'forces.dat'
        file.write_text('# empty\n')
        with self.assertRaises(ValueError):
            plots.read_force_history(file)

    def test_velocity_from_included_dictionary(self):
        (self.path / '0.orig').mkdir()
        (self.path / 'constant').mkdir()
        (self.path / 'constant/caseSettings').write_text('flowVelocity 40;\n')
        (self.path / '0.orig/U.orig').write_text('#include "${FOAM_CASE}/constant/caseSettings"\ninternalField uniform ($flowVelocity 0 0);\n')
        with patch.object(plots, 'CASE_DIR', self.path):
            self.assertAlmostEqual(plots.detect_u_inf(), 40)

    def test_linear_field_gradient(self):
        x = np.array([0., 1., 0.])
        y = np.array([0., 0., 1.])
        tri = np.array([[0, 1, 2]])
        f = 2*x - 3*y + 7
        gx, gy, area = plots.tri_gradient(x, y, tri, f)
        np.testing.assert_allclose(gx, [2])
        np.testing.assert_allclose(gy, [-3])
        np.testing.assert_allclose(area, [0.5])

    def test_probe_parser(self):
        file = self.path / 'U'
        file.write_text('# Probe 0 (1 2 3)\n# Time\n0 (4 5 6)\n1 (7 8 9)\n')
        positions, data = plots.read_probes(file)
        self.assertEqual(positions, [(1., 2., 3.)])
        np.testing.assert_allclose(data, [[0, 4, 5, 6], [1, 7, 8, 9]])

    def test_vtk_cell_to_point_and_velocity_magnitude(self):
        points = vtk.vtkPoints()
        for point in [(0, 0, 0), (1, 0, 0), (0, 0, 1)]:
            points.InsertNextPoint(*point)
        cells = vtk.vtkCellArray()
        cells.InsertNextCell(3)
        for index in range(3):
            cells.InsertCellPoint(index)
        poly = vtk.vtkPolyData()
        poly.SetPoints(points)
        poly.SetPolys(cells)
        array = numpy_to_vtk(np.array([[3., 4., 0.]]), deep=True)
        array.SetName('U')
        poly.GetCellData().AddArray(array)
        file = self.path / 'plane.vtk'
        writer = vtk.vtkPolyDataWriter()
        writer.SetFileName(str(file))
        writer.SetInputData(poly)
        self.assertEqual(writer.Write(), 1)
        result = images.load_surface(file)
        np.testing.assert_allclose(vtk_to_numpy(result.GetPointData().GetArray('U_Magnitude')), [5, 5, 5])
        self.assertEqual(images.pick_velocity(result), 'U')
        surface = plots.read_surface(file)
        self.assertEqual(surface.normal_axis, 1)
        self.assertEqual(len(surface.tri), 1)


if __name__ == '__main__':
    unittest.main()
