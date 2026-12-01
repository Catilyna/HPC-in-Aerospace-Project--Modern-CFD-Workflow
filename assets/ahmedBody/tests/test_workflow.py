"""Tests without an OpenFOAM or MPI installation. Run with python3 -m unittest discover -s tests."""
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

CASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CASE / 'pythonScripts'))
import checkCores


def shell(script, cwd, env=None):
    return subprocess.run(['sh', '-c', script], cwd=cwd, env=env,
                          capture_output=True, text=True)


class WorkflowTests(unittest.TestCase):
    def test_shell_syntax(self):
        for name in ('Allrun.pre', 'Allrun', 'Allclean', 'makePdf.sh', 'workflowCommon.sh'):
            with self.subTest(name=name):
                self.assertEqual(shell(f'sh -n {name}', CASE).returncode, 0)

    def test_core_topology_with_smt_and_affinity(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for cpu in range(8):
                topo = root / f'cpu{cpu}/topology'
                topo.mkdir(parents=True)
                (topo / 'thread_siblings_list').write_text(f'{cpu % 4},{cpu % 4 + 4}')
            self.assertEqual(checkCores.physical_cores(root, set(range(8))), 4)
            self.assertEqual(checkCores.physical_cores(root, {0, 4, 5}), 2)
            self.assertIsNone(checkCores.physical_cores(root, {9}))

    def test_mpi_launch_failure_is_propagated(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            shutil.copy(CASE / 'workflowCommon.sh', root)
            (root / 'pythonScripts').mkdir()
            (root / 'pythonScripts/checkCores.py').write_text('pass\n')
            fake = root / 'mpirun'
            fake.write_text('#!/bin/sh\nprintf "%s\\n" "$*"\nexit 17\n')
            fake.chmod(0o755)
            env = dict(os.environ, PATH=f'{root}:{os.environ["PATH"]}', CFD_MPI_BIND_TO="core")
            result = shell('. ./workflowCommon.sh; wf_check_cores 4', root, env)
            self.assertEqual(result.returncode, 17)
            self.assertIn('--map-by core --bind-to core --nooversubscribe -np 4 true',
                          (root / 'log.mpiPreflight').read_text())
            self.assertNotEqual(shell('. ./workflowCommon.sh; wf_check_cores 1', root, env).returncode, 0)
            env['CFD_MPI_BIND_TO'] = 'none'
            result = shell('. ./workflowCommon.sh; wf_check_cores 4', root, env)
            self.assertEqual(result.returncode, 17)
            self.assertIn('--map-by core --bind-to none --nooversubscribe -np 4 true',
                          (root / 'log.mpiPreflight').read_text())
            result = shell('. ./workflowCommon.sh; nCores=4; wf_parallel log.solver foamRun', root, env)
            self.assertEqual(result.returncode, 17)
            self.assertIn('--map-by core --bind-to none --nooversubscribe -np 4 foamRun -parallel',
                          (root / 'log.solver').read_text())
            env['CFD_MPI_BIND_TO'] = 'invalid'
            self.assertNotEqual(shell('. ./workflowCommon.sh; wf_check_cores 4', root, env).returncode, 0)

    def test_initial_fields_not_stale_phi(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            shutil.copy(CASE / 'workflowCommon.sh', root)
            shutil.copytree(CASE / '0.orig', root / '0.orig')
            result = shell('. ./workflowCommon.sh; wf_prepare_initial', root)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual({p.name for p in (root / '0').iterdir()}, {'U', 'p', 'k', 'omega', 'nut'})
            self.assertNotEqual(shell('. ./workflowCommon.sh; wf_prepare_initial', root).returncode, 0)

    def test_report_modes_and_error(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for name in ('makePdf.sh', 'workflowCommon.sh'):
                shutil.copy(CASE / name, root)
            bin_dir = root / 'bin'
            bin_dir.mkdir()
            for command in ('mkdir', 'touch', 'tail'):
                (bin_dir / command).symlink_to(shutil.which(command))
            fake = bin_dir / 'python3'
            fake.write_text('#!/bin/sh\nprintf "%s\\n" "$*" >> called\nexit "${PY_FAIL:-0}"\n')
            fake.chmod(0o755)
            env = dict(os.environ, PATH=str(bin_dir))  # deliberately no pdflatex
            for options, expected in (('', ['generateImages.py', 'generatePlots.py']),
                                      ('--no-pdf', ['generateImages.py', 'generatePlots.py']),
                                      ('--images-only', ['generateImages.py']),
                                      ('--plots-only', ['generatePlots.py'])):
                (root / 'called').write_text('')
                result = subprocess.run(['/bin/sh', './makePdf.sh', *options.split()], cwd=root, env=env,
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual([Path(s).name for s in (root / 'called').read_text().splitlines()], expected)
            result = subprocess.run(['/bin/sh', './makePdf.sh', '--pdf'], cwd=root, env=env, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            result = subprocess.run(['/bin/sh', './makePdf.sh', '--no-pdf'], cwd=root,
                                    env=dict(env, PY_FAIL='2'), capture_output=True)
            self.assertNotEqual(result.returncode, 0)

    def test_cell_estimate_no_double_count(self):
        # Execute the actual shell function, substituting only its input dictionary reader.
        text = (CASE / 'Allrun.pre').read_text()
        functions = text[text.index('checkPositiveInteger ()'):text.index('checkLayerThickness ()')]
        stub = '''wf_info() { :; }; wf_error() { echo "$*" >&2; }
readKeyword() { case "$1" in
 nCells) echo '(10 10 10)';; domainVolume) echo 1000;; refinementBoxVolume) echo 100;;
 surfaceArea) echo 1;; surfaceRefinementLevel) echo 0;; regionRefinementLevel) echo "$level";;
 nCellsBetweenLevels) echo 1;; nSurfaceLayers) echo 0;; cellEstimateSurfaceFactor) echo 0;;
 cellEstimateMargin) echo 1;; esac; }
workflowDict=unused; nRefine=0; maxCells=100000; nCores=2
'''
        for level, estimate in ((0, 1000), (1, 1700), (2, 7300)):
            result = shell(stub + functions + f'\nlevel={level}; checkCellBudget && echo "$_estimate"', CASE)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(int(result.stdout), estimate)


@unittest.skipUnless(all(importlib.util.find_spec(m) for m in ('vtk', 'numpy', 'matplotlib', 'scipy')),
                     'Optional report dependencies not installed')
class DiagnosticTests(unittest.TestCase):
    def test_area_weights(self):
        import numpy as np
        import layerCoverage as layer
        result = layer.statistics(np.array([1., 3., 6.]), np.array([0, 2, 5]), 5)
        np.testing.assert_allclose(result, (10, 90, 60, 3.6))

    def test_two_processor_case_and_png(self):
        import layerCoverage as layer
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            case = Path(d)
            def write(path, cls, obj, content):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(f'FoamFile\n{{ version 2.0; format ascii; class {cls}; object {obj}; }}\n{content}\n')
            write(case/'system/controlDict', 'dictionary', 'controlDict',
                  'application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;')
            for i in range(2):
                processor = case / f'processor{i}'
                m = processor / 'constant/polyMesh'
                points = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
                write(m/'points','vectorField','points','8\n(\n'+'\n'.join(f'({x+i*2} {y} {z})' for x,y,z in points)+'\n)')
                write(m/'faces','faceList','faces','6\n(4(0 3 2 1) 4(4 5 6 7) 4(0 1 5 4) 4(1 2 6 5) 4(2 3 7 6) 4(3 0 4 7))')
                write(m/'owner','labelList','owner','6(0 0 0 0 0 0)')
                write(m/'neighbour','labelList','neighbour','0()')
                write(m/'boundary','polyBoundaryMesh','boundary','3(body {type wall; nFaces 2; startFace 0;} legs {type wall; nFaces 1; startFace 2;} rest {type patch; nFaces 3; startFace 3;})')
                write(processor/'0/nSurfaceLayers','volScalarField','nSurfaceLayers',
                      f'dimensions [0 0 0 0 0 0 0]; internalField uniform 0; boundaryField {{ body {{type fixedValue; value nonuniform List<scalar> 2(0 {5 if i==0 else 3});}} legs {{type fixedValue; value uniform 5;}} rest {{type fixedValue; value uniform 0;}} }}')
            patches = layer.read_patches(case)
            np.testing.assert_allclose(layer.statistics(*patches['body'][1:], 5), (4, 50, 25, 2))
            np.testing.assert_allclose(layer.statistics(*patches['legs'][1:], 5), (2, 100, 100, 5))
            layer.render(patches, 5, case/'coverage.png')
            self.assertTrue((case/'coverage.png').stat().st_size > 10000)

    def test_reference_velocity_from_shared_dictionary(self):
        import generatePlots as plots
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for folder in ('0.orig', 'constant', 'system'):
                (root / folder).mkdir()
            for rel in ('0.orig/U.orig', 'constant/caseSettings', 'system/workflowParams'):
                shutil.copy(CASE / rel, root / rel)
            settings = root / 'system/workflowParams'
            settings.write_text(settings.read_text().replace('referenceVelocity         30;', 'referenceVelocity         42;'))
            original = plots.CASE_DIR
            try:
                plots.CASE_DIR = root
                self.assertEqual(plots.detect_u_inf(), 42)
            finally:
                plots.CASE_DIR = original


if __name__ == '__main__':
    unittest.main()
