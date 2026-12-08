"""Synthetic regression tests for the CFD evidence parser (no OpenFOAM needed)."""
import tempfile
import unittest
from pathlib import Path

from check_cfd_results import evaluate, parse_solver, FIELDS


def fixture(root, residual=0.0001):
    n = 100
    log = []
    for t in range(1, n+1):
        log.append(f'Time = {t}s')
        for f in FIELDS:
            log.append(f'solver: Solving for {f}, Initial residual = {residual}, Final residual = 1e-8, No Iterations 2')
        log.append('GAMG: Solving for p, Initial residual = 1e-9, Final residual = 1e-10, No Iterations 1')
        log.append('time step continuity errors : sum local = 1e-5, global = -1e-6, cumulative = 1e-4')
    (root/'log.foamRun').write_text('\n'.join(log+['End']))
    (root/'log.cfdLatestTime').write_text(str(n))
    (root/'log.cfdScheme').write_text('steadyState\n')
    (root/'log.cfdTolerances').write_text('{\np 1e-3;\nU 1e-3;\n"(k|omega|h)" 1e-3;\n}\n')
    (root/'log.cfdYPlusTarget').write_text('50')
    force = root/'forceCoeffs/0/forceCoeffs.dat'
    force.parent.mkdir(parents=True)
    force.write_text('# Time Cm Cd Cl Cl(f) Cl(r)\n'+'\n'.join(f'{t} -0.5 {0.3 if t<=50 else 0.33} 0.2 0.6 -0.4' for t in range(1,n+1)))
    yplus = root/'yPlus/100/yPlus.dat'
    yplus.parent.mkdir(parents=True)
    yplus.write_text('# Time patch min max average\n100 body 5 200 55\n100 legs 6 170 57\n100 ground 28 4300 946\n')
    return force, yplus


class EvidenceTests(unittest.TestCase):
    def test_targets_and_coefficient_columns(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            fixture(root)
            result = evaluate(root, 200)
            self.assertEqual(result['residual_status'], 'RESIDUAL_TARGETS_MET')
            self.assertTrue(result['sustained_50_iterations'])
            self.assertAlmostEqual(result['coefficients']['Cd']['abs_drift_pct_of_previous_mean'], 10)
            self.assertEqual(result['coefficients']['Cm']['last'], -0.5)
            self.assertEqual(result['experimental_validation'], 'NOT_TESTED')
            self.assertEqual(result['yplus']['ground']['mean'], 946)

    def test_first_pressure_residual_not_second(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            fixture(root, 0.01)
            result = evaluate(root, 200)
            self.assertEqual(result['residuals']['p']['initial_last'], 0.01)
            self.assertEqual(result['residual_status'], 'RESIDUAL_TARGETS_NOT_MET')

    def test_missing_force_sample_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            force, _ = fixture(root)
            force.write_text('\n'.join(force.read_text().splitlines()[:-1]))
            with self.assertRaisesRegex(ValueError, 'Coefficient history'):
                evaluate(root, 200)

    def test_nonfinite_residual_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            fixture(root)
            text = (root/'log.foamRun').read_text().replace('Initial residual = 0.0001', 'Initial residual = nan', 1)
            with self.assertRaisesRegex(ValueError, 'Non-finite'):
                parse_solver(text)

    def test_missing_yplus_patch_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            _, yplus = fixture(root)
            yplus.write_text('\n'.join(yplus.read_text().splitlines()[:-1]))
            with self.assertRaisesRegex(ValueError, 'Missing final wall'):
                evaluate(root, 200)

    def test_stale_reconstructed_fields_fail(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            fixture(root)
            (root/'log.cfdLatestTime').write_text('99')
            with self.assertRaisesRegex(ValueError, 'Final reconstructed fields'):
                evaluate(root, 200)

    def test_missing_solver_iteration_fails(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            fixture(root)
            text = (root/'log.foamRun').read_text()
            text = text[:text.index('Time = 99s')] + text[text.index('Time = 100s'):]
            with self.assertRaisesRegex(ValueError, 'Missing solver iterations'):
                parse_solver(text)
