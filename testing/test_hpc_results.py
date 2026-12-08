"""Synthetic tests for the benchmark evidence parser (no OpenFOAM required)."""
import tempfile
from pathlib import Path
import unittest
from check_hpc_results import evaluate, write_outputs


class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.put("plan.tsv", "iterations\t50\nrepeats\t2\nrequested_max_ranks\t4\navailable_cpus\t2\ncells\t814185\nranks\t1 2\n")
        self.put("baseline.sha256", "same mesh and fields\n")
        trials = "repeat\tranks\twall_seconds\tpeak_sampled_rss_kib\trss_samples\n"
        for repeat in (1, 2):
            for ranks in (1, 2):
                trial = f"r{repeat}-p{ranks}"
                wall = (100 if ranks == 1 else 60) + (repeat - 1) * (10 if ranks == 1 else 0)
                trials += f"{repeat}\t{ranks}\t{wall}\t102400\t20\n"
                self.put(f"{trial}.sha256", "same mesh and fields\n")
                self.put(f"{trial}-solver.log", f"nProcs : {ranks}\nsigFpe : Enabling floating point exception trapping (FOAM_SIGFPE).\n" + "".join(
                    f"Time = {i}s\nExecutionTime = {i} s ClockTime = {i} s\n" for i in range(1, 51)) + "End\n")
                self.put(f"{trial}-forceCoeffs.dat", "# Time Cm Cd Cl Cl(f) Cl(r)\n" + "".join(
                    f"{i} -0.5 0.3 0.2 0 0\n" for i in range(51)))
        self.put("trials.tsv", trials)

    def put(self, name, data):
        (self.root / name).write_text(data)

    def test_scaling_and_outputs(self):
        result = evaluate(self.root)
        self.assertEqual(len(result["trials"]), 4)
        self.assertAlmostEqual(result["summary"][1]["speedup"], 105 / 60)
        self.assertAlmostEqual(result["summary"][1]["efficiency_pct"], 87.5)
        self.assertAlmostEqual(result["summary"][1]["median_rank_hours"], 120 / 3600)
        write_outputs(self.root, result)
        self.assertIn("Four ranks NOT_TESTED", (self.root / "hpc-summary.md").read_text())
        self.assertTrue((self.root / "hpc-scaling.csv").is_file())

    def test_missing_trial(self):
        path = self.root / "trials.tsv"
        path.write_text("\n".join(path.read_text().splitlines()[:-1]) + "\n")
        with self.assertRaisesRegex(ValueError, "Missing trials"):
            evaluate(self.root)

    def test_wrong_rank_count(self):
        path = self.root / "r1-p2-solver.log"
        path.write_text(path.read_text().replace("nProcs : 2", "nProcs : 1"))
        with self.assertRaisesRegex(ValueError, "MPI rank count"):
            evaluate(self.root)

    def test_early_stop(self):
        path = self.root / "r1-p1-solver.log"
        path.write_text(path.read_text().replace("Time = 50s\n", ""))
        with self.assertRaisesRegex(ValueError, "iteration history"):
            evaluate(self.root)

    def test_changed_initial_state(self):
        self.put("r2-p2.sha256", "changed\n")
        with self.assertRaisesRegex(ValueError, "starting state differs"):
            evaluate(self.root)

    def test_nonfinite_force(self):
        path = self.root / "r1-p1-forceCoeffs.dat"
        path.write_text(path.read_text().replace("0.3", "nan"))
        with self.assertRaisesRegex(ValueError, "nonfinite coefficient"):
            evaluate(self.root)

    def test_invalid_time(self):
        path = self.root / "trials.tsv"
        path.write_text(path.read_text().replace("\t100\t", "\t0\t"))
        with self.assertRaisesRegex(ValueError, "Invalid positive value"):
            evaluate(self.root)

    def test_missing_memory_samples(self):
        path = self.root / "trials.tsv"
        path.write_text(path.read_text().replace("\t20\n", "\t0\n"))
        with self.assertRaisesRegex(ValueError, "no RSS samples"):
            evaluate(self.root)


if __name__ == "__main__":
    unittest.main()
