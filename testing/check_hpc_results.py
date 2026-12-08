#!/usr/bin/env python3
"""Validate complete fixed-workload trials and report preliminary strong scaling."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite_positive(value):
    result = float(value)
    require(math.isfinite(result) and result > 0, f"Invalid positive value: {value}")
    return result


def read_solver(path, ranks, iterations):
    text = path.read_text()
    count = re.findall(r"^nProcs\s*:\s*(\d+)\s*$", text, re.M)
    require(count == [str(ranks)], f"{path.name}: unexpected MPI rank count {count}")
    times = re.findall(r"^Time =\s*(\d+(?:\.\d+)?)\s*s?\s*$", text, re.M)
    require([float(t) for t in times] == list(range(1, iterations + 1)),
            f"{path.name}: iteration history incomplete or unequal")
    require(re.search(r"^End\s*$", text, re.M), f"{path.name}: missing End")
    require(not re.search(r"FOAM FATAL|^\s*Floating point exception|^\s*Segmentation fault", text, re.I | re.M),
            f"{path.name}: solver failure")
    clocks = re.findall(r"ExecutionTime\s*=\s*([\d.eE+-]+)\s*s\s*ClockTime\s*=\s*([\d.eE+-]+)\s*s", text)
    require(len(clocks) == iterations, f"{path.name}: incomplete timing history")
    execution, clock = map(finite_positive, clocks[-1])
    return execution, clock


def read_forces(path, iterations):
    lines = path.read_text().splitlines()
    headers = [line.lstrip("# ").split() for line in lines if line.startswith("# Time")]
    require(len(headers) == 1, f"{path.name}: expected one force header")
    header = headers[0]
    indices = [header.index(name) for name in ("Time", "Cd", "Cl", "Cm")]
    rows = []
    for line in lines:
        if line.strip() and not line.startswith("#"):
            vals = [float(line.split()[i]) for i in indices]
            require(all(map(math.isfinite, vals)), f"{path.name}: nonfinite coefficient")
            rows.append(vals)
    times = [r[0] for r in rows]
    require(times in [list(range(iterations + 1)), list(range(1, iterations + 1))],
            f"{path.name}: incomplete force history")
    return dict(zip(("Cd", "Cl", "Cm"), rows[-1][1:]))


def evaluate(root):
    plan = dict(line.split("\t", 1) for line in (root / "plan.tsv").read_text().splitlines())
    iterations, repeats, cells, available, requested = (int(plan[k]) for k in
        ("iterations", "repeats", "cells", "available_cpus", "requested_max_ranks"))
    require(iterations in (50, 100, 200) and repeats in (2, 3) and cells > 0,
            "Invalid benchmark plan")
    require(available >= 2 and requested in (2, 4), "Invalid CPU allocation")
    ranks = list(map(int, plan["ranks"].split()))
    expected_ranks = [1, 2, 4] if min(available, requested) >= 4 else [1, 2]
    require(ranks == expected_ranks, "Rank plan inconsistent with available CPUs")
    reference = (root / "baseline.sha256").read_bytes()
    require(bool(reference.strip()), "Missing baseline manifest")
    expected = {(r, p) for r in range(1, repeats + 1) for p in ranks}
    seen, trials = set(), []
    with (root / "trials.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rep, p = int(row["repeat"]), int(row["ranks"])
            require((rep, p) in expected - seen, "Unexpected or duplicate trial")
            seen.add((rep, p))
            trial = f"r{rep}-p{p}"
            require((root / f"{trial}.sha256").read_bytes() == reference,
                    f"{trial}: starting state differs")
            wall = finite_positive(row["wall_seconds"])
            rss = finite_positive(row["peak_sampled_rss_kib"])
            samples = int(row["rss_samples"])
            require(samples > 0, f"{trial}: no RSS samples")
            execution, clock = read_solver(root / f"{trial}-solver.log", p, iterations)
            # External wall time should encompass the solver's rounded clock.
            require(wall + 2 >= clock, f"{trial}: inconsistent timing evidence")
            forces = read_forces(root / f"{trial}-forceCoeffs.dat", iterations)
            trials.append(dict(repeat=rep, ranks=p, cells=cells, iterations=iterations,
                               wall_seconds=wall, foam_execution_seconds=execution,
                               foam_clock_seconds=clock, sampled_peak_summed_rss_mib=rss / 1024,
                               rss_samples=samples, rank_hours=p * wall / 3600,
                               **forces))
    require(seen == expected, f"Missing trials: {sorted(expected - seen)}")
    t1 = statistics.median(t["wall_seconds"] for t in trials if t["ranks"] == 1)
    summary = []
    for p in ranks:
        group = [t for t in trials if t["ranks"] == p]
        times = [t["wall_seconds"] for t in group]
        median = statistics.median(times)
        sd = statistics.pstdev(times)
        speedup = t1 / median
        summary.append(dict(ranks=p, repeats=repeats, cells=cells, iterations=iterations,
                            median_wall_seconds=median, min_wall_seconds=min(times),
                            max_wall_seconds=max(times), population_sd_seconds=sd,
                            cv_pct=100 * sd / statistics.mean(times), speedup=speedup,
                            efficiency_pct=100 * speedup / p, median_rank_hours=p * median / 3600,
                            median_sampled_peak_summed_rss_mib=statistics.median(
                                t["sampled_peak_summed_rss_mib"] for t in group)))
    return dict(iterations=iterations, repeats=repeats, cells=cells, ranks=ranks,
                available_cpus=available, requested_max_ranks=requested,
                baseline_manifest_sha256=hashlib.sha256(reference).hexdigest(),
                trials=trials, summary=summary)


def write_outputs(root, result):
    for name, rows in (("hpc-trials.csv", result["trials"]), ("hpc-scaling.csv", result["summary"])):
        with (root / name).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    (root / "hpc-metrics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    lines = ["# HPC strong scaling — preliminary GitHub runner benchmark", "",
             f"Technical benchmark: PASS; cells: {result['cells']:,}; "
             f"fixed iterations: {result['iterations']}; repetitions: {result['repeats']}.", "",
             "| MPI ranks | Median wall (s) | Min–max (s) | CV (%) | Speedup | Efficiency (%) | Rank-hours | Sampled peak summed RSS (MiB), median |",
             "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for s in result["summary"]:
        lines.append(f"| {s['ranks']} | {s['median_wall_seconds']:.2f} | {s['min_wall_seconds']:.2f}–{s['max_wall_seconds']:.2f} | "
                     f"{s['cv_pct']:.2f} | {s['speedup']:.3f} | {s['efficiency_pct']:.2f} | "
                     f"{s['median_rank_hours']:.4f} | {s['median_sampled_peak_summed_rss_mib']:.1f} |")
    if result["requested_max_ranks"] == 4 and 4 not in result["ranks"]:
        lines += ["", "Four ranks NOT_TESTED: fewer than four usable core-based MPI slots (affinity and CPU quota limited)."]
    lines += ["", "All trials use the same reconstructed mesh and common initial fields, on one runner, sequentially.",
              "Only the number of ranks and decomposition differ. Residual early stopping is disabled for fixed outer iterations.",
              "Solver wall time includes launch and original function objects, not meshing, initialization, decomposition or reconstruction.",
              "Linear solver iteration counts may differ by decomposition; no physical equivalence or convergence is claimed.",
              "Rank-hours are allocated rank count multiplied by elapsed hours, not measured CPU usage.",
              "RSS is sampled summed process RSS, not unique memory or exact peak; shared pages may be counted multiple times.",
              "No minimum speedup is required. Virtualized runner performance is preliminary, not a controlled HPC cluster benchmark."]
    (root / "hpc-summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    try:
        directory = Path(sys.argv[1])
        write_outputs(directory, evaluate(directory))
        print("PASS: complete benchmark evidence; no performance threshold imposed")
    except (ValueError, OSError, KeyError, IndexError) as exc:
        sys.exit(f"FAIL: {exc}")
