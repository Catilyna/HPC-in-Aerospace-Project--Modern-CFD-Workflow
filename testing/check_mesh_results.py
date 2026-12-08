#!/usr/bin/env python3
"""Evaluate real OpenFOAM logs and compare S/M/L without inventing missing metrics."""
import argparse
import csv
import json
import math
import os
import re
from pathlib import Path

NUM = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
SIZES = ("S", "M", "L")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(text, pattern, cast=float):
    matches = re.findall(pattern, text, re.M)
    require(bool(matches), f"Missing metric: {pattern}")
    value = cast(matches[-1])
    require(math.isfinite(value), f"Non-finite metric: {pattern}")
    return value


def read(root, name):
    return (root / name).read_text(errors="replace")


def summary(text):
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as out:
            out.write(text + "\n")


def evaluate(size, root, result):
    config = dict(line.split("=", 1) for line in read(root, "log.meshConfig").splitlines())
    require(config["size"] == size, "Wrong mesh size in evidence")
    budget = int(config["maxCells"])
    layers = int(config["nSurfaceLayers"])
    ranks = int(config["mpiRanks"])
    require(budget > 0 and layers > 0 and ranks == 2, "Invalid test configuration")
    result.update(budget=budget, requested_layers=layers, mpi_ranks=ranks,
                  background_mesh_size=float(config["backgroundMeshSize"]))
    workflow = read(root, "log.meshWorkflow")
    rc = int(read(root, "log.meshExitCode").strip())
    if rc != 0:
        # Accept only the explicit budget guard in Allrun.pre, before meshing.
        match = re.search(r"maxCells \((\d+)\) is incompatible with the estimated final mesh\s*\n"
                          r"Estimated final cell count before snappyHexMesh: (\d+)", workflow)
        require(rc == 1 and match is not None, f"Unexpected Allrun.pre failure ({rc})")
        estimate = int(match[2])
        result["estimated_cells"] = estimate
        require(int(match[1]) == budget and estimate > budget, "Inconsistent budget rejection")
        require(not any((root / name).exists() for name in
                        ("log.blockMesh", "log.decomposePar", "log.snappyHexMesh", "log.ciCheckMesh")),
                "Budget rejection did not occur before meshing")
        require(size != "S", "Baseline S mesh unexpectedly rejected")
        result.update(status="BUDGET_REJECTED", detail="Preflight guard passed; mesh not generated")
        return
    match = re.search(r"Cell budget: max (\d+), estimated final count (\d+)", workflow)
    require(match is not None, "Missing preflight cell estimate")
    estimate = int(match[2])
    require(int(match[1]) == budget and 0 < estimate <= budget, "Invalid preflight estimate")
    result["estimated_cells"] = estimate
    require(int(read(root, "log.checkExitCode").strip()) == 0, "Independent checkMesh failed")
    check = read(root, "log.ciCheckMesh")
    require(re.search(r"^\s*Mesh OK\.?\s*$", check, re.M) is not None, "Mesh OK not found")
    require(not re.search(r"Failed [1-9]\d* mesh checks", check), "Mesh checks failed")
    actual = number(check, r"^\s*cells:\s*(\d+)\s*$", int)
    result["actual_cells"] = actual
    require(0 < actual <= budget, "Final cell budget exceeded or empty mesh")
    result["estimate_error_pct"] = round(100 * (estimate - actual) / actual, 4)
    result["max_aspect_ratio"] = number(check, rf"Max aspect ratio\s*=\s*({NUM})")
    result["max_non_orthogonality_deg"] = number(check, rf"Mesh non-orthogonality Max:\s*({NUM})")
    result["mean_non_orthogonality_deg"] = number(check, rf"Mesh non-orthogonality Max:.*?average:\s*({NUM})")
    result["max_skewness"] = number(check, rf"Max skewness\s*=\s*({NUM})")
    result["min_volume_m3"] = number(check, rf"Min volume\s*=\s*({NUM})")
    result["regions"] = number(check, r"Number of regions:\s*(\d+)", int)
    require(result["min_volume_m3"] > 0 and result["regions"] == 1,
            "Non-positive volume or disconnected mesh")
    snappy = read(root, "log.snappyHexMesh")
    require("Finished meshing without any errors" in snappy, "snappyHexMesh did not finish cleanly")
    illegal = number(snappy, r"Detected (\d+) illegal faces", int)
    require(illegal == 0, "Final layer extrusion has illegal faces")
    result["final_layer_illegal_faces"] = illegal
    result["snappy_seconds"] = number(snappy, rf"Finished meshing in\s*=\s*({NUM})\s*s")
    result["extruded_face_pct"] = number(snappy, rf"Extruding \d+ out of \d+ faces \(({NUM})%\)")
    result["added_layer_cell_pct"] = number(snappy, rf"Added \d+ out of \d+ cells \(({NUM})%\)")
    for patch in ("body", "legs"):
        rows = re.findall(rf"^\s*{patch}\s+(\d+)\s+({NUM})\s+({NUM})\s+({NUM})\s*$", snappy, re.M)
        require(bool(rows), f"Missing final layer table for {patch}")
        faces, mean, thickness, fraction = rows[-1]
        result.update({f"{patch}_faces": int(faces), f"{patch}_mean_layers": float(mean),
                       f"{patch}_mean_thickness_m": float(thickness),
                       f"{patch}_desired_thickness_pct": float(fraction)})
        require(int(faces) > 0 and 0 <= float(mean) <= layers + 0.01 and float(thickness) >= 0,
                f"Invalid layer statistics for {patch}")
    result.update(status="MESH_PASS", detail="Mesh OK; layer metrics measured (no approved coverage threshold)")


def write_evaluation(size, root):
    result = {"size": size, "status": "FAIL"}
    try:
        evaluate(size, root, result)
    except (OSError, ValueError, KeyError) as error:
        result.update(status="FAIL", detail=str(error))
    (root / "metrics.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    summary(f"## Mesh {size}: {result['status']}\n\n{result['detail']}")
    return result["status"] != "FAIL"


def compare(root, output):
    rows = []
    for size in SIZES:
        try:
            row = json.loads(read(root / f"mesh-validation-{size}", "metrics.json"))
            require(row.get("size") == size, "Mismatched artifact size")
        except (OSError, ValueError, TypeError) as error:
            row = {"size": size, "status": "FAIL", "detail": str(error)}
        rows.append(row)
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with (output / "mesh-comparison.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    columns = ("size", "status", "budget", "estimated_cells", "actual_cells", "estimate_error_pct",
               "max_non_orthogonality_deg", "max_skewness", "body_mean_layers", "legs_mean_layers")
    table = ["# Mesh validation comparison", "", "| " + " | ".join(columns) + " |",
             "| " + " | ".join("---" for _ in columns) + " |"]
    table += ["| " + " | ".join(str(row.get(k, "N/A")) for k in columns) + " |" for row in rows]
    table += ["", "BUDGET_REJECTED = expected guard behavior; no mesh generated.",
              "Layer means and thickness ratios are snappyHexMesh statistics, not area-weighted coverage.",
              "No solver, yPlus or grid-independence test is performed.", "",
              *[f"- {row['size']}: {row.get('detail', '')}" for row in rows]]
    report = "\n".join(table) + "\n"
    (output / "mesh-comparison.md").write_text(report)
    print(report)
    summary(report)
    return rows[0]["status"] == "MESH_PASS" and all(row["status"] in {"MESH_PASS", "BUDGET_REJECTED"} for row in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    ev = subs.add_parser("evaluate")
    ev.add_argument("size", choices=SIZES)
    ev.add_argument("root", type=Path)
    comp = subs.add_parser("compare")
    comp.add_argument("root", type=Path)
    comp.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "evaluate":
        ok = write_evaluation(args.size, args.root)
    else:
        args.output.mkdir(parents=True, exist_ok=True)
        ok = compare(args.root, args.output)
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
