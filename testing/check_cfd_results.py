#!/usr/bin/env python3
"""Assess steady-state iterations, not physical time or experimental validity."""
import csv
import json
import math
import re
import statistics as stats
import sys
from pathlib import Path

FIELDS = ('Ux', 'Uy', 'Uz', 'p', 'k', 'omega')
COEFFS = ('Cd', 'Cl', 'Cm')
PATCHES = ('body', 'legs', 'ground')
WINDOW = 50


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite(value):
    x = float(value)
    require(math.isfinite(x), f'Non-finite value: {value}')
    return x


def iteration(value):
    x = finite(value)
    require(x.is_integer() and x >= 0, f'Non-integer iteration: {value}')
    return int(x)


def parse_solver(text):
    require(re.search(r'^End\s*$', text, re.M), 'Solver End marker missing')
    rows = {}
    row = None
    for line in text.splitlines():
        m = re.match(r'^Time\s*=\s*(\S+?)s?\s*$', line)
        if m:
            t = iteration(m[1])
            require(t not in rows, f'Duplicate solver iteration {t}')
            row = rows[t] = {'iteration': t}
            continue
        if row is None:
            continue
        m = re.search(r'Solving for (\w+), Initial residual =\s*([^,]+), Final residual =\s*([^,]+)', line)
        if m and m[1] in FIELDS:
            initial, final = finite(m[2]), finite(m[3])
            require(initial >= 0 and final >= 0, 'Negative residual')
            # First pressure solve, not the smaller non-orthogonal correction.
            row.setdefault(m[1], initial)
            row.setdefault(m[1] + '_linear_final', final)
        m = re.search(r'continuity errors\s*:\s*sum local =\s*([^,]+), global =\s*([^,]+), cumulative =\s*(\S+)', line)
        if m:
            for key, value in zip(('local', 'global', 'cumulative'), m.groups()):
                row['continuity_' + key] = finite(value)
    require(bool(rows), 'No solver iterations')
    require(sorted(rows) == list(range(1, max(rows) + 1)), 'Missing solver iterations')
    for t, row in rows.items():
        require(all(f in row for f in (*FIELDS, 'continuity_local', 'continuity_global', 'continuity_cumulative')), f'Incomplete iteration {t}')
    return rows


def parse_tolerances(text):
    def get(key):
        m = re.search(r'(?:^|\n)\s*' + re.escape(key) + r'\s+([^;]+);', text)
        require(m is not None, f'Missing residual control {key}')
        value = finite(m[1])
        require(value > 0, f'Invalid tolerance {key}')
        return value
    p, u, turb = get('p'), get('U'), get('"(k|omega|h)"')
    return {'p': p, 'Ux': u, 'Uy': u, 'Uz': u, 'k': turb, 'omega': turb}


def parse_forces(paths):
    rows = {}
    for path in sorted(paths, key=lambda p: finite(p.parent.name)):
        header = None
        for line in path.read_text().splitlines():
            if line.lstrip().startswith('#'):
                words = line.lstrip()[1:].split()
                if 'Time' in words and all(c in words for c in COEFFS):
                    header = words
                continue
            if not line.strip():
                continue
            require(header is not None, f'Force coefficient header missing: {path}')
            values = line.split()
            require(len(values) == len(header), f'Malformed coefficient row: {line}')
            data = dict(zip(header, values))
            t = iteration(data['Time'])
            require(t not in rows, f'Duplicate coefficient iteration {t} in clean run')
            rows[t] = {c: finite(data[c]) for c in COEFFS}
    require(bool(rows), 'No coefficient samples')
    return rows


def parse_yplus(paths, latest):
    patches = {}
    for path in paths:
        for line in path.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            values = line.split()
            require(len(values) == 5, f'Malformed yPlus row: {line}')
            t, patch, lo, hi, avg = values
            if iteration(t) != latest or patch not in PATCHES:
                continue
            require(patch not in patches, f'Duplicate yPlus patch: {patch}')
            lo, hi, avg = map(finite, (lo, hi, avg))
            require(0 <= lo <= avg <= hi, f'Invalid yPlus statistics: {patch}')
            patches[patch] = {'min': lo, 'max': hi, 'mean': avg}
    require(set(patches) == set(PATCHES), 'Missing final wall yPlus statistics')
    return patches


def write_csv(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def evaluate(root, requested):
    require((root/'log.cfdScheme').read_text().strip() == 'steadyState', 'Expected steadyState scheme')
    thresholds = parse_tolerances((root/'log.cfdTolerances').read_text())
    rows = parse_solver((root/'log.foamRun').read_text())
    last = max(rows)
    require(last == iteration((root/'log.cfdLatestTime').read_text().strip()), 'Final reconstructed fields are not at last solver iteration')
    require(last <= requested, 'Solver exceeded requested iteration limit')
    forces = parse_forces(root.glob('forceCoeffs/*/forceCoeffs.dat'))
    require(set(rows) <= set(forces) <= set(rows) | {0}, 'Coefficient history does not match solver iterations')
    yplus = parse_yplus(root.glob('yPlus/*/yPlus.dat'), last)
    target = finite((root/'log.cfdYPlusTarget').read_text().strip())
    require(target > 0, 'Invalid yPlus target')
    recent = [rows[t] for t in range(max(1, last-WINDOW+1), last+1)]
    residuals = {f: {'initial_first': rows[1][f], 'initial_last': rows[last][f], 'threshold': thresholds[f],
                     'last_below_threshold': rows[last][f] < thresholds[f],
                     'window_max': max(r[f] for r in recent)} for f in FIELDS}
    final_pass = all(v['last_below_threshold'] for v in residuals.values())
    status = 'RESIDUAL_TARGETS_MET' if final_pass else 'RESIDUAL_TARGETS_NOT_MET'
    # This is our log-based check, not a reproduction of SIMPLE internals.
    sustained = len(recent) == WINDOW and all(v['window_max'] < v['threshold'] for v in residuals.values())
    coeff = {}
    for c in COEFFS:
        values = [forces[t][c] for t in sorted(rows)]
        a, b = values[-2*WINDOW:-WINDOW], values[-WINDOW:]
        drift = stats.mean(b)-stats.mean(a) if len(a) == WINDOW else None
        coeff[c] = {'last': values[-1], 'window_samples': len(b), 'mean': stats.mean(b),
                    'population_std': stats.pstdev(b), 'min': min(b), 'max': max(b),
                    'previous_window_mean': stats.mean(a) if len(a) == WINDOW else None,
                    'mean_drift': drift,
                    'abs_drift_pct_of_previous_mean': abs(drift/stats.mean(a))*100 if drift is not None and abs(stats.mean(a)) > 1e-12 else None}
    continuity = {key: {'last': rows[last]['continuity_'+key],
                        'window_max_abs': max(abs(r['continuity_'+key]) for r in recent)}
                  for key in ('local', 'global', 'cumulative')}
    result = {'technical_execution': 'PASS', 'residual_status': status, 'sustained_50_iterations': sustained,
              'max_iterations': requested, 'actual_iterations': last, 'window_samples': len(recent),
              'residuals': residuals, 'continuity': continuity, 'coefficients': coeff,
              'yplus_target': target, 'yplus': yplus,
              'coefficient_stability': 'MEASURED_NO_APPROVED_THRESHOLD',
              'continuity_acceptance': 'MEASURED_NO_APPROVED_THRESHOLD',
              'wall_resolution_acceptance': 'MEASURED_NO_APPROVED_THRESHOLD',
              'experimental_validation': 'NOT_TESTED', 'grid_independence': 'NOT_TESTED'}
    (root/'cfd-metrics.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    write_csv(root/'residual-history.csv', [rows[t] for t in sorted(rows)])
    write_csv(root/'force-history.csv', [{'iteration': t, **forces[t]} for t in sorted(forces)])
    write_csv(root/'wall-yplus.csv', [{'patch': p, **yplus[p]} for p in PATCHES])
    lines = ['# CFD numerical assessment — Ahmed Body S', '', f'**Technical execution: PASS; {status}**', '',
             f'Iterations: {last}/{requested}; last-window samples: {len(recent)}; sustained 50-iteration residual targets: {sustained}.', '',
             '| Field | First initial | Last initial | Target | Last-window max |', '|---|---:|---:|---:|---:|']
    lines += [f"| {f} | {v['initial_first']:.6g} | {v['initial_last']:.6g} | {v['threshold']:.6g} | {v['window_max']:.6g} |" for f,v in residuals.items()]
    lines += ['', '| Continuity | Last | Window max absolute |', '|---|---:|---:|']
    lines += [f"| {k} | {v['last']:.6g} | {v['window_max_abs']:.6g} |" for k,v in continuity.items()]
    lines += ['', '| Coefficient | Last | Mean | Population SD | Min | Max | Mean drift (%) |', '|---|---:|---:|---:|---:|---:|---:|']
    for c,v in coeff.items():
        drift = v['abs_drift_pct_of_previous_mean']
        lines.append(f"| {c} | {v['last']:.6g} | {v['mean']:.6g} | {v['population_std']:.6g} | {v['min']:.6g} | {v['max']:.6g} | " + ('N/A' if drift is None else f'{drift:.4g}') + ' |')
    lines += ['', f'Wall y+ target in workflowParams: {target:g} (not an acceptance band).', '',
              '| Patch | Min | Max | Mean |', '|---|---:|---:|---:|']
    lines += [f"| {p} | {v['min']:.6g} | {v['max']:.6g} | {v['mean']:.6g} |" for p,v in yplus.items()]
    lines += ['', 'Residuals: first solve per field per iteration; independent diagnostic, not SIMPLE internal stopping logic.',
              'Coefficient statistics describe iterations, not physical time. No approved stability, continuity or y+ acceptance bands.',
              'Experimental validation and grid independence: NOT_TESTED. A green job means technical checks passed, not validated physics.', '']
    (root/'cfd-summary.md').write_text('\n'.join(lines))
    print(status, '(diagnostic, non-blocking)')
    if not final_pass:
        print('::warning::Residual targets not met; inspect cfd-summary.md')
    return result


if __name__ == '__main__':
    try:
        evaluate(Path(sys.argv[1]), int(sys.argv[2]))
    except (ValueError, OSError, KeyError) as exc:
        sys.exit(f'CFD evidence check FAILED: {exc}')
