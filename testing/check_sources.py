"""Check the syntax of tracked Python and shell files without running them."""
import ast
from pathlib import Path
import subprocess
import sys


def main():
    paths = subprocess.check_output(['git', 'ls-files', '-z']).split(b'\0')
    counts = dict(python=0, shell=0)
    failures = []
    for raw in paths:
        if not raw:
            continue
        p = Path(raw.decode('utf-8', 'surrogateescape'))
        if not p.is_file() or p.is_symlink():
            continue
        if p.suffix == '.py':
            counts['python'] += 1
            try:
                ast.parse(p.read_bytes(), filename=str(p))
            except (SyntaxError, ValueError, UnicodeError) as exc:
                failures.append(f'{p}: {exc}')
                continue
        elif p.name.startswith(('Allrun', 'Allclean')) or p.suffix in ('.sh', '.bash', '.sbatch', '.slurm'):
            counts['shell'] += 1
            first = p.read_bytes().splitlines()[0] if p.stat().st_size else b''
            shell = 'bash' if b'bash' in first or p.suffix in ('.bash', '.sbatch', '.slurm') else 'sh'
            run = subprocess.run([shell, '-n', str(p)], capture_output=True, text=True)
            if run.returncode:
                failures.append(f'{p}: {run.stderr.strip()}')
                continue
        else:
            continue
        print(f'PASS {p}')
    print(f'Checked: {counts}')
    for failure in failures:
        print(f'FAIL {failure}')
    return int(bool(failures) or not all(counts.values()))


if __name__ == '__main__':
    sys.exit(main())
