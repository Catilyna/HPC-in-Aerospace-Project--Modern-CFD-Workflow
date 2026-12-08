"""Check real report artifacts, not just the presence of a compiled PDF."""
import argparse
import csv
import re
from pathlib import Path

from PIL import Image

# Expected outputs of main's two original post-processing scripts.
FIGURES = (
    'ahmed_body_and_legs.png', 'domain_slice.png', 'velocity_field.png',
    'pressure_field.png', 'streamlines.png', 'velocity_vectors.png', 'tke.png',
    *(f'velocity_plane_xH{plane}.png' for plane in ('035', '070', '104', '139', '174')),
    'fig04_streamlines.png', 'fig05_critical_points.png', 'fig06_vorticity.png',
    'fig07_velocity_vectors.png', 'fig08_vorticity_transverse.png',
    'fig09_u_profiles.png', 'fig10_v_profiles.png', 'fig11_tke.png',
    'fig12_vorticity_instant.png', 'velocity_psd.png', 'velocity_profiles.png',
    'force_coefficients.png',
)
TABLES = ('critical_points.tex', 'strouhal.tex', 'force_coefficients.tex')


def require_file(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'Missing or empty: {path}')
    return path


def check_report(report):
    for name in FIGURES:
        path = require_file(report / 'images' / name)
        with Image.open(path) as image:
            if image.format != 'PNG':
                raise ValueError(f'Not a PNG: {path}')
            image.verify()
        with Image.open(path) as image:
            if min(image.size) < 64 or not any(lo < hi for lo, hi in image.convert('RGB').getextrema()):
                raise ValueError(f'Too small or uniform image: {path}')
        print(f'PASS: {name}')
    for name in TABLES:
        content = require_file(report / name).read_text()
        if r'\begin{tabular}' not in content or r'\end{tabular}' not in content:
            raise ValueError(f'Incomplete LaTeX table: {name}')
        print(f'PASS: {name}')
    with require_file(report / 'images' / 'critical_points.csv').open(newline='') as stream:
        if next(csv.reader(stream), []) != ['label', 'type', 'x/H', 'y/H']:
            raise ValueError('Unexpected critical points CSV header')
    print('PASS: critical_points.csv header (zero detected points is allowed)')
    log = require_file(report / 'report.log').read_text(errors='replace')
    missing = re.findall(r'^Missing (?:figure|table|fig05).*$', log, re.M)
    if missing:
        raise ValueError('Missing report inputs: ' + '; '.join(missing))
    if not require_file(report / 'report.pdf').read_bytes().startswith(b'%PDF-'):
        raise ValueError('Invalid PDF signature')
    print('PASS: PDF signature and no missing-input placeholders')
    print(f'PASS: {len(FIGURES)} images, {len(TABLES)} LaTeX tables and CSV')
    print('Technical report generation only; no physical validation of coefficients or spectra.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    check_report(parser.parse_args().report)
