"""Known regression on main: positive streamwise force must produce positive Cd/Cf."""
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'assets/ahmedBody/pythonScripts'))
import generatePlots as plots


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        folder = root / 'postProcessing/forces/0'
        folder.mkdir(parents=True)
        (folder / 'forces.dat').write_text(
            '# Time forces moments\n'
            '1 ((10 0 0) (2 0 0)) ((0 0 0) (0 0 0))\n'
            '2 ((10 0 0) (2 0 0)) ((0 0 0) (0 0 0))\n'
        )
        with patch.object(plots, 'POST_DIR', root / 'postProcessing'), \
             patch.object(plots, 'REPORT_DIR', root), \
             patch.object(plots, 'IMAGE_DIR', root / 'images'):
            plots.plot_force_coefficients(SimpleNamespace(u_inf=30.0))
        assert (root / 'images/force_coefficients.png').stat().st_size > 0
        rows = (root / 'force_coefficients.tex').read_text().splitlines()
        values = [float(next(line for line in rows if line.startswith(name)).split('&')[1])
                  for name in ('$C_D$', '$C_F$')]
        expected = 2*np.array([12., 2.])/(plots.RHO_INF*30**2*plots.A_REF)
        print(f'Observed Cd, Cf: {values}; expected: {expected.tolist()}', flush=True)
        np.testing.assert_allclose(values, expected, atol=5.1e-6, rtol=0,
                                   err_msg='Force coefficient sign or magnitude mismatch')


if __name__ == '__main__':
    main()
