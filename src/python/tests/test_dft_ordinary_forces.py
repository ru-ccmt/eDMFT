"""Analytic MT force in the three native real-dipole channels and SCF formatting."""

import unittest
from types import SimpleNamespace

import numpy as np

from dftRho.dft_valence_forces import density_gradient_force
from lapw_force_io import force_rows


class OrdinaryForcesTests(unittest.TestCase):
    def test_linear_density_has_constant_cartesian_gradient(self):
        # rho = r Y_{1j}, so grad(rho) = sqrt(3/(4*pi))*e_j. The density
        # record stores r^2*rho. The potential is spherical and unit-valued.
        r = np.geomspace(0.001, 2, 2001)
        potential = SimpleNamespace(v=[{(0, 0): r}], vns=[{}])
        volume = 4 * np.pi * (r[-1] ** 3 - r[0] ** 3) / 3
        for j, (l, m) in enumerate(((1, 1), (-1, 1), (1, 0))):
            density = SimpleNamespace(
                rad={(0, 0, 0): np.zeros_like(r), (0, l, m): r**3},
                grids=[np.log(r)],
            )
            expected = volume * np.sqrt(3 / (4 * np.pi)) * np.eye(3)[j]
            np.testing.assert_allclose(
                density_gradient_force(density, potential, 0), expected, atol=1e-7
            )

    def test_stock_mixer_force_columns(self):
        rows = force_rows("FVA", [[-0.003, 0.0, 0.004], [0.0, 0.0, 0.0]]).splitlines()
        self.assertEqual(rows[0][:17].strip(), ":FVA001:   1.ATOM")
        for rec, expected in zip(rows, [[5.0, -3.0, 0.0, 4.0], [0.0, 0.0, 0.0, 0.0]]):
            np.testing.assert_array_equal([float(x) for x in rec[17:].split()], expected)
        with self.assertRaises(ValueError):
            force_rows("FSU", [[float("nan"), 0, 0]])


if __name__ == "__main__":
    unittest.main()
