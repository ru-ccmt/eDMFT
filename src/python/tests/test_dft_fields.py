"""Field decomposition and native energy/charge conventions used by dftPot/dftRho."""

import os
import unittest
from types import SimpleNamespace

import numpy as np

from dftPot.dftpot_geometry import fft_shape
from dftPot.dftpot_parallel import grid_tiles, interstitial_points, slab
from dft_density import occupations
from response_parallel import ResponseParallel


class FieldTests(unittest.TestCase):
    def test_tiling_covers_every_point_once(self):
        for shape in [(1, 2, 3), (3, 5, 7), (12, 1, 1), (4, 7, 2)]:
            for ranks in [1, 2, 3, 5, 6, 13, 30, 64]:
                tiles = grid_tiles(shape, ranks)
                self.assertEqual(len(tiles), ranks)
                cover = np.zeros(shape, dtype=int)
                for tile in tiles:
                    if tile is not None:
                        cover[tile] += 1
                np.testing.assert_array_equal(cover, np.ones(shape))
                self.assertEqual(sum(t is not None for t in tiles), min(np.prod(shape), ranks))

    def test_radial_slab_preserves_order(self):
        for rows, ranks in [(19, 6), (3, 9), (6, 6)]:
            v = np.arange(rows)
            np.testing.assert_array_equal(np.concatenate([v[slab(rows, i, ranks)] for i in range(ranks)]), v)

    def test_fft_from_charge_stars_and_explicit_grid(self):
        density = SimpleNamespace(pw={(0, 0, 0): 1.0, (7, 2, 0): 0.3})
        swap = np.eye(3, dtype=int)[[1, 0, 2]]
        rotations = [np.eye(3, dtype=int), swap]
        self.assertEqual(fft_shape(density, rotations, ['TOT XC_LDA', 'NR2V']), (16, 16, 2))
        self.assertEqual(fft_shape(density, rotations, ['TOT XC_PBE','NR2V IFFT','7 0 11 1.5 1']),
                         (10, 24, 16))

    def test_joint_xc_preserves_both_low_density_branches(self):
        from dftPot.lapw_xc_response import unpolarized_xc
        density = np.array([0., 1e-12, 2e-9, 1e-7, 8e-6, 0.04, 0.6])
        for functional in ("LDA","PBE","PBESOL"):
            def evaluate(quantity):
                return unpolarized_xc(density, density*0.1, density*0.2, density**2*0.03,
                                      functional=functional, charge_cut=1e-8, quantity=quantity)
            potential, energy = evaluate("both").T
            np.testing.assert_array_equal(potential, evaluate("potential"))
            np.testing.assert_array_equal(energy, evaluate("energy_per_electron"))

            points, metric = evaluate("both_metric")
            np.testing.assert_array_equal(points, evaluate("both"))
            np.testing.assert_array_equal(metric, evaluate("metric"))

    def check_interstitial_stress(self, par, shape):
        from dftPot.lapw_xc_response import InterstitialXCGrid

        rng = np.random.default_rng(194)
        density = rng.uniform(0.02, 0.3, size=shape)
        mask = rng.uniform(-0.03, 1.04, size=shape)
        offsets = np.concatenate((np.eye(3, dtype=int), -np.eye(3, dtype=int)))
        fit = rng.uniform(-0.4, 0.4, size=(9, len(offsets)))
        for functional in ("PBE", "PBESOL"):
            points, tensor = interstitial_points(
                par, density if par.root else None, shape, offsets, fit, functional,
                "both_metric", mask=mask if par.root else None)

            def check_root():
                fields = InterstitialXCGrid._slab_fields(density, slice(None), offsets, fit)
                reference = InterstitialXCGrid.point_values(fields, functional, "both")
                factor = InterstitialXCGrid.point_values(fields, functional, "metric")
                grad = fields[..., 1:4].reshape(-1, 3)
                expected = np.einsum("p,pi,pj->ij", (mask * factor).ravel(), grad, grad) / mask.size
                np.testing.assert_array_equal(points, reference)
                np.testing.assert_allclose(tensor, expected, rtol=2e-13, atol=1e-16)
                if min(shape) > 1:
                    self.assertTrue(np.all(np.abs(expected[np.triu_indices(3, 1)]) > 1e-10))

            par.root_call(check_root)
            if not par.root:
                self.assertIsNone(points)
                self.assertIsNone(tensor)

    def test_fused_interstitial_stress(self):
        self.check_interstitial_stress(ResponseParallel(), (7, 5, 3))

    @unittest.skipUnless(any(key in os.environ for key in ("OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "PMIX_RANK")),
                         "run under mpiexec to check tile reduction")
    def test_distributed_interstitial_stress(self):
        par = ResponseParallel.world()
        for shape in ((1, 1, 2), (7, 5, 3)):
            self.check_interstitial_stress(par, shape)

    def test_metric_is_twice_derivative_of_xc_energy_density(self):
        from dftPot.lapw_xc_response import unpolarized_xc
        density = np.array([0.03, 0.12, 0.4])
        grad_squared = np.array([0.0003, 0.04, 0.09])
        h = 1e-5 * grad_squared
        for functional in ("LDA", "PBE", "PBESOL"):
            with self.subTest(functional=functional):
                def value(squared, quantity):
                    return unpolarized_xc(density, np.sqrt(squared), 0, 0,
                                          functional=functional, charge_cut=1e-8,
                                          quantity=quantity)
                upper = value(grad_squared + h, "energy_per_electron")
                lower = value(grad_squared - h, "energy_per_electron")
                np.testing.assert_allclose(value(grad_squared, "metric"),
                                           density * (upper - lower) / h,
                                           atol=3e-9, rtol=2e-6)

    def test_weighted_number_with_unequal_band_counts(self):
        records = [SimpleNamespace(energies=np.array(e)) for e in ((-1.,0.02,1.), (-2.,0.,0.1,2.))]
        mu, f = occupations(records, [0.25,0.75], 0.002, 3., -5., ResponseParallel())
        self.assertAlmostEqual(sum(np.sum(v) for v in f), 3., places=12)
        self.assertTrue(0.0 < mu < 0.02)


if __name__ == '__main__':
    unittest.main()
