"""Ordinary density fast paths compared with independent per-channel and FFT contractions."""

import unittest
from types import SimpleNamespace

import numpy as np

from dftRho.dft_density import (
    inversion_components, inversion_partners, plane_wave_matching, site_coefficients,
)
from dftRho.lapw_density_response import FourierStars, InterstitialDensity
from lapw_augmentation_response import PreparedAugmentationChannel


class DensityMatchingTests(unittest.TestCase):
    def test_band_projection_with_lapw_apw_and_local_orbitals(self):
        rng = np.random.default_rng(809)
        q = rng.normal(size=(23, 3))
        q[0] = 0
        lengths = np.linalg.norm(q, axis=1)
        volume = 93.0
        phase = np.exp(1j * rng.normal(size=len(q)))
        npw = 18
        groups = {0: [], 1: [np.array([18, 20]), np.array([19, 22])], 2: [np.array([21])]}
        radial = {}
        for ell, slots in groups.items():
            nr = len(slots)
            radial[ell] = SimpleNamespace(
                lapw=ell != 1, nlo=nr, rmt=2.1,
                primitive=rng.normal(size=(5, 4, 2 + nr)),
                lo_coefficients=rng.normal(size=(2 + nr, nr)),
            )
        weights = plane_wave_matching(radial, lengths[:npw])
        for complex_vectors in (False, True):
            c = rng.normal(size=(len(q), 6))
            if complex_vectors:
                c = c + 1j * rng.normal(size=c.shape)
            expected = []
            for ell, rc in radial.items():
                channel = PreparedAugmentationChannel(
                    ell, rc.rmt, volume, q, lengths, phase, c, npw, groups[ell]
                )
                expected.append(channel.value(rc.primitive[-1], rc.lo_coefficients,
                                              lapw=rc.lapw).reshape(-1, c.shape[1]))
            direct = np.concatenate(expected)
            for budget in (1 << 20, 2048):
                result = site_coefficients(radial, weights, groups, q, phase, c, npw, volume,
                                           work_bytes=budget)
                np.testing.assert_allclose(result, direct, atol=3e-14, rtol=2e-14)
            if not complex_vectors:
                rows, signs = inversion_components(radial)
                partner = site_coefficients(radial, weights, groups, -q, phase.conj(), c, npw, volume)
                np.testing.assert_allclose(partner, signs * direct[rows].conj(), atol=3e-14, rtol=2e-14)

    def test_inversion_requires_both_coordinates_and_frames(self):
        positions = np.array([[.125, .25, .5], [.875, .75, .5], [.375, .25, .5], [.625, .75, .5]])
        frames = np.array([np.eye(3), -np.eye(3), np.eye(3), np.eye(3)])
        self.assertEqual(inversion_partners(range(4), positions, frames),
                         [(0, False), (1, True), (2, False), (3, False)])
        positions[1, 0] += 1e-9
        self.assertFalse(any(partner for _, partner in inversion_partners(range(4), positions, frames)))

    def test_signed_diagonal_density_for_real_and_complex_vectors(self):
        rng = np.random.default_rng(31)
        # Negative and translated G labels, even and odd grid sizes. Include
        # both orientations of each star so a conjugation error is observable.
        g = np.array([[7,-2,4], [6,-1,4], [9,0,4], [8,-2,6], [7,0,5]])
        reps = np.unique((g[:, None] - g).reshape(-1, 3), axis=0)
        stars = FourierStars((8, 5, 6), reps, [np.eye(3, dtype=int)], [[0,0,0]])
        f = np.array([-.63, .811, 0, 3e-21])
        for complex_vectors in (False, True):
            c = rng.normal(size=(len(g), len(f)))
            if complex_vectors:
                c = c + 1j * rng.normal(size=c.shape)
            for cached in (False, True):
                ir = InterstitialDensity(c, g, 7., stars, cache_wavefunctions=cached)
                direct = ir.density_from_occupations(f)
                ir.direct_labels = None
                reference = ir.density_from_weighted_coefficients(c * f)
                np.testing.assert_allclose(direct, reference, atol=1e-14)
                np.testing.assert_allclose(ir.density_from_occupations(f), reference, atol=1e-14)
