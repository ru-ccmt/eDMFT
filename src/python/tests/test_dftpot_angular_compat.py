"""LAPW0 angular quadrature and derivatives on old and new SciPy."""
import unittest
from unittest.mock import patch

import numpy as np
from scipy import integrate, special

from dftPot import dftpot_geometry as geom


class AngularCompatibilityTests(unittest.TestCase):
    def test_quadratures(self):
        for order in (27, 29, 31, 35, 41, 47, 53, 59, 65, 71, 77,
                      83, 89, 95, 101, 107, 113, 119, 125, 131):
            xyz, weights = geom._tabulated_lebedev(order)
            np.testing.assert_allclose(np.sum(xyz**2, axis=0), 1., atol=2e-15)
            np.testing.assert_allclose(weights.sum(), 4*np.pi, rtol=2e-15)
            np.testing.assert_allclose(xyz**6 @ weights, 4*np.pi/7, atol=5e-14)
            if hasattr(integrate, "lebedev_rule"):
                points, native_weights = integrate.lebedev_rule(order)
                np.testing.assert_allclose(xyz, points, atol=4e-16, rtol=0)
                np.testing.assert_allclose(weights, native_weights, atol=2e-16, rtol=0)

    def test_p_wave_and_conjugation(self):
        theta = np.array([0., 1e-10, .62, 2.4, np.pi])
        phi = np.array([1., 2., 3., 4., 5.])
        phase = -np.sqrt(3/(8*np.pi))*np.exp(1j*phi)
        value, first = phase*np.sin(theta), phase*np.cos(theta)
        expected = [value, first, -value, 1j*value, -value, 1j*first]
        np.testing.assert_allclose(geom._harmonic_recurrence(1, 1, theta, phi), expected)
        np.testing.assert_allclose(geom._harmonic_recurrence(1, -1, theta, phi),
                                   -np.conj(expected))

    @unittest.skipUnless(hasattr(special, "sph_harm_y"), "new SciPy reference")
    def test_all_six_terms_including_poles(self):
        theta = np.array([0., 1e-15, .57, 1.4, 2.8, np.pi])
        phi = np.arange(len(theta)) * .37
        for ell in (0, 1, 2, 5, 11, 30):
            for m in range(-ell, ell + 1):
                y, d, h = special.sph_harm_y(ell, m, theta, phi, diff_n=2)
                np.testing.assert_allclose(geom._harmonic_recurrence(ell, m, theta, phi),
                                           (y, d[:,0], h[:,0,0], d[:,1], h[:,1,1], h[:,0,1]),
                                           rtol=2e-12, atol=2e-11)

    @unittest.skipUnless(hasattr(integrate, "lebedev_rule"), "new SciPy reference")
    def test_native_and_fallback_real_tables(self):
        lm = [(0, 0), (2, 0), (3, 3), (-4, 3), (6, 6)]
        for gga in (True, False):
            native = geom.angular_grid(lm, 13, False, gga, with_directions=True)
            with patch.object(special, "sph_harm_y", None), \
                    patch.object(integrate, "lebedev_rule", geom._tabulated_lebedev):
                old = geom.angular_grid(lm, 13, False, gga, with_directions=True)
            for name in native:
                np.testing.assert_allclose(old[name], native[name], atol=2e-13, rtol=2e-13)
