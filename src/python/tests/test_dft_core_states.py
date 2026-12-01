"""Regression of the core eigenvalue and matching search against a point nucleus."""
import unittest
import numpy as np
from dftCore.dft_core_states import atomic_core_states


class CoreSearchTest(unittest.TestCase):
    def test_coulomb_levels(self):
        z = 5.0
        # Each listed pair has a different angular momentum or node count.
        orbitals = [(1, -1, 2.0), (2, -1, 2.0), (2, 1, 2.0), (2, -2, 4.0)]
        r = np.geomspace(1e-5, 16.0, 1001)
        for relativity in (False, True):
            c = 137.0359895 if relativity else 1.e30
            states = atomic_core_states(r, np.full(len(r), -2*z), 0.0,
                                        orbitals, z, relativity)
            for (n, k, occ), state in zip(orbitals, states):
                # Dirac-Coulomb binding energy in Hartree, rearranged to
                # also evaluate its nonrelativistic limit without cancellation.
                reduced_n = n - abs(k) + np.sqrt(k*k - (z/c)**2)
                gamma = np.sqrt(1.0 + (z/(c*reduced_n))**2)
                exact = -(z/reduced_n)**2 / (gamma*(1.0+gamma))
                self.assertAlmostEqual(state['energy_Ha'], exact, delta=5e-8)
                self.assertLess(state['match'], state['end'])
                self.assertEqual((state['kappa'], state['occupation']), (k, occ))


if __name__ == '__main__':
    unittest.main()
