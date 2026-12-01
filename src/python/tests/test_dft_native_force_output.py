"""WIEN2k MIXER force records for downstream fixed-column readers."""
from types import SimpleNamespace
import unittest

import numpy as np

from dft_mixer_response import native_force_output


def structure(kind='P', angles=(90., 90., 90.)):
    return SimpleNamespace(lattyp=kind, a=5., b=5. if kind in ('H', 'R') else 6.,
                           c=8. if kind in ('H', 'R') else 7., alpha=angles[0],
                           beta=angles[1], gamma=angles[2], nat=1, mult=[1],
                           pos=np.array([[.2, .3, .4]]), rotloc=[np.eye(3)],
                           timat=[np.eye(3, dtype=int)], tau=[np.zeros(3)])


class NativeForceOutputTests(unittest.TestCase):
    def test_lattice_frames_against_wien_mixer_latgen_and_forcint(self):
        # Reference FGL from the native subroutines for Cartesian (1.25,-2.5,.75).
        cart = (1.25, -2.5, .75)
        right = (90, 90, 90)
        oblique = (74, 101, 112)
        tri = (1.3547208624, -2.1286428459, 1.5952264123)
        cases = [(kind, right, cart) for kind in ('P', 'F', 'B', 'CXZ', 'CYZ', 'CXY')]
        cases.extend([
            ('P', oblique, tri), ('S', oblique, tri),
            ('H', (90, 90, 120), (1.4433756730, -1.7783121635, .75)),
            ('R', (90, 90, 120), (3.9716878365, -1.0283121635, -.6933756730)),
            ('CXZ', (90, 90, 102), (1.2779257436, -2.2343042979, .75)),
            ('CXZ', (90, 90, 90.001), cart),
        ])
        for kind, angles, expected in cases:
            with self.subTest(lattice=kind, angles=angles):
                s = structure(kind, angles)
                lines = native_force_output(s, [cart]).splitlines()
                row = lines[-2]
                self.assertEqual(row[:8], ':FGL001:')
                self.assertEqual(row[77:], ' total forces')
                parsed = [float(row[k:k + 16]) for k in (29, 45, 61)]
                np.testing.assert_allclose(parsed, expected, atol=5.1e-10, rtol=0)
                np.testing.assert_allclose([float(v) for v in lines[-1].split()[-3:]],
                                           parsed, rtol=0, atol=1e-9)

    def test_local_frame_and_symmetry_expanded_sum(self):
        s = structure()
        s.rotloc = [np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])]
        s.mult = [2]
        s.pos = np.vstack((s.pos, 1 - s.pos))
        s.timat = [np.eye(3, dtype=int), -np.eye(3, dtype=int)]
        s.tau = np.zeros((2, 3))
        rows = native_force_output(s, [[3, 4, 0]]).splitlines()
        self.assertEqual(rows[1], ':FOR001:   1.ATOM' + ''.join(f'{v:15.6f}' for v in (5, 4, -3, 0)) + ' total forces')
        self.assertEqual(rows[3], ':FCA001:   1.ATOM' + ' ' * 15 + ''.join(f'{v:15.6f}' for v in (3, 4, 0)) + ' total forces')
        np.testing.assert_allclose(list(map(float, rows[-1].split()[-3:])), np.zeros(3), atol=1e-9)

    def test_multiple_atoms_include_zero_in_final_phonopy_block(self):
        s = structure()
        s.nat, s.mult = 2, [1, 1]
        s.rotloc = [np.eye(3)] * 2
        s.pos = np.array([[.2, .3, .4], [.7, .4, .6]])
        rows = native_force_output(s, [[.1, 0, 0], [0, 0, 0]]).splitlines()
        self.assertEqual([r[:8] for r in rows if r.startswith(':')],
                         [':FOR001:', ':FOR002:', ':FCA001:', ':FCA002:', ':FGL001:', ':FGL002:', ':FCHECK:'])
        self.assertEqual(rows[-3][:8], ':FGL001:')
        self.assertEqual(rows[-2][29:77], f'{0:16.9f}' * 3)
        np.testing.assert_allclose(list(map(float, rows[-1].split()[-3:])), [.1, 0, 0], atol=1e-9)
        with self.assertRaises(ValueError):
            native_force_output(s, [[np.nan, 0, 0], [0, 0, 0]])


if __name__ == '__main__':
    unittest.main()
