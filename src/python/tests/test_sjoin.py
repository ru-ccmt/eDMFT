"""Regression tests for mixing impurity baths across lattice frequency meshes."""
import sys
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from sjoin import mix_hybridization, read_bath_table, write_impurity_inputs


def bath(omega):
    w = np.asarray(omega, dtype=float)
    return np.array([w, 0.2*w**3 - w + 5, -w**2 + w - 3])


class BathMixingTest(unittest.TestCase):
    def test_changed_mesh_with_same_length_and_new_endpoints(self):
        old = bath([1, 2, 4, 7, 10])
        new = bath([0.5, 1.5, 4, 10 + 4.e-13, 14])
        new[1:] *= 2
        result = mix_hybridization(new, old, 0.3, 'Delta.imp')
        np.testing.assert_array_equal(result[0], new[0])
        np.testing.assert_array_equal(result[:, [0, -1]], new[:, [0, -1]])
        expected = 0.3 * new[1:, 1:4] + 0.7 * bath([1.5, 4, 10])[1:]
        np.testing.assert_allclose(result[1:, 1:4], expected, rtol=1.e-13)

    def test_changed_length_and_unchanged_grid(self):
        old = bath([1, 2, 4, 6, 10])
        new = bath([1, 1.5, 7, 10])
        result = mix_hybridization(new, old, 0.0, 'Delta.imp')
        np.testing.assert_allclose(result, new, rtol=1.e-13)
        new = old.copy()
        new[1:] += 1
        mixed = mix_hybridization(new, old, 0.3, 'Delta.imp')
        np.testing.assert_array_equal(mixed[1:], 0.3 * new[1:] + 0.7 * old[1:])
        np.testing.assert_array_equal(mixed[0], new[0])

    def test_short_history_and_channel_mismatch(self):
        new = bath([1, 2, 3])
        old = bath([2])
        old[1:] = -4
        result = mix_hybridization(new, old, 0.5, 'Delta.imp')
        np.testing.assert_array_equal(result[:, [0, 2]], new[:, [0, 2]])
        np.testing.assert_array_equal(result[1:, 1], (new[1:, 1] - 4) / 2)
        with self.assertRaisesRegex(ValueError, 'value columns'):
            mix_hybridization(new, np.vstack([old, old[1:]]), 0.3, 'Delta.imp')

    def test_invalid_history_and_conflicting_site_mesh(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'case.dlt2'
            for w in ([1, 1, 4], [1, float('nan'), 4]):
                np.savetxt(path, bath(w).T)
                with self.assertRaisesRegex(ValueError, 'finite values and strictly increasing'):
                    read_bath_table(path)
            np.savetxt(path, bath([1, 3, 4]).T)
            with self.assertRaisesRegex(ValueError, 'differs'):
                read_bath_table(path, np.array([1, 2, 4]))

    def test_output_staging_and_existing_file_symlink(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / 'saved'
            target.write_text('previous bath')
            alias = Path(tmp) / 'Delta.imp'
            alias.symlink_to(target)
            outputs = [(alias, bath([1, 2]), False)]
            missing_parent = Path(tmp) / 'absent' / 'levels'
            with self.assertRaises(FileNotFoundError):
                write_impurity_inputs(outputs + [(missing_parent, np.ones((3, 1)), True)])
            self.assertEqual(target.read_text(), 'previous bath')
            write_impurity_inputs(outputs)
            self.assertTrue(alias.is_symlink())
            np.testing.assert_array_equal(np.loadtxt(target).T, bath([1, 2]))

    def test_driver_propagates_join_failure(self):
        from run_dmft import SJoin

        with tempfile.TemporaryDirectory() as tmp:
            join = Path(tmp) / 'sjoin.py'
            join.write_text(f'import sys\nassert sys.executable == {sys.executable!r}\n'
                            'raise SystemExit(17)\n')
            with (Path(tmp) / 'info').open('w') as log:
                with self.assertRaises(subprocess.CalledProcessError) as error:
                    SJoin(tmp, log, {'mix_delta': 0.3, 'rCF': None})
            self.assertEqual(error.exception.returncode, 17)


if __name__ == '__main__':
    unittest.main()
