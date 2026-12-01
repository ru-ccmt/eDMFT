import io
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

from impurity_gdiff import record_green_difference


class GreenDifferenceTest(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(work.name)
        self.log = io.StringIO()
        self.omega = 0.03 * (2 * np.arange(10) + 1)

    def solver(self, index, lattice, measured, cix):
        directory = Path(f'imp.{index}')
        directory.mkdir()
        for name, channels in [('Glatt.imp', lattice), ('Gf.out.4.2', measured)]:
            data = [self.omega]
            for channel in channels:
                data.extend([np.broadcast_to(np.real(channel), (10,)), np.broadcast_to(np.imag(channel), (10,))])
            np.savetxt(directory / name, np.column_stack(data))
        (directory / 'test.cix').write_text(cix)
        return SimpleNamespace(dir=directory, sparams={'Gf': 'Gf.out', 'cix': 'test.cix'})

    def test_component_mapping_and_global_average(self):
        # Solver order [11, 7, 9], lattice order [7, 9, 11]. Repeated signed
        # or conjugated CIX entries still represent a single measured channel.
        first = self.solver(0, [10, 20, 30], [30 + np.arange(10) + 1j, 12, 20 - 3j],
                            '1 1 1 1\n0 2 0 2* -2 1 0\n')
        # The Bold bath does not measure its middle channel.
        second = self.solver(1, [0, 0, 0], [4, 999, 5],
                             '1 1 2 2 1 1\n0 0 0* 0\n1 1 1* -2*\n')
        mean = record_green_difference('4.2', {0: [11, 7, 9], 1: [14, 15, 16]}, [first, second], self.log)
        self.assertEqual(mean, 3)
        header = Path('info.gdiff').read_text().splitlines()[0].split()
        ids = [7, 9, 11, 14, 15, 16]
        self.assertEqual(header, ['#', 'cycle'] + [f'{metric}({i})'
                         for metric in ('abs_dG0', 'rms_dG10') for i in ids])
        numbers = np.loadtxt('info.gdiff')
        np.testing.assert_allclose(numbers[:7], [4, 2, 3, 1, 4, np.nan, 5])
        self.assertAlmostEqual(numbers[9], np.sqrt(29.5), places=4)

    def test_same_cycle_keeps_separate_rows_and_disambiguates_shared_labels(self):
        solvers = [self.solver(i, [0], [i+1], '1 1 1 1\n0 1 0 0\n') for i in range(2)]
        for i in range(2):
            root = Path(f'imp.{i}')
            (root/'Gf.out.4.1').write_bytes((root/'Gf.out.4.2').read_bytes())
        for step in (1, 2):
            record_green_difference(f'4.{step}', {0: [7], 1: [7]}, solvers, self.log)
        header = Path('info.gdiff').read_text().splitlines()[0].split()
        self.assertEqual(header[2:4], ['abs_dG0(imp.0:7)', 'abs_dG0(imp.1:7)'])
        np.testing.assert_allclose(np.loadtxt('info.gdiff'), [[4, 1, 2, 1, 2]]*2)

    def test_existing_component_history_survives_restart(self):
        solver = self.solver(0, [0, 0], [8, 9], '1 1 2 1\n0 1 0 0\n1 1 1 0\n')
        old_header = '# cycle step impurity sigind     abs_dG0    rms_dG10   [1/eV]\n'
        old = (old_header + ' 4 1 imp.0 5 1 2\n 4 1 imp.0 7 3 4\n'
               + '# 4.2 imp.0: G difference unavailable (test)\n'
               + old_header + ' 4 1 imp.0 7 6 7\n')
        Path('info.gdiff').write_text(old)
        for _ in range(2):
            record_green_difference('4.2', {0: [5, 7]}, [solver], self.log, first_solve=True)
        self.assertEqual(Path('info.gdiff.previous').read_text(), old)
        self.assertFalse(Path('info.gdiff.previous.1').exists())
        np.testing.assert_allclose(np.loadtxt('info.gdiff'), [
            [4, 1, 3, 2, 4], [4] + [np.nan]*4,
            [4, np.nan, 6, np.nan, 7], [4, 8, 9, 8, 9], [4, 8, 9, 8, 9]])

    def test_changed_component_set_preserves_old_table(self):
        solver = self.solver(0, [0], [3], '1 1 1 1\n0 1 0 0\n')
        record_green_difference('4.2', {0: [7]}, [solver], self.log)
        old_table = Path('info.gdiff').read_bytes()
        record_green_difference('4.2', {0: [8]}, [solver], self.log)
        self.assertEqual(Path('info.gdiff.previous').read_bytes(), old_table)
        self.assertIn('abs_dG0(8)', Path('info.gdiff').read_text())
        np.testing.assert_allclose(np.loadtxt('info.gdiff'), [4, 3, 3])

    def test_first_point_survives_sparse_lattice_mesh(self):
        solver = self.solver(0, [4], [1], '1 1 1 1\n0 1 0 0\n')
        path = Path('imp.0/Glatt.imp')
        data = np.loadtxt(path)
        data[-1, 0] += 0.06
        np.savetxt(path, data)
        self.assertEqual(record_green_difference('4.2', {0: [1]}, [solver], self.log), 3)
        self.assertTrue(Path('info.gdiff').read_text().rstrip().endswith('nan'))
        data[0, 0] += 0.01
        np.savetxt(path, data)
        self.assertTrue(np.isnan(record_green_difference('4.2', {0: [1]}, [solver], self.log)))

    def test_missing_archive_cannot_reuse_previous_output(self):
        solver = self.solver(0, [0], [1], '1 1 1 1\n0 1 0 0\n')
        Path('imp.0/Gf.out.4.2').rename('imp.0/Gf.out')
        self.assertTrue(np.isnan(record_green_difference('4.2', {0: [1]}, [solver], self.log)))
        self.assertIn('4.2 imp.0: G difference unavailable', self.log.getvalue())
