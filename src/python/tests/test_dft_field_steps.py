"""Compatibility of the standalone field commands with WIEN and dftKS inputs."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import dft_field_steps as steps
import x_dmft
from dftRho.dft_density import write_weights
from dftRho.lapw_dft_vector import vector_parts


class FieldSteps(unittest.TestCase):
    def setUp(self):
        stage = tempfile.TemporaryDirectory()
        self.addCleanup(stage.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(stage.name)
        env = patch.dict(os.environ, WIENROOT='/wien', WIEN_DMFT_ROOT='/installed')
        env.start()
        self.addCleanup(env.stop)
        self.run_step = self.enter_mock('run_command')
        Path('test.struct').touch()

    def enter_mock(self, name):
        mocked = patch.object(steps, name)
        self.addCleanup(mocked.stop)
        return mocked.start()

    def launch(self, *args):
        x_dmft.main(list(args))
        return self.run_step.call_args.args[0]

    def test_dmft2_uses_scalar_band_cutoff_with_or_without_soc(self):
        from dmft2_step import entries

        Path('test.in1').write_text('WFFIL\n7 10 4\n')
        Path('test.in1c').touch()
        def band_control(so=''):
            x_dmft.PrepareDefinitionFile_dmft2('2', 'c', 'test', [1], '', 'dn',
                                               so, '', '.', 'c' if so else '')
            return entries(Path('dmft2.def').read_text())[9901]

        self.assertEqual(band_control(), 'test.in1')
        self.assertEqual(band_control('so'), 'test.in1')
        Path('test.in1c').write_text('WFFIL\n7 8 4\n')
        self.assertEqual(band_control('so'), 'test.in1c')
        Path('lapw1.def').write_text("5,'test.in1','old','formatted',0\n"
                                    "20,'test.struct','old','formatted',0\n")
        self.assertEqual(band_control('so'), 'test.in1')

    def test_command_before_or_after_options(self):
        Path('lapw2.struct').touch()
        self.assertEqual(self.launch('-f', 'lapw2', 'lapw0', '--wien2k'),
                         ['/wien/x', 'lapw0', '-f', 'lapw2'])
        self.assertEqual(self.launch('-p', 'lapw2', '-f', 'test'),
                         ['/wien/x', 'lapw2', '-p', '-f', 'test'])
        parser = x_dmft.command_parser()
        self.assertEqual(x_dmft.parse_step(['-f', 'lapw0', 'lapwso'], parser),
                         ('lapwso', ['-f', 'lapw0']))
        self.assertEqual(x_dmft.parse_step(['--response-config', 'lapw2', 'dmft2'], parser),
                         ('dmft2', ['--response-config', 'lapw2']))

    def test_lapw2_uses_inso_of_selected_case(self):
        Path('other.inso').write_text('SOC input\n')
        Path('test.inso').touch()  # Fortran can create an empty unit 4 in a scalar run.
        self.assertNotIn('-so', self.launch('lapw2', '--wien2k'))
        Path('test.inso').write_text('SOC input\n')
        implicit = self.launch('lapw2')
        self.assertEqual(implicit, ['/wien/x', 'lapw2', '-so', '-f', 'test'])
        self.assertEqual(implicit, self.launch('--so', 'lapw2'))
        self.assertEqual(implicit, self.launch('lapw2', '-so', '--wien2k'))
        self.assertNotIn('-so', self.launch('lapw0', '--wien2k'))
        with self.assertRaisesRegex(ValueError, 'native WIEN2k'):
            self.launch('lapw2', '--edmft')
        Path('test.inso').unlink()
        self.assertEqual(implicit, self.launch('lapw2', '-so'))

    def test_reference_options_and_case(self):
        actual = self.launch('-d', '-f', 'test', 'lapw2', '-fermi', '-c')
        self.assertEqual(actual, ['/wien/x', 'lapw2', '-d', '-fermi', '-c', '-f', 'test'])
        self.assertEqual(self.launch('lapw0', '--wien2k'), ['/wien/x', 'lapw0', '-f', 'test'])
        with self.assertRaisesRegex(ValueError, 'native WIEN2k'):
            self.launch('lapw2', '--edmft', '-qtl')

    def test_lapw0_needs_no_band_input(self):
        Path('test.in0').write_text('TOT XC_LDA\nNR2V IFFT\n')
        log = Path(':log')
        log.write_text('previous step\n')
        args = self.launch('lapw0')
        self.assertIn('/installed/dft_potential.py', args)
        self.assertIn('test.scf0', args)
        self.run_step.side_effect = subprocess.CalledProcessError(17, args)
        with self.assertRaises(subprocess.CalledProcessError):
            self.launch('lapw0', '-f', 'test', '--edmft')
        self.assertEqual(self.run_step.call_count, 2)
        previous, first, failed = log.read_text().splitlines()
        self.assertEqual(previous, 'previous step')
        self.assertTrue(first.endswith('> (x_dmft.py) lapw0 -f test'))
        self.assertTrue(failed.endswith('> (x_dmft.py) lapw0 -f test --edmft'))

    def test_help_and_native_dispatch_leave_logging_to_the_launcher(self):
        self.launch('lapw2', '--wien2k')
        x_dmft.main(['lapw0', '--help'])
        with self.assertRaisesRegex(ValueError, 'native WIEN2k'):
            self.launch('lapw2', '--edmft', '-qtl')
        self.assertFalse(Path(':log').exists())

    def test_native_fallback_for_tetra_and_stress(self):
        Path('test.in1c').write_text('WFFIL\n')
        Path('test.clmsum').write_text('density layout\n')
        Path('test.in2c').write_text('TOT\n-12 12\nTETRA 0\n')
        self.assertEqual(self.launch('lapw2'), ['/wien/x', 'lapw2', '-f', 'test', '-c'])
        with self.assertRaisesRegex(ValueError, 'TETRA'):
            self.launch('lapw2', '--edmft')
        Path('test.in2c').write_text('STRF\n-12 12\nTEMPS 0.005\n')
        self.assertIn('/wien/x', self.launch('lapw2'))
        Path('test.in0').write_text('STR XC_PBESOL\nNR2V IFFT\n')
        self.assertIn('/installed/dft_potential.py', self.launch('lapw0'))
        for flag in ('--w2k', '--wien2k'):
            self.assertEqual(self.launch('lapw0', flag), ['/wien/x', 'lapw0', '-f', 'test'])

    def test_radial_convention_and_case(self):
        def write_def(native=False, case='test'):
            units = {u: 'X' for u in (4, 5, 6, 10, 11, 18, 19, 20, 21, 55, 71)}
            units.update({20: case+'.struct', 5: case+'.in1c'})
            if native:
                units.update({15: 'VTAU', 17: 'VMGGA'})
            Path('lapw1.def').write_text(''.join(
                f"{u}, '{name}', 'old', 'formatted', 0\n" for u, name in units.items()))
        write_def()
        self.assertEqual(steps._band_inputs('test', True, None), ('dftKS', None))
        write_def(native=True)
        self.assertEqual(steps._band_inputs('test', True, None), ('wien2k24', None))
        definition = Path('lapw1.def')
        definition.write_text(definition.read_text().replace("4, 'X'", "4, 'test.klist_band'"))
        with self.assertRaisesRegex(ValueError, 'SCF k points'):
            steps._band_inputs('test', True, None)
        write_def(case='other')
        self.assertIn('different case', steps._band_inputs('test', True, None)[1])
        Path('lapw1.def').unlink()
        self.assertEqual(steps._band_inputs('test', True, 'dftKS'), ('dftKS', None))

    def test_split_vector_layout(self):
        d = Path.cwd()
        base = d/'test.vector'
        klist = d/'test.klist'
        klist.write_text('first\nsecond\nthird\nEND\n')
        path = d/'test.vector_x'
        with self.assertRaisesRegex(ValueError, 'require'):
            vector_parts(path, d, klist)
        mapping = d/'_processes_'
        mapping.write_text('1 1 2 test.vector_1\n0 2 0 test.vector_0\n')
        self.assertEqual(vector_parts(path, d, klist),
                         [(d/'test.vector_0', 2), (d/'test.vector_1', 1)])
        mapping.write_text('0 2 0 test.vector_0\n1 1 1 test.vector_1\n')
        with self.assertRaisesRegex(ValueError, 'overlapping'):
            vector_parts(path, d, klist)
        mapping.unlink()
        base.touch()
        self.assertEqual(vector_parts(path, d, klist), [(base, 3)])

    def test_weight_ledger_for_variable_band_counts(self):
        p = Path('test.in2')
        p.write_text('TOT\n-12 3 0.5 0.05\nTEMPS 0.01\n')
        weight = Path('test.weight')
        tables = [[(2, np.array([-3., -1., .2]), [.5, .5, .1])],
                  [(1, np.array([-2.9, -.9, .3, .7]), [.5, .5, .1, .0])]]
        write_weights(weight, tables, 0., .01, p)
        lines = weight.read_text().splitlines()
        np.testing.assert_allclose(np.array(lines[0].split()[:2], float), [.3, .15])
        self.assertEqual(lines[0].split()[-1], 'TEMP')
        self.assertEqual([r.strip() for r in lines if r.startswith('K-PNT')],
                         ['K-PNT        1:       4 BANDS', 'K-PNT        2:       3 BANDS'])
        self.assertEqual(list(map(float, lines[-1].split())), [2, 3, .2, .1])
