"""Exercise the pure-DFT measurement schedule independently of native binaries."""
from contextlib import ExitStack, redirect_stderr
import io
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import unittest
from unittest.mock import patch

import numpy as np
import run_dft as dft
import structure_relaxation as relax


class DFTMeasurement(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        root = Path(stack.enter_context(TemporaryDirectory()))
        old = Path.cwd()
        os.chdir(root)
        stack.callback(os.chdir, old)
        for ext, line in [('in0', 'TOT  XC_PBESOL'), ('in2', 'TOT\n0\nTEMPS    0.002'),
                          ('inm', 'MSR1  0.0 NO'), ('struct', 'input geometry'), ('inMx', 'PORT')]:
            Path('X.' + ext).write_text(line + '\n')
        self.step = Path('X.relax/0001').resolve()
        self.step.mkdir(parents=True)
        argv = ['run_dft.py', '--relax', '--pressure', '-0.5', '--cell-steps', '1', '-N', '12']
        with patch.object(sys, 'argv', argv):
            self.ctrl = dft.parse_options()
        self.modes = []
        self.mixers = []

        def electronic(*args):
            self.modes.append(tuple(Path('X.' + ext).read_text().split()[0] for ext in ('in0', 'in2')))
            with open('X.scf', 'a') as f:
                f.write('one fresh force record\n')

        def solve():
            # The force crosses the tolerance while the charge is still changing.
            return np.array([[0., 0., next(self.force)]])

        def screened(*args, **kwargs):
            work = Path('output').resolve()
            for name in ('central', 'reference'):
                (work/name).mkdir(parents=True)
            report = work/'report.json'
            report.write_text('{}\n')
            return dict(report=str(report), workspace=str(work), reference_id='unit',
                        screened_GPa=np.eye(3).tolist(), screened_force_mRy_Bohr=[[0.,0.,0.125]])

        def run(case, params, *, dft_measure, dft_backend):
            self.assertEqual(dft_backend, 'wien2k')
            self.assertEqual(params['relax_pressure'], -0.5)
            with relax.managed_headers(case, self.step.parent):
                dft_measure(self.step, params)

        stack.enter_context(patch.object(relax, 'run', side_effect=run))
        stack.enter_context(patch.object(relax, 'structure', return_value=object()))
        stack.enter_context(patch.object(relax, 'native_forces', side_effect=lambda *unused: solve()))
        stack.enter_context(patch.object(dft, 'electronic_step', side_effect=electronic))
        stack.enter_context(patch.object(dft, 'mixer_step', side_effect=lambda *unused:
            self.mixers.append(Path('X.inm').read_text().split()[0])))
        self.screen = stack.enter_context(patch('dft_stress_step.execute', side_effect=screened))

    def measure(self):
        dft.relax_dft('X', dict(so='', cmplx=''), '.', '.', self.ctrl, io.StringIO())

    def test_cli_controls_reach_cell_optimizer(self):
        keys = ('relax_force_tol', 'relax_stress_tol', 'relax_max_strain')
        for flags, targets in (
            (['--relax'], (0.5, 0.02, 0.01)),
            (['--relax', '--ftol', '0.12'], (0.12, 0.02, 0.01)),
            (['--stol', '4e-3', '--relax', '--relmax', '0.006', '--ftol', '0.1'], (0.1, 0.004, 0.006)),
            (['--w2k', '--relmax=0.002', '--relax', '--cc', '1e-7'], (0.5, 0.02, 0.002)),
        ):
            with self.subTest(flags=flags), ExitStack() as stack:
                stack.enter_context(patch.object(sys, 'argv', ['run_dft.py', *flags]))
                optimizer = stack.enter_context(patch.object(relax, 'run'))
                self.ctrl = dft.parse_options()
                self.measure()
                params = optimizer.call_args.args[1]
                self.assertEqual(tuple(params[k] for k in keys), targets)

    def test_invalid_cli_controls_fail_before_case_setup(self):
        for flags in (['--relax', '0.01'], ['--relax=0.01'], ['--relmax', '0.01'],
                      ['--relax', '--relmax'], ['--relax', '--relmax', '0'], ['--relax', '--relmax', '-0.01'],
                      ['--relax', '--relmax', 'nan'], ['--relax', '--relmax', 'inf'],
                      ['--relax', '--stol', 'inf'], ['--relax', '--ftol', '-0.5'],
                      ['--stol', '0.02'], ['--ftol', '0.5'], ['--relax', '--relmax', 'bad']):
            with self.subTest(flags=flags), patch.object(sys, 'argv', ['run_dft.py', *flags]), redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    dft.parse_options()
                self.assertEqual(error.exception.code, 2)

    def test_hold_release_and_measure_once(self):
        self.force = iter([1.2, 0.4, 0.4, 0.7, 0.6, 0.7, 0.3, 0.3, 0.3])
        distances = [0.1, 0.0, 0.01, 0.001, 0.0, 0.0, 0.0, 0.0, 0.0]
        with patch.object(dft, 'mixer_observables', side_effect=[(d, 0.) for d in distances]):
            self.measure()
        self.assertEqual(self.mixers, ['MSR1a','MSR1a','MSR1','MSR1','MSR1','MSR1a','MSR1a','MSR1','MSR1'])
        self.assertEqual(self.modes, [('TOT','FOR')]*8 + [('STR','STRFT')])
        self.screen.assert_called_once()
        result = relax.read_json(self.step/'measurement.json')
        self.assertEqual(result['ordinary_force'], [[0.,0.,0.3]])
        self.assertEqual(result['force_mRy_Bohr'], [[0.,0.,0.125]])
        np.testing.assert_allclose(result['correction'], [[0.,0.,-0.175]])
        self.assertEqual(result['stress_GPa'], np.eye(3).tolist())
        self.assertEqual(Path('X.in2').read_text().split()[0], 'TOT')

    def test_current_mixer_records(self):
        Path('X.scfm').write_text(':DIS  : CHARGE DISTANCE 0.0000002\n:ENE  : TOTAL ENERGY = -100.25\n')
        self.assertEqual(dft.mixer_observables('X'), (2e-7, -100.25))
        Path('X.scfm').write_text(':DIS  : CHARGE DISTANCE 0.0000000\n')
        with self.assertRaisesRegex(ValueError, 'MIXER output'):
            dft.mixer_observables('X')

    def test_iteration_limit_cannot_publish(self):
        self.ctrl.Nitt = 1
        self.force = iter([2.0])
        with patch.object(dft, 'mixer_observables', return_value=(0., 0.)), self.assertRaisesRegex(RuntimeError, '-N'):
            self.measure()
        self.screen.assert_not_called()
        self.assertFalse((self.step/'measurement.json').exists())
        self.assertEqual(Path('X.inm').read_text().split()[0], 'MSR1')

    def test_incompatible_occupations_fail_before_moving_atoms(self):
        Path('X.in2').write_text('TOT\n0\nTETRA 0.0\n')
        with self.assertRaisesRegex(ValueError, 'TEMPS'):
            self.measure()
        self.assertEqual(self.modes, [])


class CoreStressAssembly(unittest.TestCase):
    def test_density_and_core_tensors_are_only_merged_for_the_native_stress_path(self):
        with TemporaryDirectory() as root:
            case = str(Path(root) / 'example')
            scf0 = Path(case + '.scf0')
            scf0.write_text(':DEN  : -27.0 Ry\n:STR_DENS001: 1.0 0.0 0.0\n')
            core = Path(case + '.scfc')
            records = ':FCO001: 1.ATOM 4.0 0.0 0.0 4.0\n:STR_CORE001: 5.0 0.0 0.0\n:1S 001: 1S -10.0 Ry\n'
            core.write_text(records)
            for backend in ('wien2k', 'edmft'):
                with self.subTest(backend=backend):
                    suffix = '.' + backend
                    dft.scf(case, dict(field_backend=backend, updn='', m_extn=''), outfile=suffix)
                    merged = Path(case + suffix).read_text()
                    self.assertEqual(':STR_CORE001:' in merged, backend == 'wien2k')
                    self.assertEqual(':STR_DENS001:' in merged, backend == 'wien2k')
                    self.assertIn(':DEN  : -27.0 Ry', merged)
                    self.assertIn(':STR_DENS001:', scf0.read_text())
                    self.assertIn(':FCO001: 1.ATOM 4.0', merged)
                    self.assertIn(':1S 001: 1S -10.0 Ry', merged)
                    self.assertEqual(core.read_text(), records)
