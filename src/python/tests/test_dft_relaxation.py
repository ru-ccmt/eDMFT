"""Exercise the pure-DFT measurement schedule independently of native binaries."""
from contextlib import ExitStack
import io
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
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
        self.ctrl = SimpleNamespace(cc=1e-6, ec=1e-4, Nitt=12, pressure=-0.5, cell_steps=1)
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
                        screened_GPa=np.eye(3).tolist())

        def run(case, params, *, dft_measure):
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

    def test_hold_release_and_measure_once(self):
        self.force = iter([1.2, 0.4, 0.4, 0.7, 0.6, 0.7, 0.3, 0.3, 0.3])
        distances = [0.1, 0.0, 0.01, 0.001, 0.0, 0.0, 0.0, 0.0, 0.0]
        with patch.object(dft, 'mixer_observables', side_effect=[(d, 0.) for d in distances]):
            self.measure()
        self.assertEqual(self.mixers, ['MSR1a','MSR1a','MSR1','MSR1','MSR1','MSR1a','MSR1a','MSR1','MSR1'])
        self.assertEqual(self.modes, [('TOT','FOR')]*8 + [('STR','STRFT')])
        self.screen.assert_called_once()
        result = relax.read_json(self.step/'measurement.json')
        self.assertEqual(result['force_mRy_Bohr'], [[0.,0.,0.3]])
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
