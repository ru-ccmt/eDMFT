"""Native screened measurements keep the density, bands and force on one geometry."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import unittest

from dft_mixer_response import append_to_iteration, apply_previous, current_iteration
from dft_stress_step import native_cycle_inputs
from lapw_response_policy import inm_charge_policy


class NativeMeasurement(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.d = Path(temporary.name)

    def test_moving_mixer_method_can_touch_background_field(self):
        p = self.d / 'X.inm'
        for header, expected in [('MSR1  0.0 NO', (0, False)), ('MSR1a0.0   NO', (0, False)),
                                 ('MSR1a 0.5 YES', (0.5, True)), ('MSEC30.0 YES (normalize)', (0, True))]:
            with self.subTest(header=header):
                p.write_text(header+'\n')
                self.assertEqual(inm_charge_policy(p), expected)
        p.write_text('MSR1a0.0 INVALID\n')
        with self.assertRaisesRegex(ValueError, 'YES/NO'):
            inm_charge_policy(p)

    def test_only_unmixed_current_iteration_accepts_a_force(self):
        lapw0 = self.d/'X.scf0'
        scf = self.d/'X.scf'
        prior = ':ITE001: 1\n:DIS  : 0.00000\n'
        new = ':ITE002: 2\n' + 'band output\n'*8000
        lapw0.write_text(new)
        scf.write_text(prior+new)
        current, size = current_iteration(scf, lapw0)
        self.assertEqual(current, new)
        append_to_iteration(scf, size, ':FORRESP_BEGIN: reference\n')
        with self.assertRaisesRegex(ValueError, 'already'):
            current_iteration(scf, lapw0)
        with self.assertRaisesRegex(RuntimeError, 'changed'):
            append_to_iteration(scf, size, 'old correction\n')
        scf.write_text(prior+new+':DIS  : 0.00000\n')
        with self.assertRaisesRegex(ValueError, 'awaiting MIXER'):
            current_iteration(scf, lapw0)

    def test_missing_or_different_run_never_predicts_a_force(self):
        self.assertFalse(apply_previous('X', self.d, self.d, 'new'))
        (self.d/'force_predictor.json').write_text('{"run_id":"old"}')
        self.assertFalse(apply_previous('X', self.d, self.d, 'new'))

    def test_snapshot_must_postdate_output_and_match_measured_structure(self):
        for suffix in ('scf0', 'scf1', 'struct', 'lapw0_input_struct','lapw0_input_clmsum','lapw1_input_in1c'):
            p = self.d/('X.'+suffix)
            p.write_text('geometry' if 'struct' in suffix else suffix)
            os.utime(p, ns=(2000000000, 2000000000))
        inputs = native_cycle_inputs(self.d,'X',True)
        self.assertEqual(inputs['in1c'].read_text(),'lapw1_input_in1c')
        (self.d/'X.struct').write_text('geometry after MIXER')
        with self.assertRaisesRegex(RuntimeError,'moved'):
            native_cycle_inputs(self.d,'X',True)
        (self.d/'X.struct').write_text('geometry')
        os.utime(self.d/'X.scf1',ns=(2100000000,2100000000))
        with self.assertRaisesRegex(ValueError,'stale'):
            native_cycle_inputs(self.d,'X',True)
