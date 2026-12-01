"""Fixed-geometry CLI measurements run with matching LAPW0 and LAPW2 headers."""
import io
import os
import sys
import tempfile
import unittest
from contextlib import ExitStack, redirect_stderr
from pathlib import Path
from unittest.mock import patch

import run_dft


def options(*args):
    with patch.object(sys, 'argv', ['run_dft.py', *args]):
        return run_dft.parse_options()


class MeasurementModes(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        directory = stack.enter_context(tempfile.TemporaryDirectory())
        previous = Path.cwd()
        os.chdir(directory)
        stack.callback(os.chdir, previous)
        stack.enter_context(patch.dict(os.environ, WIEN_DMFT_ROOT=directory, WIENROOT=directory))
        self.in0 = Path('A.in0')
        self.in0.write_bytes(b'TOT   XC_PBESOL\r\nNR2V\r\n')
        self.in2 = Path('A.in2')
        self.in2.write_bytes(b'TOT   (mode)\nTEMPS 0.005\n')
        self.in2c = Path('A.in2c')
        self.in2c.write_bytes(b'TOT   (complex mode)\nTEMPS 0.005\n')

    def test_modes_through_scf_and_final_measurement(self):
        modes = {'for': 'TOT', 'fort': 'TOT', 'str': 'STR', 'strt': 'STR', 'strf': 'STR', 'strft': 'STR'}
        original = [p.read_bytes() for p in (self.in0, self.in2, self.in2c)]
        for complex_case in (False, True):
            if complex_case:
                Path('A.in1c').write_text('WFFIL\n')
            active, inactive = (self.in2c, self.in2) if complex_case else (self.in2, self.in2c)
            for flag, potential in modes.items():
                with self.subTest(flag=flag, complex_case=complex_case), ExitStack() as stack:
                    def check_headers(*args):
                        self.assertEqual(self.in0.read_text().split()[:2], [potential, 'XC_PBESOL'])
                        self.assertEqual(active.read_text().split()[0], flag.upper())
                        self.assertEqual(inactive.read_text().split()[0], 'TOT')

                    step = stack.enter_context(patch.object(run_dft, 'electronic_step', side_effect=check_headers))
                    stack.enter_context(patch.object(run_dft, 'mixer_step', side_effect=check_headers))
                    stack.enter_context(patch.object(run_dft, 'Diff', side_effect=[(1, 1), (0, 0)]))
                    def check_final(*args):
                        self.assertEqual(step.call_count, 2)
                        check_headers()
                    final = stack.enter_context(patch.object(run_dft, 'Step', side_effect=check_final))
                    opts = options('--' + flag)
                    self.assertEqual(opts.field_backend, 'edmft')
                    run_dft.run_case('A', opts, io.StringIO())
                    self.assertEqual(step.call_count, 2)
                    self.assertEqual(final.call_count, int(flag != 'for'))
                    self.assertEqual([p.read_bytes() for p in (self.in0, self.in2, self.in2c)], original)

    def test_native_moving_mixer_uses_pre_move_response_and_restores_headers(self):
        Path('A.inm').write_text('MSR1a0.0 NO\n')
        with patch.object(run_dft, 'Step') as launch, patch.object(run_dft, 'fixed_geometry_scf') as fixed:
            run_dft.run_case('A', options('--w2k','--fort'), io.StringIO())
        self.assertIn('run_lapw -f A -NI -cc', launch.call_args.args[0])
        fixed.assert_not_called()
        self.assertEqual(self.in2.read_text().split()[0], 'TOT')

    def test_manual_and_explicit_backend(self):
        self.assertIsNone(options().measurement)
        for flags in ((), ('--relax',), ('--for',), ('--fort',), ('--str',),
                      ('--strt',), ('--strf',), ('--strft',)):
            with self.subTest(flags=flags):
                self.assertEqual(options(*flags).field_backend, 'edmft')
                self.assertEqual(options('--w2k', *flags).field_backend, 'wien2k')
                self.assertEqual(options(*flags, '--w2k').field_backend, 'wien2k')
        self.assertEqual(options('--edmft', '--strft').measurement, 'STRFT')
        self.assertEqual(options('--field-backend', 'wien2k', '--str').field_backend, 'wien2k')
        self.assertEqual(options('--field-backend', 'wien2k', '--fort').measurement, 'FORT')
        for args in (('--for', '--str'), ('--relax', '--strft')):
            with self.subTest(args=args), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                options(*args)

    def test_second_header_failure_restores_first(self):
        before = self.in0.read_bytes()
        self.in2.write_bytes(b'\n')
        with self.assertRaisesRegex(ValueError, 'A.in2'):
            run_dft.run_case('A', options('--strt'), io.StringIO())
        self.assertEqual(self.in0.read_bytes(), before)

    def test_force_only_overrides_previous_strain_and_restores_after_failed_response(self):
        self.in0.write_bytes(b'STR   XC_PBE\r\n')
        self.in2.write_bytes(b'STRT  (mode)\n')
        def fail_at_publication(*args):
            self.assertEqual(self.in0.read_bytes(), b'TOT   XC_PBE\r\n')
            self.assertEqual(self.in2.read_bytes(), b'FORT  (mode)\n')
            raise RuntimeError('response failed')
        with ExitStack() as stack:
            stack.enter_context(patch.object(run_dft, 'electronic_step'))
            stack.enter_context(patch.object(run_dft, 'mixer_step'))
            stack.enter_context(patch.object(run_dft, 'Diff', return_value=(0, 0)))
            stack.enter_context(patch.object(run_dft, 'Step', side_effect=fail_at_publication))
            with self.assertRaisesRegex(RuntimeError, 'response failed'):
                run_dft.run_case('A', options('--fort'), io.StringIO())
        self.assertEqual(self.in0.read_bytes(), b'STR   XC_PBE\r\n')
        self.assertEqual(self.in2.read_bytes(), b'STRT  (mode)\n')

    def test_interrupt_restores_shared_input(self):
        target = Path('shared.in2')
        self.in2.rename(target)
        self.in2.symlink_to(target)
        before = target.read_bytes()
        with self.assertRaises(KeyboardInterrupt):
            with run_dft.temporary_measurement_mode(self.in2, 'STRFT'):
                self.assertFalse(self.in2.is_symlink())
                self.assertEqual(target.read_bytes(), before)
                raise KeyboardInterrupt
        self.assertEqual(self.in2.readlink(), target)
        self.assertEqual(self.in2.read_bytes(), before)

    def test_preserve_edits_while_running(self):
        for edited, expected in [(b'STR   XC_LDA', b'TOT   XC_LDA'),
                                 (b'  STR XC_LDA', b'  TOT XC_LDA'),
                                 (b'FOR   XC_LDA', b'FOR   XC_LDA')]:
            with self.subTest(edited=edited):
                self.in0.write_bytes(b'TOT   XC_PBESOL')
                with run_dft.temporary_measurement_mode(self.in0, 'STR'):
                    self.in0.write_bytes(edited)
                self.assertEqual(self.in0.read_bytes(), expected)
