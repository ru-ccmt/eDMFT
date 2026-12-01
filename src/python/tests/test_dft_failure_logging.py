"""Exercise the launcher/SCF error boundary as separate processes."""
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import unittest

import dft_runlog

SCRIPTS = Path(dft_runlog.__file__).parent


class DFTFailures(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.case = Path(tmp.name)
        self.bin = self.case / 'bin'
        self.bin.mkdir()
        (self.bin/'x_dmft.py').symlink_to(SCRIPTS/'x_dmft.py')
        self.env = dict(os.environ, WIEN_DMFT_ROOT=str(self.bin), WIENROOT=str(self.bin))
        (self.case/'A.struct').touch()
        (self.case/'A.clmsum').touch()
        (self.case/'A.in0').write_text('TOT XC_LDA\nNR2V IFFT\n')

    def run_script(self, script, *args):
        return subprocess.run([sys.executable, str(SCRIPTS/script), *args],
                              cwd=self.case, env=self.env, capture_output=True, text=True)

    def errors(self):
        def records(name):
            return [line for line in (self.case/name).read_text().splitlines() if '> ERROR ' in line]
        log = records(':log')
        self.assertEqual(log, records('A.dayfile'))
        return log

    def test_standalone_worker_failure_appends(self):
        (self.case/'A.dayfile').write_text('prior history\n')
        (self.bin/'dft_potential.py').write_text(
            "import sys\nprint('radial input missing', file=sys.stderr)\nsys.exit(17)\n")
        result = self.run_script('x_dmft.py', 'lapw0')
        self.assertEqual(result.returncode, 17, result.stderr)
        error, = self.errors()
        self.assertIn('lapw0', error)
        self.assertIn('exit 17', error)
        self.assertIn('radial input missing', error)
        self.assertTrue((self.case/'A.dayfile').read_text().startswith('prior history\n'))

    def test_driver_reports_child_failure_once_and_stops(self):
        (self.case/'A.in0').unlink()
        result = self.run_script('run_dft.py')
        self.assertNotEqual(result.returncode, 0)
        error, = self.errors()
        self.assertIn('lapw0', error)
        self.assertIn('A.in0', error)
        self.assertNotIn('lapw1', (self.case/'A.dayfile').read_text())

    def test_cycle_output_and_native_launch_count(self):
        (self.case/'A.inm').write_text('MSR1\n')
        (self.case/'A.in2').write_text('TOT\n')
        native = self.bin/'x'
        native.write_text(
            "#!/bin/sh\n"
            "echo \"$(date)> (x) $*\" >> :log\n"
            "if [ \"$1\" = mixer ]; then\n"
            "    n=$(grep -c ') mixer ' :log)\n"
            "    if [ \"$n\" -eq 10 ]; then rho=0; else rho=1; fi\n"
            "    printf ':ENE  -1.0\\n:DIS  %s\\n' \"$rho\" > A.scfm\n"
            "fi\n")
        native.chmod(0o755)
        result = self.run_script('run_dft.py', '--w2k', '-N', '10')
        self.assertEqual(result.returncode, 0, result.stderr)
        for output in (result.stdout, (self.case/'A.dayfile').read_text()):
            lines = output.splitlines()
            headers = [i for i, line in enumerate(lines) if line.startswith('in cycle ')]
            self.assertEqual([lines[i] for i in headers], [f'in cycle {n}' for n in range(1, 11)])
            for i in headers:
                self.assertTrue(lines[i+1].startswith(':ENERGY convergence: '))
                self.assertTrue(lines[i+2].startswith(':CHARGE convergence: '))
        day = (self.case/'A.dayfile').read_text().splitlines()
        titles = [i for i, line in enumerate(day) if line.startswith('    cycle ')]
        self.assertEqual(len(titles), 10)
        for n, i in enumerate(titles, 1):
            self.assertRegex(day[i], rf"^    cycle {n} +\(.+ \d{{2}}:\d{{2}}:\d{{2}} .+ \d{{4}}\)$")
            self.assertEqual(day[i-1], '')
            self.assertEqual(day[i+1], '')
            for offset, name in enumerate(('lapw0', 'lapw1', 'lapw2', 'lcore', 'mixer'), 2):
                self.assertTrue(day[i+offset].startswith(f'>   {name:<8}  -f A'))
                self.assertRegex(day[i+offset], r"  \(\d{2}:\d{2}:\d{2}\)$")
            self.assertEqual(day[i+7], f'in cycle {n}')
        launches = (self.case/':log').read_text().splitlines()
        expected = ['lapw0', 'lapw1', 'lapw2', 'lcore', 'mixer'] * 10
        self.assertEqual([line.split('> (x) ')[1] for line in launches],
                         [step + ' -f A' for step in expected])

    def test_exit_zero_legacy_record_and_stale_retry(self):
        native = self.bin/'x'
        native.write_text("#!/bin/sh\necho 'missing radial input' > lapw2.error\n")
        native.chmod(0o755)
        result = self.run_script('x_dmft.py', 'lapw2', '--wien2k')
        self.assertEqual(result.returncode, 1)
        error, = self.errors()
        self.assertIn('lapw2.error: missing radial input', error)
        native.write_text('#!/bin/sh\nexit 0\n')
        result = self.run_script('x_dmft.py', 'lapw2', '--wien2k')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([error], self.errors())

    def test_signal_and_selected_case(self):
        (self.case/'other.struct').touch()
        (self.bin/'dft_potential.py').write_text(
            "import os, signal\nos.kill(os.getpid(), signal.SIGTERM)\n")
        result = self.run_script('x_dmft.py', '-f', 'A', 'lapw0')
        self.assertEqual(result.returncode, 128 + signal.SIGTERM, result.stderr)
        error, = self.errors()
        self.assertIn(f'signal {signal.SIGTERM}', error)
        self.assertFalse((self.case/'other.dayfile').exists())

    def test_internal_band_launch_is_marked_once(self):
        for step in ('lapw1', 'lapwso'):
            exe = self.bin/step
            exe.write_text('#!/bin/sh\nexit 0\n')
            exe.chmod(0o755)
            for flags in ((), ('-f', 'A', '--edmft'), ('-f', 'A', '--emdft')):
                with self.subTest(step=step, flags=flags):
                    log = self.case/':log'
                    log.unlink(missing_ok=True)
                    result = self.run_script('x_dmft.py', step, *flags)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    entry, = log.read_text().splitlines()
                    self.assertTrue(entry.endswith(f'> (x_dmft.py) {step} -f A --edmft'))
                    result = self.run_script('x_dmft.py', step, '--edmft', '-d')
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(log.read_text().splitlines(), [entry])

    def test_scalar_and_spin_orbit_band_exit_status(self):
        for step in ('lapw1', 'lapwso'):
            with self.subTest(step=step):
                exe = self.bin/step
                exe.write_text("#!/bin/sh\necho 'band solver failed' >&2\nexit 23\n")
                exe.chmod(0o755)
                result = self.run_script('x_dmft.py', step, '-f', 'A')
                self.assertEqual(result.returncode, 23, result.stderr)
                error = self.errors()[-1]
                self.assertIn(f'> ERROR {step} ', error)
                self.assertIn('band solver failed', error)

    def test_help_and_unidentified_case(self):
        (self.case/'B.struct').touch()
        self.assertEqual(self.run_script('x_dmft.py', 'lapw0', '--help').returncode, 0)
        self.assertFalse((self.case/':log').exists())
        result = self.run_script('x_dmft.py', 'lapw0')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('uniquely', (self.case/':log').read_text())
        self.assertEqual(list(self.case.glob('*.dayfile')), [])
