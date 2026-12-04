"""Public CLI tests for copying converged electronic and solver state."""
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / 'dmft_copy.py'


class RestartCopyTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.source = Path(temp.name) / 'converged'
        self.dest = Path(temp.name) / 'relax'
        self.dest.mkdir()
        self.source.mkdir()
        for ext in ('struct', 'clmsum', 'in0', 'inm', 'klist', 'in1', 'in2', 'inc', 'indmfl', 'indmfi'):
            self.file('X.' + ext)
        for name in ('params.dat', 'sig.inp', 'EF.dat'):
            self.file(name)

    def file(self, name, data=None):
        path = self.source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data if data is not None else name.encode())

    def run_copy(self, *args, check=True):
        return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], cwd=self.dest,
                              capture_output=True, text=True, check=check)

    def test_relax_with_two_impurities_and_queue_staging(self):
        current = ('imp.0/status.000', 'imp.0/status.001', 'imp.0/Delta.imp', 'imp.0/atom.cix',
                   'imp.0/PARAMS', 'imp.0/bath/custom.inp', 'imp.2/PPSigma.0', 'imp.2/Sindex.dat',
                   'imp.2/sampled_data', 'imp.2/status_1.tgz', 'imp.2/status_2.tgz')
        for name in current:
            self.file(name)
        self.file('imp.0/PARAMS', b'Delta bath/custom.inp  # input\n')
        for name in ('imp.0/status_1.tgz', 'imp.0/Delta.inp.25.1', 'imp.2/Gf.out.50.1',
                     'imp.old/status.000', 'X.vector_1', 'X.broyd1', 'X.relax/history'):
            self.file(name)
        for name in ('X.Eimp3dn', 'X.stress_response.json', 'X.rotlm', 'X.inMx'):
            self.file(name)
        self.run_copy('--relax', self.source)
        with tarfile.open(self.dest / 'seed_impurity.tgz') as seed:
            self.assertEqual(set(seed.getnames()), set(current))
            for name in current:
                self.assertEqual(seed.extractfile(name).read(), (self.source / name).read_bytes())
                self.assertEqual((self.dest / name).read_bytes(), (self.source / name).read_bytes())
        for name in ('X.Eimp3dn', 'X.stress_response.json', 'X.rotlm', 'X.inMx', 'params.dat', 'sig.inp'):
            self.assertEqual((self.dest / name).read_bytes(), (self.source / name).read_bytes())
        self.assertFalse((self.dest / 'X.vector_1').exists())
        self.assertFalse((self.dest / 'X.relax').exists())
        self.run_copy(self.source, '--relax')

    def test_archive_only_and_old_charge(self):
        self.file('X.clmsum_old', b'saved charge')
        (self.source / 'X.clmsum').unlink()
        self.file('imp.0/status.000')
        checkpoint = self.source / 'imp.0/status.000'
        with tarfile.open(self.source / 'seed_impurity.tgz', 'w:gz') as seed:
            seed.add(checkpoint, arcname='./imp.0/status.000')
        checkpoint.unlink()
        self.run_copy(self.source, '--relax')
        self.assertEqual((self.dest / 'imp.0/status.000').read_bytes(), b'imp.0/status.000')
        self.assertEqual((self.dest / 'X.clmsum').read_bytes(), b'saved charge')

    def test_ordinary_copy_keeps_legacy_selection(self):
        self.file('imp.0/PPSigma.0')
        self.file('imp.0/Sindex.dat')
        self.run_copy(self.source, '-l')
        self.assertFalse((self.dest / 'params.dat').exists())
        self.run_copy('-d', self.source)
        self.assertTrue((self.dest / 'imp.0/PPSigma.0').exists())
        self.assertFalse((self.dest / 'imp.0/Sindex.dat').exists())
        self.assertFalse((self.dest / 'seed_impurity.tgz').exists())

    def test_missing_self_energy_fails_before_copying(self):
        (self.source / 'sig.inp').unlink()
        result = self.run_copy(self.source, '--relax', check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('sig.inp', result.stderr)
        self.assertFalse(list(self.dest.iterdir()))


if __name__ == '__main__':
    unittest.main()
