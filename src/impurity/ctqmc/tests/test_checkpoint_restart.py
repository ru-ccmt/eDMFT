"""Archive-only restarts of the CTQMC Python driver (requires the eDMFT Python environment)."""
import io
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest

impurity_source = Path(__file__).resolve().parents[2]
if (impurity_source / "ctqmc.py").is_file():
    sys.path.insert(0, str(impurity_source))
from ctqmc import _restore_status_archive


class CheckpointRestart(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.log = io.StringIO()

    def archive(self, generation, files):
        path = self.folder / f"status_{generation}.tgz"
        with tarfile.open(path, "w:gz") as archive:
            for name, content in files:
                member = tarfile.TarInfo(name)
                member.size = len(content)
                archive.addfile(member, io.BytesIO(content))
        return path

    def test_newest_generation_only(self):
        files = [("./status.000", b"rank zero"), ("status.1003", b"rank 1003")]
        new = self.archive(1, files + [("other.txt", b"unrelated")])
        self.archive(2, [("status.009", b"older")])
        before = new.read_bytes()
        _restore_status_archive(self.folder, self.log)
        for name, content in files:
            self.assertEqual((self.folder / name).read_bytes(), content)
        self.assertFalse((self.folder / "other.txt").exists())
        self.assertFalse((self.folder / "status.009").exists())
        self.assertEqual(new.read_bytes(), before)

    def test_damaged_generation_falls_back_as_a_unit(self):
        bad = self.archive(1, [("status.003", b"new generation")])
        bad.write_bytes(bad.read_bytes()[:-4])  # Corrupt only the gzip trailer.
        self.archive(2, [("status.000", b"older generation")])
        _restore_status_archive(self.folder, self.log)
        self.assertFalse((self.folder / "status.003").exists())
        self.assertEqual((self.folder / "status.000").read_bytes(), b"older generation")
        self.assertIn("WARNING", self.log.getvalue())

    def test_live_partial_set_takes_precedence(self):
        (self.folder / "status.001").write_bytes(b"live")
        self.archive(1, [("status.000", b"old"), ("status.001", b"old")])
        _restore_status_archive(self.folder, self.log)
        self.assertEqual((self.folder / "status.001").read_bytes(), b"live")
        self.assertFalse((self.folder / "status.000").exists())

    def test_second_archive_by_itself(self):
        self.archive(2, [("status.001", b"valid")])
        _restore_status_archive(self.folder, self.log)
        self.assertEqual((self.folder / "status.001").read_bytes(), b"valid")

    def test_no_usable_archive(self):
        _restore_status_archive(self.folder, self.log)
        self.assertEqual(self.log.getvalue(), "")
        self.archive(1, [("status.000", b"")])
        _restore_status_archive(self.folder, self.log)
        self.assertFalse((self.folder / "status.000").exists())
        self.assertIn("starting fresh chains", self.log.getvalue())


if __name__ == "__main__":
    unittest.main()
