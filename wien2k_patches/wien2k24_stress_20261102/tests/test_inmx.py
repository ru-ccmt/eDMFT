"""Exercise the WIEN24 atomic-control migration on the active filesystem."""
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

HELPER = Path(__file__).resolve().parents[1] / "supplements/inmx/migrate_lapw"


class AtomicInputMigration(unittest.TestCase):
    def test_migration_and_existing_controls(self):
        with tempfile.TemporaryDirectory() as directory:
            stem = Path(directory) / "V beta"
            charge, old, controls = (stem.with_suffix(ext) for ext in (".inm", ".inM", ".inMx"))
            charge.write_text("MSR1a\n")
            folded = old.exists()
            if not folded:
                old.write_text("PORT legacy\n")
            subprocess.run(["sh", HELPER, stem], check=True)
            if folded:
                self.assertFalse(controls.exists())
            else:
                self.assertEqual(controls.read_text(), old.read_text())
                self.assertFalse(controls.samefile(old))
            controls.write_text("PORT explicit\n")
            subprocess.run(["sh", HELPER, stem], check=True)
            self.assertEqual(controls.read_text(), "PORT explicit\n")
            self.assertEqual(charge.read_text(), "MSR1a\n")
            if not folded:
                self.assertEqual(old.read_text(), "PORT legacy\n")


if __name__ == "__main__":
    unittest.main()
