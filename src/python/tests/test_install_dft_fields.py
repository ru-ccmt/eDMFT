"""Exercise binary-directory compatibility when upgrading a mixed installation."""

import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


class FieldInstallTests(unittest.TestCase):
    def test_upgrade_preserves_module_identity_workers_and_external_files(self):
        installer = Path(__file__).resolve().parents[2] / "install_dft_fields.py"
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            src, dest, old = root / "src", root / "bin", root / "old"
            dest.mkdir()
            old.mkdir()
            for package, entry in (("dftPot", "dft_potential"), ("dftRho", "dft_density")):
                directory = src / package
                directory.mkdir(parents=True)
                (directory / f"{entry}.py").write_text("def main():\n    print(__name__)\n")
            (src / "dftPot" / "lebedev_rules.npz").write_bytes(b"grid data")
            (src / "dftCore").mkdir()
            (src / "dftCore" / "dft_core_states.py").write_text("current = True\n")
            installer_copy = src / installer.name
            installer_copy.write_bytes(installer.read_bytes())

            # Simulate both layouts used in older development installations.
            # The unrelated checkout behind the symlink must stay untouched.
            (dest / "dftPot").symlink_to(old, target_is_directory=True)
            (dest / "dftRho").mkdir()
            (dest / "dftRho" / "dft_density.py").symlink_to("../dft_density.py")
            (dest / "dftRho" / "dft_core_states.py").write_text("raise RuntimeError('stale solver')\n")
            (dest / "dft_density.py").write_text("old = True\n")
            for _ in range(2):
                subprocess.run([sys.executable, installer_copy, dest], check=True)

            self.assertEqual((dest / "dftPot" / "lebedev_rules.npz").read_bytes(), b"grid data")
            self.assertEqual(list(old.iterdir()), [])
            env = dict(os.environ, PYTHONPATH=str(dest))
            subprocess.run(
                [sys.executable, "-c",
                 "import dftRho.dft_core_states as old; import dft_core_states as flat; "
                 "import dftCore.dft_core_states as core; assert old is flat is core and core.current"],
                cwd=dest, env=env, check=True,
            )
            for package, entry in (("dftPot", "dft_potential"), ("dftRho", "dft_density")):
                qualified = f"{package}.{entry}"
                cli = dest / f"{entry}.py"
                self.assertTrue(os.access(cli, os.X_OK))
                output = subprocess.check_output([sys.executable, cli], cwd=dest, env=env)
                self.assertEqual(output.decode().strip(), qualified)
                for first, second in ((entry, qualified), (qualified, entry)):
                    check = (
                        "from importlib import import_module\n"
                        f"a = import_module({first!r})\n"
                        f"assert a is import_module({second!r})\n"
                        f"assert a.__name__ == {qualified!r}\n"
                    )
                    subprocess.run([sys.executable, "-c", check], cwd=dest, env=env, check=True)


if __name__ == "__main__":
    unittest.main()
