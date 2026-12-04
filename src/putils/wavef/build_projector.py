"""Build and validate the installed radial projector with this Python interpreter."""

import argparse
import importlib.util
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SUFFIX = sysconfig.get_config_var("EXT_SUFFIX")
NAME = "w2k_atpar" + SUFFIX


def check(path, np):
    # Load exactly the candidate being installed, even if an older .so is on PATH.
    spec = importlib.util.spec_from_file_location("w2k_atpar", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for entry in ("atpar", "readpotential", "readlinearizatione"):
        getattr(module, entry)
    # The integral of 1/r over each logarithmic interval is dx. Set
    # the first sample to zero to omit both origin and first endpoint terms.
    dx = 0.125
    r = np.exp(np.arange(5) * dx)
    a = 1 / np.sqrt(r)
    a[0] = 0.
    b = np.zeros_like(a)
    integral = module.rint13(False, a, b, a, b, dx, 1.)
    np.testing.assert_allclose(integral, (4+2+4+1)*dx/3, rtol=1e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--install", type=Path, help="install the checked extension here")
    parser.add_argument("--check", type=Path, help="check an existing extension in this directory")
    parser.add_argument("legacy_flags", nargs=argparse.REMAINDER,
                        help="configured distutils F2PY flags after --")
    args = parser.parse_args()
    import numpy as np
    if args.check:
        check((args.check / NAME).resolve(), np)
        return

    # Same Python minor can have both NumPy ABIs. Keep their build products separate.
    build = HERE / "build" / np.__version__
    build.mkdir(parents=True, exist_ok=True)
    product = build / NAME
    source = HERE / "w2k_atpar.f90"
    dependencies = [source, Path(__file__), HERE / "Makefile", HERE.parents[1] / "Makefile.in"]
    if not product.is_file() or any(p.stat().st_mtime_ns > product.stat().st_mtime_ns
                                    for p in dependencies):
        command = [sys.executable, "-m", "numpy.f2py", "-c", "-m", "w2k_atpar"]
        if int(np.__version__.split(".")[0]) >= 2 or sys.version_info >= (3, 12):
            if not shutil.which("meson") or not shutil.which("ninja"):
                raise RuntimeError("Meson and Ninja are required at build time. Load them or run "
                                   f"{shlex.quote(sys.executable)} -m pip install 'meson>=1.1' ninja")
            command.extend(["--backend", "meson"])
        else:
            command.extend(flag for flag in args.legacy_flags if flag != "--")
        with TemporaryDirectory(dir=build) as tmp:
            subprocess.run([*command, str(source)], cwd=tmp, check=True)
            candidate = Path(tmp) / NAME
            check(candidate, np)
            os.replace(candidate, product)
    if args.install:
        destination = args.install.resolve()
        destination.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=destination) as tmp:
            candidate = Path(tmp) / NAME
            shutil.copy2(product, candidate)
            check(candidate, np)
            os.replace(candidate, destination / NAME)
        print(f"Verified {destination / NAME} with {sys.executable} and NumPy {np.__version__}")


if __name__ == "__main__":
    try:
        main()
    except (ImportError, AttributeError, OSError, ValueError, AssertionError,
            RuntimeError, subprocess.CalledProcessError) as exc:
        from importlib.metadata import PackageNotFoundError, version
        try:
            numpy_version = version("numpy")
        except PackageNotFoundError:
            numpy_version = "missing (install NumPy in this interpreter)"
        sys.exit(f"w2k_atpar setup failed for {sys.executable} (Python {sys.version.split()[0]}, "
                 f"NumPy {numpy_version}): {exc}\n"
                 f"After correcting the error, rebuild from src with "
                 f"make install-projector PYTHON={shlex.quote(sys.executable)}")
