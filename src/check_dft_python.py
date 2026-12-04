"""Check the Python dependencies of the installed dftPot angular integration."""
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
    try:
        import numpy
        import scipy
        from dftPot.dftpot_geometry import angular_grid
        grid = angular_grid([(0, 0), (2, 1)], 8, False, True)
        numpy.testing.assert_allclose(grid["weights"].sum(), 4*numpy.pi, rtol=1e-12)
        if not numpy.isfinite(grid["angular_derivatives"]).all():
            raise ValueError("nonfinite spherical-harmonic derivatives")
    except (ImportError, OSError, AssertionError, ValueError, KeyError) as exc:
        from importlib.metadata import PackageNotFoundError, version
        versions = []
        for package in ("numpy", "scipy"):
            try:
                versions.append(f"{package} {version(package)}")
            except PackageNotFoundError:
                versions.append(f"{package} missing")
        sys.exit(f"dftPot installation check failed in {sys.executable} "
                 f"(Python {sys.version.split()[0]}, {', '.join(versions)}): {exc}\n"
                 "Install NumPy and SciPy for that interpreter and rerun make install.")
    print(f"dftPot angular integration verified with NumPy {numpy.__version__}, SciPy {scipy.__version__}")
