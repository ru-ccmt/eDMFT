"""Exercise the Python bindings actually installed in an eDMFT bin directory."""
import argparse
import importlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np


def check(destination):
    sys.path.insert(0, str(destination))
    # A development checkout on PYTHONPATH can otherwise hide missing files.
    for name in ("run_dft", "run_dmft", "dmft_DC", "CoulUs", "gaunt", "dpybind",
                 "yw_excor", "gpoint", "rdVec"):
        mod = importlib.import_module(name)
        loaded = Path(mod.__file__).resolve()
        if not loaded.is_relative_to(destination):
            raise ImportError(f"{name} loaded from {loaded}, outside {destination}")

    import CoulUs
    from gpoint import tfpoint
    import yw_excor
    import rdVec

    uc = CoulUs.CoulUsC2_diagonal(1, np.eye(3, dtype=complex))
    np.testing.assert_allclose(uc[0], 1., atol=5e-8)
    np.testing.assert_allclose(uc[1, 1], [-.08, .16, -.08], atol=3e-8)
    theta, phi, weights = tfpoint(6)
    np.testing.assert_allclose(weights @ np.cos(theta)**4, .4, atol=1e-12)
    assert len(phi) == 13
    ec, vc = yw_excor.corrlda_2([.5, 2., 5.], .5, 1.2)
    np.testing.assert_allclose(ec, [-.09781747261166748, -.042308001427792764,
                                    -.01451505130468129], rtol=2e-12)
    np.testing.assert_allclose(vc, [-.11229829088373769, -.053992275776443666,
                                    -.02278811091686655], rtol=2e-12)
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "check.vector"
        labels = np.array([[0, 1], [0, 0], [0, -1]], dtype=np.int32)
        band = np.array([.5+.2j, -.25j])
        rdVec.fwopen(8, path, 1, [.3, .4])
        try:
            rdVec.fvwrite1(8, [0., 0., 0.], "G", 1., 2, 1)
            rdVec.fvwrite2(8, labels)
            rdVec.fvwrite3c(8, 1, .25, band)
        finally:
            rdVec.fvclose(8)
        np.testing.assert_array_equal(rdVec.fvopen(8, path, 1), [.3, .4])
        try:
            assert rdVec.fvread1(8)[1:] == (b"G", 1., 0, 2, 1)
            np.testing.assert_array_equal(rdVec.fvread2(8, 2), labels)
            index, energy, coeff = rdVec.fvread3c(8, 2)
            assert (index, energy) == (1, .25)
            np.testing.assert_array_equal(coeff, band)
            assert rdVec.fvread1(8)[3] < 0
        finally:
            rdVec.fvclose(8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        check(args.directory.resolve())
    except (ImportError, OSError, ValueError, AssertionError) as err:
        sys.exit(f"eDMFT installation check failed with {sys.executable} "
                 f"(NumPy {np.__version__}): {err}")
    print(f"Verified drivers, atomic interaction, exact DC and rdVec with {sys.executable}")
