"""Regression tests for WIEN unformatted files from different compilers."""
import itertools
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rdVec


class VectorFileTest(unittest.TestCase):
    def test_record_formats_and_subrecords(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "projector"
            for endian, code in itertools.product(("<", ">"), ("i", "q")):
                with self.subTest(endian=endian, code=code):
                    marker = struct.Struct(endian + code).pack
                    header = struct.pack(endian + "3i", 7, 3, 4)
                    data = struct.pack(endian + "2d", .125, -.5)
                    path.write_bytes(marker(12) + header + marker(12) +
                                     marker(-8) + data[:8] + marker(8) +
                                     marker(8) + data[8:] + marker(-8))
                    try:
                        self.assertEqual(rdVec.fopen(8, path), (7, 3, 4))
                        np.testing.assert_array_equal(rdVec.read4(8, 1), [.125-.5j])
                    finally:
                        rdVec.fclose(8)

    def test_radial_blocks_and_truncated_band(self):
        radial = ([.11, .12], [.21], [.31], [.41, .42, .43])
        with TemporaryDirectory() as directory:
            path = Path(directory) / "case.vector"
            rdVec.fwopen(8, path, 2, radial)
            try:
                rdVec.fvwrite1(8, [0, 0, 0], "G", 1., 1, 1)
                rdVec.fvwrite2(8, np.zeros((3, 1), dtype=int))
                rdVec.fvwrite3c(8, 1, .5, [.125j])
            finally:
                rdVec.fwclose(8)
            path.write_bytes(path.read_bytes()[:-1])
            try:
                header = rdVec.fvopen(8, path, 2, full_header=True)
                for row, expected in zip(header, radial):
                    np.testing.assert_array_equal(row, expected)
                self.assertEqual(rdVec.fvread1(8)[-2:], (1, 1))
                rdVec.fvread2(8, 1)
                with self.assertRaisesRegex(ValueError, "truncated"):
                    rdVec.fvread_band(8, 1)
            finally:
                rdVec.fvclose(8)


if __name__ == "__main__":
    unittest.main()
