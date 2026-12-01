"""Compare local segment updates with the native full-trace reference.

Build ctqmc first, then run python3 tests/test_segment_updates.py from its
source directory. CTQMC_EXE may point to a different native solver.
"""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


def write_inputs(directory, keep_double):
    # One orbital, two spin flavors. Removing the doubly occupied state
    # leaves three scalar states but breaks completeness of the Fock basis.
    states = [0, 1, 2, 3] if keep_double else [0, 1, 2]
    cix = ["# single orbital", "# sites states baths max_block",
           f"1 {len(states)} 2 1", "# baths", "0 1 0 0", "1 1 0 1",
           "# orbital energy", "0", "# atomic states"]
    matrices = []
    for state in states:
        occupancy = (state & 1) + (state >> 1)
        sz = ((state & 1) - (state >> 1)) / 2
        targets = []
        for flavor in range(2):
            bit = 1 << flavor
            target = state | bit
            if state & bit or target not in states:
                targets.append(0)
                matrices.append(f"{state+1} 0 0 0")
            else:
                targets.append(target+1)
                sign = -1 if flavor == 1 and state & 1 else 1
                matrices.append(f"{state+1} {target+1} 1 1 {sign}")
        cix.append(f"{state+1} {occupancy} 0 {sz} 1 {targets[0]} {targets[1]} 0 0")
    cix.extend(["# creation matrices", *matrices, "HB1", "# operator count", "1", "# occupation"])
    cix.extend(f"{s+1} 1 1 {(s & 1) + (s >> 1)}" for s in states)
    (directory / "atom.cix").write_text("\n".join(cix) + "\n")

    beta = 8
    with (directory / "Delta.inp").open("w") as out:
        for n in range(256):
            w = (2*n+1)*math.pi/beta
            print(w, 0, -0.6/(1+w), file=out)
    (directory / "PARAMS").write_text(
        "cix atom.cix\nDelta Delta.inp\nGf Gf.out\nSig Sig.out\n"
        "beta 8\nU 2\nmu 0.9\nmode GH\nSegment 1\nsvd_lmax 0\n"
        "M 24000\nwarmup 0\nnom 40\nNcout 24000\ntsample 20\n"
        "GlobalFlip 0\niseed 761\n"
    )
    # One spin crosses the beta boundary. The other spin starts empty, so
    # both boundary occupations have to be traced until its first insertion.
    (directory / "status.000").write_text("# status\n2\n1\n6.0 1.0 0 0\n0\n")


class SegmentUpdates(unittest.TestCase):
    def compare(self, keep_double):
        default = Path(__file__).resolve().parents[1] / "ctqmc"
        binary = Path(os.environ.get("CTQMC_EXE", default)).resolve()
        if not binary.is_file():
            self.skipTest(f"build ctqmc first or set CTQMC_EXE ({binary})")
        with tempfile.TemporaryDirectory() as tmp:
            outputs = []
            for reference in (True, False):
                work = Path(tmp) / ("full" if reference else "default")
                work.mkdir()
                write_inputs(work, keep_double)
                env = dict(os.environ, CTQMC_REFERENCE_SEGMENT=str(int(reference)))
                result = subprocess.run([str(binary), "PARAMS"], cwd=work, env=env,
                                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        text=True, timeout=120)
                self.assertEqual(result.returncode, 0, result.stdout)
                log = result.stdout
                for path in work.glob("nohup_imp.out*"):
                    log += path.read_text()
                expected = "full atomic trace" if reference or not keep_double else "local action with full-trace fallback"
                self.assertIn("Segment trial trace: " + expected, log)
                outputs.append(work)
            full, default = outputs
            for name in ("status.000", "histogram.dat", "Probability.dat", "Gf.out", "Sig.out"):
                with self.subTest(output=name):
                    a, b = (p.joinpath(name).read_bytes() for p in (full, default))
                    self.assertTrue(a)
                    self.assertTrue(a == b, f"{name} differs from the full trace")
            self.assertNotEqual((default / "status.000").read_text(), "# status\n2\n1\n6.0 1.0 0 0\n0\n")

    def test_complete_fock_basis(self):
        self.compare(True)

    def test_truncated_scalar_basis(self):
        self.compare(False)


if __name__ == "__main__":
    unittest.main()

