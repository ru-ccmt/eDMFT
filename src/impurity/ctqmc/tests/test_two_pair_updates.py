"""Native solver checks for joint two-pair moves.

Build ctqmc and tests/two_pair_matrices.cc first; see TWO_PAIR_UPDATES.md.
CTQMC_EXE, CTQMC_MATRIX_TEST_EXE and CTQMC_BASELINE_EXE override binaries.
All solver runs use temporary directories and check each accepted joint move
against independent signed-trace, inverse, and configuration-sign evaluation.
"""
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

import numpy as np

from test_segment_updates import write_inputs


SOURCE = Path(__file__).resolve().parents[1]


def write_coupled_inputs(directory):
    """Two bath blocks and a quartet interaction with zero pair-only traces."""
    annihilation = []
    for orbital in range(4):
        matrix = np.zeros((16, 16))
        for state in range(16):
            if state & (1 << orbital):
                matrix[state ^ (1 << orbital), state] = (-1)**(
                    (state & ((1 << orbital)-1)).bit_count())
        annihilation.append(matrix)
    x = annihilation[0].T @ annihilation[1]
    y = annihilation[2].T @ annihilation[3]
    hamiltonian = .6*(x @ y + (x @ y).T)
    sectors, energies, vectors = [], [], []
    for number in range(5):
        indices = [state for state in range(16) if state.bit_count() == number]
        e, v = np.linalg.eigh(hamiltonian[np.ix_(indices, indices)])
        sectors.append(indices)
        energies.append(e)
        vectors.append(v)
    cix = ["# quartet interaction fixture", "# sites blocks baths max_size",
           "1 5 2 6", "# baths", "0 2 0 1 1 2 0", "1 2 3 4 4 5 1",
           "# energies", "0 0 0 0 0 0", "# sectors"]
    matrices = []
    for number, indices in enumerate(sectors):
        target = number+2 if number < 4 else 0
        cix.append(" ".join(map(str, [number+1, number, 0, 0, len(indices),
                                      *([target]*4), *energies[number],
                                      *([0]*len(indices))])))
        for orbital in range(4):
            if not target:
                matrices.append(f"{number+1} 0 0 0")
            else:
                op = (vectors[number+1].T @
                      annihilation[orbital].T[np.ix_(sectors[number+1], indices)] @
                      vectors[number])
                matrices.append(" ".join(map(str, [number+1, target, len(indices),
                                                    len(sectors[number+1]), *op.T.flat])))
    cix.extend(["# creation operators", *matrices, "HB1", "# number of operators", "1", "# N"])
    # The first HF_M operator is the density matrix for each bath entry.
    entries = [(0,0), (0,1), (1,1), (2,2), (2,3), (3,3)]
    for number, indices in enumerate(sectors):
        for a,b in entries:
            density = annihilation[a].T @ annihilation[b]
            density = .5*(density+density.T)
            op = vectors[number].T @ density[np.ix_(indices,indices)] @ vectors[number]
            cix.append(" ".join(map(str, [number+1, len(indices), len(indices), *op.T.flat])))
    # Complete HB1 reference, including the mapping to the untruncated basis.
    cix.extend(["", "1 5 2 6", "# state old_state N K Sz size"])
    for number, indices in enumerate(sectors):
        target = number+2 if number < 4 else 0
        cix.append(" ".join(map(str, [number+1, number+1, number, 0, 0, len(indices),
                                      *([target]*4), *energies[number], *([0]*len(indices))])))
    cix.extend(["# creation operators", *matrices])
    (directory / "atom.cix").write_text("\n".join(cix)+"\n")
    with (directory / "Delta.inp").open("w") as out:
        for n in range(256):
            w = (2*n+1)*math.pi/8
            values = [v/(1j*w-.2) for v in (.5, .08, .6, .55, .1, .65)]
            print(w, *(part for value in values for part in (value.real, value.imag)), file=out)
    (directory / "PARAMS").write_text(
        "cix atom.cix\nDelta Delta.inp\nGf Gf.out\nSig Sig.out\n"
        "beta 8\nU 0\nmu 0.1\nmode GH\nSegment 0\nsvd_lmax 0\n"
        "M 12000\nwarmup 500\nnom 256\nNcout 12000\ntsample 20\n"
        "GlobalFlip 0\niseed 831\nTwoKinks 0.35\n")
    # Each block alone has zero local trace. Together they have finite weight.
    (directory / "status.000").write_text("# quartet checkpoint\n2\n1\n.1 .25 0 1\n1\n.4 .7 0 1\n")


class TwoPairUpdates(unittest.TestCase):
    def setUp(self):
        self.binary = Path(os.environ.get("CTQMC_EXE", SOURCE / "ctqmc")).resolve()
        if not self.binary.is_file():
            self.skipTest(f"build ctqmc first ({self.binary})")
        tmp = tempfile.TemporaryDirectory(prefix="ctqmc-two-pair-")
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)

    def run_solver(self, directory, binary=None, verify=True):
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   CTQMC_VERIFY_TWO_PAIRS=str(int(verify)))
        run = subprocess.run([str(binary or self.binary), "PARAMS"], cwd=directory,
                             env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, timeout=120)
        log = run.stdout
        for path in directory.glob("nohup_imp.out*"):
            log += path.read_text()
        self.assertEqual(run.returncode, 0, log[-8000:])
        self.assertNotIn("ERROR", log)
        for name in ("Gf.out", "Sig.out", "Probability.dat"):
            self.assertTrue(np.isfinite(np.loadtxt(directory / name)).all(), name)
        return log

    def assert_moves(self, log):
        match = re.search(r"Two-pair accepted: insert_same=(\d+) insert_cross=(\d+) "
                          r"remove_same=(\d+) remove_cross=(\d+) empty_removals=(\d+)", log)
        self.assertIsNotNone(match, log)
        self.assertTrue(all(int(value)>0 for value in match.groups()), match.group())
        self.assertIn("Two-pair verification passed", log)

    def test_matsubara_updates(self):
        write_inputs(self.directory, True)
        p = self.directory / "PARAMS"
        p.write_text(p.read_text()+"TwoKinks 0.35\n")
        log = self.run_solver(self.directory)
        self.assert_moves(log)
        self.assertIn("general matrix trace (Segment=0)", log)

    def test_svd_updates(self):
        write_inputs(self.directory, True)
        p = self.directory / "PARAMS"
        p.write_text(p.read_text().replace("svd_lmax 0", "svd_lmax 12")+
                     "TwoKinks 0.35\nsvd_Ntau 100\nsvd_Nw 100\n")
        self.assert_moves(self.run_solver(self.directory))

    def test_hb2_svd_estimator(self):
        write_inputs(self.directory, True)
        cix = self.directory / "atom.cix"
        cix.write_text(cix.read_text().replace(
            "HB1\n", "HB2\n# interaction tensor\n0 1 1 0 2\n1 0 0 1 2\n"))
        p = self.directory / "PARAMS"
        p.write_text(p.read_text().replace("mode GH", "mode SH")
                     .replace("svd_lmax 0", "svd_lmax 12")+
                     "TwoKinks 0.35\nsvd_Ntau 100\nsvd_Nw 100\n")
        log = self.run_solver(self.directory)
        self.assertIn("Have HB2", log)
        self.assertIn("mode=SH", log)
        self.assert_moves(log)

    def test_matsubara_vertex_cache(self):
        write_inputs(self.directory, True)
        p = self.directory / "PARAMS"
        p.write_text(p.read_text()+"TwoKinks 0.35\nSampleVertex 50\nnomv 4\nnOm 2\n")
        self.assert_moves(self.run_solver(self.directory))
        self.assertTrue((self.directory / "tvertex.dat").is_file())

    def test_coupled_blocks_and_quartet_restart(self):
        write_coupled_inputs(self.directory)
        log = self.run_solver(self.directory)
        self.assertIn("Old status retrieved with sign=", log)
        match = re.search(r"insert_cross=(\d+).*remove_cross=(\d+)", log)
        self.assertIsNotNone(match, log)
        self.assertTrue(all(int(n)>0 for n in match.groups()))
        match = re.search(r"zero-trace intermediates=(\d+)", log)
        self.assertIsNotNone(match, log)
        self.assertGreater(int(match[1]), 0)
        # Reload the newly generated checkpoint and continue with its full sign.
        self.assertIn("verification passed", self.run_solver(self.directory))

    def test_quartet_restart_with_two_pair_moves_disabled(self):
        write_coupled_inputs(self.directory)
        p = self.directory / "PARAMS"
        p.write_text(p.read_text().replace("TwoKinks 0.35", "TwoKinks 0"))
        log = self.run_solver(self.directory)
        self.assertIn("Old status retrieved with sign=", log)
        self.assertNotIn("Two-pair accepted:", log)

    def test_disabled_matches_baseline(self):
        baseline = os.environ.get("CTQMC_BASELINE_EXE")
        if not baseline:
            self.skipTest("set CTQMC_BASELINE_EXE to compare with the pre-change solver")
        for name in ("old", "new"):
            work = self.directory / name
            work.mkdir()
            write_inputs(work, True)
            p = work / "PARAMS"
            p.write_text(p.read_text().replace("Segment 1", "Segment 0"))
            self.run_solver(work, Path(baseline) if name=="old" else self.binary, verify=False)
        for name in ("status.000", "histogram.dat", "Probability.dat", "Gf.out", "Sig.out"):
            with self.subTest(output=name):
                old, new = (self.directory / tag / name for tag in ("old", "new"))
                if name in ("Gf.out", "Sig.out"):
                    # Sanitizer/optimization builds can differ in last bits.
                    np.testing.assert_allclose(np.loadtxt(old), np.loadtxt(new),
                                               rtol=1e-10, atol=1e-10)
                else:
                    self.assertEqual(old.read_bytes(), new.read_bytes())

    def test_half_filled_noninteracting_density(self):
        write_inputs(self.directory, True)
        (self.directory / "status.000").unlink()
        p = self.directory / "PARAMS"
        p.write_text(p.read_text().replace("U 2", "U 0").replace("mu 0.9", "mu 0")
                     .replace("M 24000", "M 160000").replace("warmup 0", "warmup 5000")+
                     "TwoKinks 0.35\n")
        self.run_solver(self.directory)
        probabilities = np.loadtxt(self.directory / "Probability.dat")[:, 2]
        density = probabilities[1]+probabilities[2]+2*probabilities[3]
        self.assertAlmostEqual(density, 1., delta=.05)
        self.assertTrue(np.all(abs(probabilities-.25)<.045), probabilities)

    def test_invalid_probability(self):
        write_inputs(self.directory, True)
        original = (self.directory / "PARAMS").read_text()
        for value in ("-0.1", "1", "1.1"):
            (self.directory / "PARAMS").write_text(original+f"TwoKinks {value}\n")
            run = subprocess.run([str(self.binary), "PARAMS"], cwd=self.directory,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 text=True, timeout=30)
            self.assertNotEqual(run.returncode, 0, run.stdout)
            self.assertIn("0 <= TwoKinks < 1", run.stdout)

    def test_native_matrix_regressions(self):
        binary = Path(os.environ.get("CTQMC_MATRIX_TEST_EXE", SOURCE / "two_pair_matrices"))
        if not binary.is_file():
            self.skipTest("build tests/two_pair_matrices.cc first")
        run = subprocess.run([str(binary)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, timeout=60)
        self.assertEqual(run.returncode, 0, run.stdout)
        self.assertIn("PASS:", run.stdout)

    def test_assumed_sign_variant(self):
        binary = Path(os.environ.get("CTQMC_AS_EXE", SOURCE / "ctqmcf")).resolve()
        if not binary.is_file():
            self.skipTest("build ctqmcf or set CTQMC_AS_EXE")
        write_inputs(self.directory, True)
        p = self.directory / "PARAMS"
        p.write_text(p.read_text()+"TwoKinks 0.35\n")
        self.assert_moves(self.run_solver(self.directory, binary))
        write_coupled_inputs(self.directory)
        run = subprocess.run([str(binary), "PARAMS"], cwd=self.directory,
                             env=dict(os.environ, CTQMC_VERIFY_TWO_PAIRS="1", OPENBLAS_NUM_THREADS="1"),
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("ignores negative weights; use ctqmc", run.stdout)


if __name__ == "__main__":
    unittest.main()
