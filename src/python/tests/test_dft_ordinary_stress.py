"""Ordinary DFT stress must preserve complex phases, shear and the LAPW boundary terms."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from dftRho.dft_ordinary_stress import PlaneWaves
from dftRho.dft_native_stress import ledger_rows, update_valence
from lapw_radial_energy_policy import searched_energy_derivatives
from dft_stress_step import capture_inputs
from dmft2_step import entries
from dftRho.lapw_dft_vector import vector_parts
from lapw_geometry_response import interstitial_geometry, strain_wronskian_columns
from lapw_potential_response import NativeInterstitialPotential
from response_cleanup import prepare_workspace


class OrdinaryStress(unittest.TestCase):
    def test_complex_shear_diagonal_trace_matches_full_band_matrices(self):
        rng = np.random.default_rng(309)
        labels = np.array([[0, 0, 0], [1, 0, 1], [0, -1, 0], [2, 0, -1]])
        n = len(labels)
        indices = np.triu_indices(n)
        reps = np.unique(labels[indices[0]] - labels[indices[1]], axis=0)
        s = SimpleNamespace(
            pos=np.array([[0.15, 0.25, 0.31], [0.32, 0.04, 0.61]]),
            mult=[2],
            rmt=[1.3],
            timat=np.eye(3, dtype=int)[None],
            tau=np.zeros((1, 3)),
            nat=1,
        )
        basis = np.array([[0.7, 0.2, 0], [0, 1.2, -0.3], [0, 0.1, 0.8]])
        lattice = SimpleNamespace(volume=50.0, momenta=lambda g: g @ basis.T)
        q = lattice.momenta(labels)
        c = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3))
        eps, occupation = np.array([-0.3, 0.1, 0.6]), np.array([0.5, 0.25, 0.01])
        e = np.array([[0.1, 0.24, -0.31], [0.24, 0.2, 0.13], [-0.31, 0.13, -0.13]])
        field = rng.normal(size=len(reps)) + 1j * rng.normal(size=len(reps))
        sphere = SimpleNamespace(rc=SimpleNamespace(rmt=s.rmt[0], lapw=True), triangle=0.17)
        zero = SimpleNamespace(triangle=0.0)
        waves = PlaneWaves(np.ptp(labels, axis=0), s, reps, [field], lattice, [e], True)
        got = waves.trace(
            q, labels, c, occupation, eps, [e], {0: {1: sphere}}, [{0: ({1: zero}, {})}], 50.0
        )[0]
        h, o, _, _ = interstitial_geometry(q, labels, c, s.pos, [1.3, 1.3], 50.0, e, 3, central=False)
        h += strain_wronskian_columns(q, labels, c, s, e, 50.0, [{1: 0.17}], 3)
        v = NativeInterstitialPotential(c, labels, reps, s.timat, s.tau, complex_values=True).action(
            field
        )
        want = [
            occupation @ (h.diagonal() - eps * o.diagonal()).real,
            occupation @ v.diagonal().real,
            0.0,
        ]
        np.testing.assert_allclose(got, want, atol=2e-13, rtol=1e-13)

    def test_last_iteration_inputs_and_external_split_vectors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = "X"
            folder = root / "case"
            folder.mkdir()
            (folder / "X.klist").write_text("first\nsecond\nEND\n")
            (folder / "X.in1").write_text("updated by mixer")
            (root / "before.in1").write_text("used by lapw1")
            for ext in ("scf1", "scf2", "clmcor", "clmval", "clmsum_old", "vsp_old", "vns_old"):
                (folder / ("X." + ext)).write_text(ext)
            (folder / "lapw1.def").write_text(
                f"4, 'X.klist', 'old', 'formatted', 0\n5, 'X.in1', 'old', 'formatted', 0\n"
                f"10, '{root}/X.vector_x', 'unknown', 'unformatted', 9000\n"
            )
            (folder / "_processes_").write_text(f"1 1 1 {root}/X.vector_1\n0 1 0 {root}/X.vector_0\n")
            for i in (0, 1):
                (root / f"X.vector_{i}").write_bytes(bytes([i]))
            snapshot = folder / "snapshot"
            capture_inputs(folder, snapshot, case, False, True, root / "before.in1")
            self.assertEqual((snapshot / "X.in1").read_text(), "used by lapw1")
            self.assertEqual((snapshot / "X.vsp").read_text(), "vsp_old")
            units = entries((snapshot / "lapw1.def").read_text())
            parts = vector_parts(snapshot / units[10], snapshot, snapshot / units[4])
            self.assertEqual(
                [(p.read_bytes(), n) for p, n in parts], [(bytes([0]), 1), (bytes([1]), 1)]
            )

    def test_native_mixer_ledger_and_repeated_publication(self):
        frozen = np.arange(9).reshape(3, 3) / 10
        old = ":FER  : F E R M I - ENERGY = 0.5\n"
        for i, row in enumerate(frozen, 1):
            old += f":STR_VAL{i:03d}:  " + "".join(f"{x:20.12f}" for x in row) + "\n"
        density = np.diag([11., 12., 13.])
        core = np.array([[7., -.323, 0.], [-.323, 6., 0.], [0., 0., 6.]])
        target = np.array([[.002, -.00021, .0007], [-.00021, -.001, .0005], [.0007, .0005, .003]])
        text = update_valence(old, target, density, core)
        self.assertIn(":FER  :", text)
        np.testing.assert_allclose(ledger_rows(text, "FROZEN_VAL"), frozen)
        np.testing.assert_allclose(density - core - ledger_rows(text, "VAL"), target, atol=1e-12)
        self.assertEqual(text, update_valence(text, target, density, core))

    def test_native_input_with_no_radial_search(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            arg = dict(complex_vectors=False, library=None, scalar_solver="wien2k24",
                       snapshot_inputs=SimpleNamespace(s=SimpleNamespace(nat=1)))
            in1 = d / "X.in1"
            in1.write_text("WFFIL EF=0.4\n7 8 4\n0.3 1 0\n0 0.3 0.0 CONT 1\n")
            (d / "X.scf1").write_text("fixed energies\n")
            self.assertEqual(searched_energy_derivatives(d, "X", **arg), ({}, []))
            in1.write_text(in1.read_text().replace("0.0 CONT", "0.002 CONT"))
            with self.assertRaisesRegex(ValueError, "no successful"):
                searched_energy_derivatives(d, "X", **arg)

    def test_workspace_reuse_preserves_history_and_separates_dmft(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()
            archive = folder / "X.dft_response_runs" / "older-measurement"
            archive.mkdir(parents=True)
            (archive / "report.json").write_text("completed")
            work = prepare_workspace("X", folder, {}, "first", dft=True)
            self.assertEqual(work, archive.parent / "current")
            (work / "reference").mkdir()
            (work / "reference" / "X.vector").write_bytes(b"partial")
            (work / "comparison.json").write_text("previous")
            self.assertEqual(work, prepare_workspace("X", folder, {}, "second", dft=True))
            self.assertFalse((work / "reference").exists())
            self.assertFalse((work / "comparison.json").exists())
            self.assertEqual((archive / "report.json").read_text(), "completed")
            self.assertNotEqual(work, prepare_workspace("X", folder, {}, "dmft"))
