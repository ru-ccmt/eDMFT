"""Snapshot policy, lifecycle and stale-state rejection controls."""

from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import unittest
import struct
import numpy as np
from lapw_valence_state import load_native_valence_state, _lapw2_density_lmax, _prepare_snapshot, scalar_angular_cutoffs
from frozen_sigma_response import Metadata
from lapw_potential_core_state import fingerprint_files
from test_frozen_sigma_tangent import complex_model


class ValenceStateTests(unittest.TestCase):
    def test_real_overlap_requires_inversion_about_the_wien_origin(self):
        from lapw_valence_state import _inversion_at_origin
        s = SimpleNamespace(lattyp="H", a=4.66, b=4.66, c=7.48,
            alpha=90.0, beta=90.0, gamma=120.0,
            timat=np.array([np.eye(3), -np.eye(3)]), tau=np.zeros((2, 3)),
            pos=np.array([[.33333333,.66666667,.25],[.666666663333333,.333333336666667,.75]]),
            mult=[2])
        self.assertTrue(_inversion_at_origin(s))
        s.pos[1, 2] += 1e-4
        self.assertFalse(_inversion_at_origin(s))
        s.pos[1, 2] -= 1e-4
        s.tau[1, 2] = 0.5
        self.assertFalse(_inversion_at_origin(s))

    def _files(self, path):
        names = [
            "case" + s
            for s in [
                ".struct",
                ".indmfl",
                ".vector",
                ".vsp",
                ".vns",
                ".clmval",
                ".in1",
            ]
        ]
        names += [
            "projectorw.dat",
            "response.meta",
            "response.k00000001.bin",
            "native.k00000001.bin",
            "native.ham.k00000001.bin",
        ]
        for name in names:
            (path / name).write_bytes(b"policy-test placeholder")
        return {name: path / name for name in names}

    def test_scalar_cutoffs_use_active_input_within_vector_capacity(self):
        headers = [np.zeros(13), np.zeros(13)]
        with TemporaryDirectory() as d:
            for suffix, dftks in [(".in1", False), (".in1c", True)]:
                path = Path(d) / ("case" + suffix)
                for requested, expected in [(6, 6), (8, 8), (10, 10), (12, 12), (20, 12), (0, 12), (-1, 12)]:
                    with self.subTest(suffix=suffix, requested=requested):
                        path.write_text(f"WFFIL\n 7.0 {requested} 4\n")
                        self.assertEqual(scalar_angular_cutoffs(path, headers, dftks=dftks), (expected, 4))
                path.write_text("WFFIL\n 7.0 20 6\n")
                self.assertEqual(scalar_angular_cutoffs(path, [np.zeros(11)], dftks=dftks),
                                 (10, 4 if dftks else 6))
            with self.assertRaisesRegex(ValueError, "radial energy headers"):
                scalar_angular_cutoffs(path, [np.zeros(13), np.zeros(9)], dftks=True)
            path.write_text("WFFIL\n 7.0 6 0\n")
            self.assertEqual(scalar_angular_cutoffs(path, headers, dftks=True), (6, 2))
            with self.assertRaisesRegex(ValueError, "nonspherical"):
                scalar_angular_cutoffs(path, headers, dftks=False)

    def test_frozen_density_cutoff_metadata(self):
        # Minimal scalar impurity, one orbital and frequency. All Fortran
        # arrays are one element, including the two symmetrizer matrices.
        with TemporaryDirectory() as d:
            path = Path(d) / "response.meta"
            for version, cutoff in [(2, 8), (3, 6), (3, 8), (3, 10), (3, 12)]:
                with self.subTest(version=version, cutoff=cutoff):
                    payload = (b"EDMRSP01" + struct.pack("<6i", version, 1, 1, 1, 1, 1)
                               + struct.pack("<4d", 0.0, 0.1, 0.3, 1.0)
                               + struct.pack("<5i", 1, 1, 1, 1, 1) + bytes(5 * 16))
                    path.write_bytes(payload + (struct.pack("<i", cutoff) if version == 3 else b""))
                    self.assertEqual(Metadata.read(path).density_lmax, cutoff)
            path.write_bytes(payload)
            with self.assertRaisesRegex(ValueError, "truncated metadata"):
                Metadata.read(path)
            path.write_bytes(payload + struct.pack("<i", -1))
            with self.assertRaisesRegex(ValueError, "negative density angular cutoff"):
                Metadata.read(path)
            path.write_bytes(payload + struct.pack("<2i", 12, 42))
            with self.assertRaisesRegex(ValueError, "trailing metadata"):
                Metadata.read(path)

    def test_external_lapw2_cap_from_native_diagnostic(self):
        with TemporaryDirectory() as d:
            scf2 = Path(d) / "case.scf2"
            self.assertEqual(_lapw2_density_lmax(scf2, 12), 12)
            scf2.write_text(":FER  : F E R M I - ENERGY= 0.12\n")
            self.assertEqual(_lapw2_density_lmax(scf2, 6), 6)
            scf2.write_text(":WARN    LMAX2 too small in lapw2 as compared to lapw1. "
                            "Recompile with larger LMAX2 in module.F. LMAX2N truncated to 10\n")
            self.assertEqual(_lapw2_density_lmax(scf2, 12), 10)
            with self.assertRaisesRegex(ValueError, "inconsistent LAPW2"):
                _lapw2_density_lmax(scf2, 6)

    def test_centered_monoclinic_vector_k_header(self):
        from lapw_native_snapshot import vector_k_from_matrix_header

        k = np.array([.25, .5, .75])
        monoclinic = SimpleNamespace(lattyp="CXZ", gamma=90.693)
        # Recorded in Ta2NiSe5M.vector for this EDMFTOV1 header.
        np.testing.assert_array_equal(vector_k_from_matrix_header(k, monoclinic), [1., .5, .5])
        for kind, gamma in [("CXZ", 90.0), ("CXZ", 90.001), ("P", 90.693),
                            ("H", 120.), ("F", 90.), ("R", 120.)]:
            with self.subTest(kind=kind, gamma=gamma):
                structure = SimpleNamespace(lattyp=kind, gamma=gamma)
                np.testing.assert_array_equal(vector_k_from_matrix_header(k, structure), k)

    def test_native_matrix_reader_endian_and_length(self):
        from lapw_native_snapshot import read_basis_matrix

        rng = np.random.default_rng(42)
        m = rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5))
        m = (m + m.conj().T) / 2
        labels = np.arange(15).reshape(3, 5)
        k = np.array([0.1, 0.2, 0.3])
        packed = np.concatenate([m[: j + 1, j] for j in range(5)])
        with TemporaryDirectory() as d:
            p = Path(d) / "matrix.bin"
            for endian in ["<", ">"]:
                with p.open("wb") as f:
                    f.write(b"EDMFTHV1")
                    np.array([0x01020304], endian + "i4").tofile(f)
                    np.array([1, 7, 0, 5, 2, 2, 1, 1], endian + "i4").tofile(f)
                    np.array(k, endian + "f8").tofile(f)
                    np.array(labels, endian + "i4").ravel(order="F").tofile(f)
                    np.array(packed, endian + "c16").tofile(f)
                actual = read_basis_matrix(p, b"EDMFTHV1")
                np.testing.assert_array_equal(actual.matrix, m)
                np.testing.assert_array_equal(actual.labels, labels)
                np.testing.assert_array_equal(actual.reciprocal_k, k)
                self.assertEqual((actual.kpoint, actual.nlo), (7, 2))
                with self.assertRaises(ValueError):
                    read_basis_matrix(p, b"EDMFTOV1")
                with p.open("ab") as f:
                    f.write(b"x")
                with self.assertRaisesRegex(ValueError, "length"):
                    read_basis_matrix(p, b"EDMFTHV1")

    def test_explicit_policy_and_missing_snapshot(self):
        with TemporaryDirectory() as d:
            for kwargs, error in [
                (
                    {"energy_policy": "automatic", "complex_vectors": False},
                    NotImplementedError,
                ),
                ({"energy_policy": "fixed", "complex_vectors": None}, ValueError),
                ({"energy_policy": "fixed", "complex_vectors": False}, ValueError),
            ]:
                with self.assertRaises(error):
                    load_native_valence_state(
                        d, "case", matrix_quadrature="wien2k24", **kwargs
                    )

    def test_fingerprint_check_precedes_any_native_preparation(self):
        with TemporaryDirectory() as d:
            p = Path(d)
            paths = self._files(p)
            expected = fingerprint_files(paths)
            (p / "case.vsp").write_bytes(b"changed potential")
            with patch("lapw_valence_state._prepare_snapshot") as prepare:
                with self.assertRaisesRegex(ValueError, "fingerprints"):
                    load_native_valence_state(
                        p,
                        "case",
                        complex_vectors=False,
                        energy_policy="fixed",
                        matrix_quadrature="wien2k24",
                        expected_fingerprints=expected,
                    )
                prepare.assert_not_called()

    def test_preparation_failure_releases_all_contexts(self):
        closed = []

        def fail(*args, **kwargs):
            args[-1].callback(lambda: closed.append(True))
            raise ValueError("deliberate downstream failure")

        with TemporaryDirectory() as d:
            self._files(Path(d))
            with patch("lapw_valence_state._prepare_snapshot", side_effect=fail):
                with self.assertRaisesRegex(ValueError, "downstream"):
                    load_native_valence_state(
                        d,
                        "case",
                        complex_vectors=False,
                        energy_policy="fixed",
                        matrix_quadrature="wien2k24",
                    )
        self.assertEqual(closed, [True])

    def test_stale_global_normalization_is_rejected(self):
        # Exported normalized overlaps remain mutually consistent with X;
        # only X's dependence on the global raw-overlap sum is deliberately stale.
        m = complex_model()
        m.meta.normalization = m.meta.normalization * 1.03
        m.X = m.meta.normalization.copy()
        given = m.apply_x(m.raw, m.X)
        records = [
            SimpleNamespace(
                energies=e,
                coefficients=np.eye(5)[:, :, None],
                labels=np.zeros((3, 5), int),
                nlo=0,
                projector=given[k],
            )
            for k, e in enumerate(m.eps)
        ]
        with patch(
            "lapw_valence_state._snapshot_inputs",
            return_value=SimpleNamespace(s=None, nlo_total=0),
        ), patch(
            "lapw_valence_state.CachedFrozenSigmaResponse.from_export",
            return_value=(m, records),
        ):
            from contextlib import ExitStack

            with ExitStack() as stack, self.assertRaisesRegex(
                ValueError, "normalization is stale"
            ):
                _prepare_snapshot(
                    "case",
                    Path("/does-not-need-to-exist"),
                    5,
                    False,
                    None,
                    False,
                    stack,
                )


if __name__ == "__main__":
    unittest.main()
