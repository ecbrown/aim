# Copyright (C) 2026 Eric Brown
"""Synthetic tests for the native DIRAC MP2-to-WFX matrix comparison."""

from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest

try:
    import h5py
    import numpy as np
    from dirac_mp2_state import verify_mp2_state
except ImportError:
    h5py = None
    np = None


@unittest.skipIf(h5py is None, "HDF5 dependencies are not installed")
class Mp2StateMatrixTest(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.checkpoint = self.root / "native.h5"
        self.wfx = self.root / "selected.wfx"
        self.correlated = np.asarray([[1.4, 0.15], [0.15, 0.6]], dtype=np.float64)
        self.reference = np.asarray([[1.0, 0.0], [0.0, 1.0]], dtype=np.float64)
        self.c1_map = [2, 1]
        self._write_checkpoint()

    def tearDown(self):
        self.temporary.cleanup()

    def _write_checkpoint(self):
        with h5py.File(self.checkpoint, "w") as native:
            mbpt = native.create_group("result/wavefunctions/mbpt")
            mbpt["method"] = "MP2"
            density = mbpt.create_group("mp2_density")
            basis = native.create_group("result/wavefunctions/scf/mobasis")
            basis["mobasis_id"] = 7
            basis["mo_index_C1"] = self.c1_map
            basis["occupations_C1"] = [1.0, 0.0]
            density["n_mo"] = 2
            density["n_fsym"] = 2
            density["nz"] = 1
            density["reference_density_added"] = 1
            density["density_kind"] = "MP2 unrelaxed total spinor 1-RDM"
            density["matrix_layout"] = "Fortran DMO(i,j,k); scalar k=IPQTOQ(1,0); full size"
            density["basis_group"] = "/result/wavefunctions/scf/mobasis"
            density["basis_mobasis_id"] = 7
            density["reference_electrons"] = 2.0
            density["density_trace"] = 2.0
            density["density_mo"] = self.correlated.ravel(order="F")
            # A distinct same-trace reference matrix must never stand in for the correlated DMO.
            density["reference_density_mo"] = self.reference.ravel(order="F")

    def _spinor(self, pair_density):
        reordered = pair_density[np.ix_(np.asarray(self.c1_map) - 1,
                                        np.asarray(self.c1_map) - 1)]
        matrix = np.zeros((4, 4), dtype=np.complex128)
        matrix[0::2, 0::2] = reordered / 2.0
        matrix[1::2, 1::2] = reordered / 2.0
        return matrix

    def _write_wfx(self, pair_density):
        matrix = self._spinor(pair_density)
        provenance = {
            "wfx_state": 1,
            "kind": "MP2_UNRELAXED",
            "reference_electrons": 2,
            "electron_count": 2,
            "density_trace": 2.0,
            "basis_mobasis_id": 7,
            "c1_column_to_native_mo": self.c1_map,
        }
        reals = " ".join(f"{value:.17g}" for value in matrix.real.ravel(order="C"))
        imags = " ".join(f"{value:.17g}" for value in matrix.imag.ravel(order="C"))
        self.wfx.write_text(
            "<Number of Electrons>2</Number of Electrons>\n"
            "<Kramers State Specific Spinor 1-RDMs>\n"
            "<KRDM Block>\n1 MP2_UNRELAXED 4\n"
            f"<Real Part>{reals}</Real Part>\n<Imag Part>{imags}</Imag Part>\n"
            "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
            "<MP2 Unrelaxed Density Provenance>"
            f"{json.dumps(provenance)}"
            "</MP2 Unrelaxed Density Provenance>\n",
            encoding="utf-8",
        )

    def test_native_c1_column_map_reorders_both_dmo_indices(self):
        self._write_wfx(self.correlated)
        result = verify_mp2_state(self.checkpoint, self.wfx)
        self.assertEqual(result["native"]["native_c1_map"], [2, 1])
        self.assertEqual(result["matrix"]["max_abs_difference"], 0.0)

    def test_same_trace_reference_matrix_cannot_replace_correlated_mp2_dmo(self):
        self.assertEqual(float(np.trace(self.correlated)), float(np.trace(self.reference)))
        self._write_wfx(self.reference)
        with self.assertRaisesRegex(ValueError, "does not match the native MP2 matrix"):
            verify_mp2_state(self.checkpoint, self.wfx)

    def test_missing_or_nonfinite_provenance_trace_fails_closed(self):
        self._write_wfx(self.correlated)
        original = self.wfx.read_text(encoding="utf-8")
        for replacement in ('"density_trace": NaN, ', ''):
            with self.subTest(replacement=replacement):
                self.wfx.write_text(original.replace('"density_trace": 2.0, ', replacement),
                                    encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "does not match the native MP2 matrix"):
                    verify_mp2_state(self.checkpoint, self.wfx)


if __name__ == "__main__":
    unittest.main()
