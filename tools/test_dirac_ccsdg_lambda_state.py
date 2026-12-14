#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Focused tests for the independent CCSDG Lambda native-density verifier."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from dirac_ccsdg_lambda_state import verify_ccsdg_lambda_state


_KIND = "CCSDG_LAMBDA_UNRELAXED"
_BASIS_ORDER = (
    "DIRAC quaternion MO order: irrep-major Kramers pairs\n"
    "Spinor index 2p-1 is unbarred; 2p is barred\n"
    "Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded"
)


def _wfx_text(matrix: np.ndarray, selected_kind: str = _KIND) -> str:
    dimension = matrix.shape[0]
    provenance = "4 0 4.0 1.0e-13 1.0e-12 2.0e-13 1.0e-12 3 4"
    real = " ".join(f"{x:.17E}" for x in matrix.real.ravel(order="C"))
    imag = " ".join(f"{x:.17E}" for x in matrix.imag.ravel(order="C"))
    return f"""<Number of Electrons>
4
</Number of Electrons>
<Model>
4C-DHF
</Model>
<Kramers Spinor Count>
{dimension}
</Kramers Spinor Count>
<Kramers Pair Spinor Count>
{dimension // 2}
</Kramers Pair Spinor Count>
<CCSDG Density Provenance>
{_KIND}
{provenance}
</CCSDG Density Provenance>
<CCSDG Density Basis Order>
{_BASIS_ORDER}
</CCSDG Density Basis Order>
<Kramers State Specific Spinor 1-RDMs>
<KRDM Block>
1 {_KIND if selected_kind == _KIND else selected_kind} {dimension}
<Real Part>
{real}
</Real Part>
<Imag Part>
{imag}
</Imag Part>
</KRDM Block>
</Kramers State Specific Spinor 1-RDMs>
"""


def _write_case(directory: Path) -> tuple[Path, Path, np.ndarray, np.ndarray]:
    checkpoint = directory / "checkpoint.h5"
    wfx = directory / "selected.wfx"
    n_mo = 5
    n_spinors = 2 * n_mo

    # C1 pairs map to deliberately shuffled native pairs. C1 slots 1 and 3 are
    # positronic; the other three are retained in the exported electron block.
    c1_to_native = np.asarray([3, 5, 1, 4, 2], dtype=np.int64)
    shell_id = np.asarray([-1, -2, 0, -2, 0], dtype=np.int64)
    occupations = np.asarray([1.0, 0.0, 1.0, 0.0, 0.0], dtype=np.float64)
    electron_c1 = np.flatnonzero(shell_id != -2)
    source_pairs = c1_to_native[electron_c1] - 1
    source_spinors = np.column_stack((2 * source_pairs, 2 * source_pairs + 1)).reshape(-1)

    electron_density = np.diag([1.0, 1.0, 0.9, 0.9, 0.1, 0.1]).astype(np.complex128)
    electron_density[0, 2] = 0.025 + 0.01j
    electron_density[2, 0] = electron_density[0, 2].conjugate()
    electron_density[1, 4] = -0.015 + 0.005j
    electron_density[4, 1] = electron_density[1, 4].conjugate()
    native_density = np.zeros((n_spinors, n_spinors), dtype=np.complex128)
    native_density[np.ix_(source_spinors, source_spinors)] = electron_density
    selected_wfx = native_density[np.ix_(source_spinors, source_spinors)]
    scf_reference = np.diag(np.repeat(occupations[electron_c1], 2))

    with h5py.File(checkpoint, "w") as native:
        density = native.create_group("result/wavefunctions/ccsdg")
        basis = native.create_group("result/wavefunctions/scf/mobasis")
        int_fields = {
            "n_mo": 5,
            "n_spinors": 10,
            "n_positronic": 2,
            "n_fsym": 1,
            "n_open_shells": 0,
            "n_electrons_reference": 4,
            "active": 1,
            "n_mo_per_irrep": np.asarray([5], dtype=np.int64),
            "amplitude_converged": 1,
            "lambda_converged": 1,
            "lambda_export_requested": 1,
            "lambda_export_attempted": 1,
            "lambda_export_refined": 1,
            "amplitude_iterations": 3,
            "lambda_iterations": 4,
        }
        for key, value in int_fields.items():
            density.create_dataset(key, data=value)
        for key, value in {
            "density_kind": _KIND,
            "density_basis": "DIRAC Kramers-spinor MO basis (quaternion-expanded)",
            "orbital_order": (
                "DIRAC MO order: irrep-major Kramers pairs; "
                "unbarred then barred spinors per pair"
            ),
        }.items():
            density.create_dataset(key, data=np.bytes_(value))
        for key, value in {
            "electron_count": 4.0,
            "electron_count_error": 0.0,
            "hermiticity_residual": 0.0,
            "amplitude_rms": 1.0e-13,
            "amplitude_tolerance": 1.0e-12,
            "lambda_rms": 2.0e-13,
            "lambda_tolerance": 1.0e-12,
        }.items():
            density.create_dataset(key, data=value)
        density.create_dataset("rdm_re", data=native_density.real.ravel(order="C"))
        density.create_dataset("rdm_im", data=native_density.imag.ravel(order="C"))
        basis.create_dataset("mo_index_C1", data=c1_to_native)
        basis.create_dataset("shell_id_C1", data=shell_id)
        basis.create_dataset("occupations_C1", data=occupations)

    wfx.write_text(_wfx_text(selected_wfx), encoding="utf-8")
    return checkpoint, wfx, selected_wfx, scf_reference


class CcsdgLambdaStateTests(unittest.TestCase):
    def test_maps_c1_electron_pairs_to_native_spinors(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            checkpoint, wfx, _, _ = _write_case(Path(temporary))
            result = verify_ccsdg_lambda_state(checkpoint, wfx)

        self.assertEqual(result["status"], "verified")
        self.assertEqual(result["wfx_state"], 1)
        self.assertEqual(result["native"]["native_positronic_pair_count"], 2)
        self.assertEqual(result["native"]["electron_c1_pair_indices_zero_based"], [0, 2, 4])
        self.assertEqual(
            result["native"]["selected_native_spinor_indices_zero_based"],
            [4, 5, 0, 1, 2, 3],
        )
        self.assertEqual(result["native"]["reference_occupation_trace"], 4.0)
        self.assertEqual(result["matrix"]["native_electron_sector_trace"], 4.0)
        self.assertEqual(result["matrix"]["max_abs_difference"], 0.0)

    def test_rejects_same_trace_scf_reference_swapped_for_lambda_density(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            checkpoint, wfx, _, scf_reference = _write_case(Path(temporary))
            # The SCF control has the correct 4-electron trace, but is not the
            # correlated CCSDG Lambda density carried by the checkpoint.
            self.assertEqual(float(np.trace(scf_reference)), 4.0)
            wfx.write_text(_wfx_text(scf_reference), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "does not match the native matrix"):
                verify_ccsdg_lambda_state(checkpoint, wfx)


if __name__ == "__main__":
    unittest.main()
