# Copyright (C) 2026 Eric Brown
"""Strict native-state archive checks for the DIRAC result packer."""

import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch


TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import pack_dirac_wfx_aim as packer
import aim_result_io as rio


def wfx_text(root: int, *, symmetry: int = 17, density_kind: str = packer.COSCI_KIND,
             source_program: str = "PAMGOS") -> str:
    return f"""<Nuclear Names>
He
</Nuclear Names>
<State Ensemble Metadata>
 1
 1  0  {symmetry}  1.000000000000000E+00  -2.000000000000000E+00  COSCI_1u_R{root}
</State Ensemble Metadata>
<State Specific 1-RDMs>
<RDM Block>
 1  CI_UNRELAXED
</RDM Block>
</State Specific 1-RDMs>
<Kramers State Specific Spinor 1-RDMs>
<KRDM Block>
 1  {density_kind}  2
<Real Part>
 1 0 0 1
</Real Part>
<Imag Part>
 0 0 0 0
</Imag Part>
</KRDM Block>
</Kramers State Specific Spinor 1-RDMs>
<COSCI TRDM Density Provenance>
 source_program {source_program}
 density_kind {packer.COSCI_KIND}
 density_type CI_UNRELAXED_DIAGONAL_STANDALONE_COSCI_GOSCIP_1RDM
 operator_order D_pq=bra_I_a_p_dagger_a_q_ket_I
 wfx_state 1
 state_root {root}
 state_symmetry {symmetry}
 symmetry_label 1u
 active_trace 1.0
 active_electrons 1
 full_trace 2.0
 electron_count 2
 checkpoint_energy_hartree -2.0
 paired_output_energy_hartree -2.0
 spin_multiplicity unassigned
</COSCI TRDM Density Provenance>
<End of WFX File>
"""


def cosci_replay(wfx_path: Path, state_root: int) -> dict:
    wfx_digest = hashlib.sha256(wfx_path.read_bytes()).hexdigest()
    state = {"wfx_state": 1, "root": state_root, "symmetry": 17, "kind": packer.COSCI_KIND}
    cosci = {
        "source_program": "PAMGOS",
        "density_kind": packer.COSCI_KIND,
        "density_type": "CI_UNRELAXED_DIAGONAL_STANDALONE_COSCI_GOSCIP_1RDM",
        "operator_order": "D_pq=bra_I_a_p_dagger_a_q_ket_I",
        "symmetry_label": "1u",
        "wfx_state": 1,
        "state_root": state_root,
        "state_symmetry": 17,
        "active_trace": 1.0,
        "active_electrons": 1,
        "full_trace": 2.0,
        "electron_count": 2,
        "checkpoint_energy_hartree": -2.0,
        "paired_output_energy_hartree": -2.0,
        "kind": packer.COSCI_KIND,
        "selected_wfx_state": 1,
        "selected_state_root": state_root,
        "selected_state_symmetry": 17,
        "source_wfx_sha256": wfx_digest,
        "rdm_used_unmodified": True,
        "density_was_renormalized": False,
        "exact_zero_support_restriction": True,
        "negative_occupation_count": 0,
    }
    return {
        "input_title": f"COSCI root {state_root}",
        "wfx": str(wfx_path),
        "wfx_sha256": wfx_digest,
        "density": "standalone COSCI/GOSCIP density",
        "density_representation": "selected_spinor_1rdm",
        "state_1rdm": state,
        "cosci_trdm_density": cosci,
        "j0_evidence": {"definition": "J0 = rho_L + rho_S"},
        "wfx_electrons": 2,
        "n_electrons": 2.0,
        "coordinates_bohr": [[0.0, 0.0, 0.0]],
        "nuclear_charges": [2.0],
        "hamiltonian": "2C-X2C",
        "aim_library": None,
        "library_sha256": None,
        "topology": {
            "status": 0,
            "search_flags": 0,
            "counts_nbrc": [1, 0, 0, 0],
            "euler": 1,
            "failed_local_tests": 0,
            "density_floor": 1.0e-10,
            "critical_points_flat14": [],
            "bond_paths": [],
        },
    }


def source_receipt(checkpoint: Path, wfx_path: Path, root: int) -> dict:
    return {
        "checkpoint_hdf5_path": str(checkpoint),
        "checkpoint_hdf5_sha256": hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        "roots": [{
            "source_root": root,
            "source_symmetry_index": 17,
            "source_symmetry_label": "1u",
            "wfx_sha256": hashlib.sha256(wfx_path.read_bytes()).hexdigest(),
            "wfx_source_program": "PAMGOS",
            "ci_vector_record_sha256": f"{root:x}".rjust(64, "0"),
            "determinant_record_sha256": "2" * 64,
            "hdf5_active_dm1_record_sha256": f"{root + 2:x}".rjust(64, "0"),
            "mdtriv_file_sha256": "4" * 64,
            "selector_verified_by_high_index_group_and_paired_output": True,
            "hdf5_root_energy_hartree": -2.0,
            "paired_dirac_output_energy_hartree": -2.0,
        }],
    }


class StrictCosciStateIdentityTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.wfx = self.root / "selected.wfx"
        self.checkpoint = self.root / "native.h5"
        self.replay_path = self.root / "replay.json"
        self.receipt_path = self.root / "cosci_root_manifest.json"
        self.output = self.root / "packed.json"
        self.checkpoint.write_bytes(b"synthetic native checkpoint fixture")
        self.wfx.write_text(wfx_text(1), encoding="utf-8")
        self.receipt_path.write_text(json.dumps(source_receipt(self.checkpoint, self.wfx, 1)),
                                     encoding="utf-8")

    def tearDown(self):
        self.temporary.cleanup()

    def pack(self, *, state_root=1, expected="COSCI_GOSCIP_UNRELAXED:1:17:1",
             receipt_path=None, native_kind=packer.COSCI_KIND, source_program="PAMGOS"):
        self.wfx.write_text(wfx_text(state_root, density_kind=native_kind, source_program=source_program),
                            encoding="utf-8")
        replay = cosci_replay(self.wfx, state_root)
        self.replay_path.write_text(json.dumps(replay), encoding="utf-8")
        if receipt_path is None:
            receipt = source_receipt(self.checkpoint, self.wfx, state_root)
            self.receipt_path.write_text(json.dumps(receipt), encoding="utf-8")
            receipt_path = self.receipt_path
        with patch("dirac_cosci_state.verify_cosci_state_matrix", return_value={
            "dimension": 2, "max_abs_difference": 0.0,
            "absolute_tolerance": 1.0e-12, "wfx_ordinal": 1,
        }):
            return packer.make_result(
                self.replay_path, exact_state=expected, state_source_receipt=receipt_path,
            )

    def test_same_symmetry_roots_are_distinguished_from_wfx_ordinal(self):
        root1 = self.pack(state_root=1, expected="COSCI_GOSCIP_UNRELAXED:1:17:1")
        self.assertEqual(root1["metadata"]["state_identity"]["native_state"], {
            "root": 1, "symmetry_index": 17, "symmetry_index_role": "source_symmetry_index",
            "wfx_ordinal": 1, "density_kind": packer.COSCI_KIND,
        })
        self.assertEqual(root1["metadata"]["state_identity"]["wfx"]["container_1rdm_kind"],
                         "CI_UNRELAXED")
        self.assertEqual(root1["metadata"]["state_identity"]["wfx"]["kramers_1rdm_kind"],
                         packer.COSCI_KIND)
        self.assertEqual(root1["metadata"]["state_identity"]["source"]["native_1rdm_comparison"]["wfx_ordinal"], 1)

        root2 = self.pack(state_root=2, expected="COSCI_GOSCIP_UNRELAXED:2:17:1")
        self.assertEqual(root2["metadata"]["state_identity"]["native_state"]["root"], 2)
        self.assertEqual(root2["metadata"]["state_identity"]["native_state"]["wfx_ordinal"], 1)

    def test_selector_and_native_receipt_root_swaps_fail_closed(self):
        with self.assertRaisesRegex(ValueError, "selector root"):
            self.pack(state_root=1, expected="COSCI_GOSCIP_UNRELAXED:2:17:1")

        self.wfx.write_text(wfx_text(1), encoding="utf-8")
        wrong_receipt = self.root / "wrong-root-manifest.json"
        wrong_receipt.write_text(json.dumps(source_receipt(self.checkpoint, self.wfx, 2)), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "does not uniquely identify"):
            self.pack(state_root=1, receipt_path=wrong_receipt)

    def test_native_density_kind_and_source_program_mismatches_fail_closed(self):
        with self.assertRaisesRegex(ValueError, "native density kind"):
            self.pack(native_kind="KRCI_GASCIP_UNRELAXED")
        with self.assertRaisesRegex(ValueError, "WFX provenance source_program differs"):
            self.pack(source_program="SY_PAMGOS")

    def test_receipt_checkpoint_digest_mismatch_fails_closed(self):
        bad_receipt = source_receipt(self.checkpoint, self.wfx, 1)
        bad_receipt["checkpoint_hdf5_sha256"] = "0" * 64
        self.receipt_path.write_text(json.dumps(bad_receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "checkpoint SHA-256 differs"):
            self.pack(receipt_path=self.receipt_path)

    def test_native_symmetry_selector_flag_in_fresh_receipts(self):
        receipt = source_receipt(self.checkpoint, self.wfx, 1)
        row = receipt["roots"][0]
        legacy = "selector_verified_by_high_index_group_and_paired_output"
        current = "selector_verified_by_native_symmetry_group_and_paired_output"
        row[current] = row.pop(legacy)
        self.receipt_path.write_text(json.dumps(receipt), encoding="utf-8")
        document = self.pack(receipt_path=self.receipt_path)
        self.assertEqual(document["metadata"]["state_identity"]["native_state"]["root"], 1)

        row[current] = False
        row[legacy] = True
        self.receipt_path.write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "selector verification flag"):
            self.pack(receipt_path=self.receipt_path)

    def test_generic_archive_validation_keeps_identity_and_checks_its_cross_links(self):
        document = self.pack()
        rio.validate_document(document)
        wrong = copy.deepcopy(document)
        wrong["metadata"]["state_identity"]["native_state"]["root"] = 2
        with self.assertRaisesRegex(rio.ResultFormatError, "differs from state_1rdm"):
            rio.validate_document(wrong)


if __name__ == "__main__":
    unittest.main()
