# Copyright (C) 2026 Eric Brown
"""Selected LUCIAREL state and provenance checks for the DIRAC result packer."""

import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest


TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import pack_dirac_wfx_aim as packer
import aim_result_io as rio


STATE = {
    "wfx_state": 1,
    "root": 1,
    "input_symmetry_index": 1,
    "standard_symmetry_index": 3,
    "solver_symmetry_index": 1,
    "n_representation_shift": 2,
    "kind": "KRCI_LUCIAREL_UNRELAXED",
}

SPIN_REFERENCE = {
    "spin_multiplicity": None,
    "spin_multiplicity_status": packer.LUCIAREL_SPIN_MULTIPLICITY_STATUS,
    "reference_alpha_electrons": 1,
    "reference_beta_electrons": 1,
    "reference_spin_projection_status": "reference_only",
    "reference_spin_projection_source": (
        packer.LUCIAREL_REFERENCE_SPIN_SOURCE_PREFIX
        + "1 doubly occupied Kramers pairs in the native closed-shell SCF reference"
    ),
}

def luciarel_density():
    return {
        "basis_order": packer.LUCIAREL_BASIS_ORDER,
        "checkpoint_basename": "selected.h5",
        "checkpoint_sha256": "a" * 64,
        "density_source": packer.LUCIAREL_DENSITY_SOURCE,
        "density_was_renormalized": False,
        "electron_count": 2,
        "energy_convention": packer.LUCIAREL_ENERGY_CONVENTION,
        "energy_hartree": -2.0,
        "hermiticity_residual": 0.0,
        "idenslr_state": 1,
        "input_symmetry_index": 1,
        "kp_to_iorb": [1, 2],
        "molfdir_to_spinor": [1, 2],
        "n_active_electrons": 2,
        "n_active_spinors": 2,
        "n_inactive_kramers_pairs": 0,
        "n_representation_shift": 2,
        "native_result_valid": 1,
        "natural_occupation_max": 1.0,
        "natural_occupation_min": 0.0,
        "nooccn_density_run": 1,
        "rdm_convention": packer.LUCIAREL_RDM_CONVENTION,
        "rdm_kind": packer.LUCIAREL_KIND,
        "rdm_used_unmodified": True,
        "restart_provenance": packer.LUCIAREL_RESTART_PROVENANCE,
        "solver_converged": 1,
        "solver_n_roots": 1,
        "solver_symmetry_index": 1,
        "standard_symmetry_index": 3,
        "state_converged": 1,
        "state_root": 1,
        "state_symmetry": 1,
        "trace_error": 0.0,
        "trace_from_rdm": 2.0,
        "wfx_state": 1,
        "kind": "KRCI_LUCIAREL_UNRELAXED",
        "selected_wfx_state": 1,
        "selected_state_root": 1,
        "selected_input_symmetry_index": 1,
        "selected_standard_symmetry_index": 3,
        "selected_solver_symmetry_index": 1,
        "rdm_dimension_spinors": 4,
        "active_trace_from_rdm": 2.0,
        "trace_error_vs_wfx_electrons": 0.0,
        "trace_error_vs_native_provenance": 0.0,
        "inactive_unit_occupancy_validated": True,
        "occupation_bound_tolerance": 1.0e-12,
    }


def replay_document(wfx_path, *, state=None, density=None):
    wfx_digest = hashlib.sha256(wfx_path.read_bytes()).hexdigest()
    return {
        "input_title": "synthetic selected LUCIAREL",
        "wfx": str(wfx_path),
        "wfx_sha256": wfx_digest,
        "density": "selected LUCIAREL density: J0 = rho_L + rho_S",
        "density_representation": "selected_spinor_1rdm",
        "state_1rdm": copy.deepcopy(STATE if state is None else state),
        "krci_luciarel_density": copy.deepcopy(luciarel_density() if density is None else density),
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


class SelectedLuciarelPacker(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.wfx = self.root / "selected.wfx"
        self.wfx.write_text(
            "<Nuclear Names>\nHe\n</Nuclear Names>\n<End of WFX File>\n",
            encoding="utf-8",
        )
        self.replay = self.root / "replay.json"
        self.output = self.root / "result.json"

    def tearDown(self):
        self.temporary.cleanup()

    def make_result(self, **overrides):
        replay = replay_document(self.wfx, **overrides)
        self.replay.write_text(json.dumps(replay), encoding="utf-8")
        return packer.make_result(self.replay)

    def test_selected_root_and_three_symmetry_indices_round_trip_to_hdf_manifest(self):
        document = self.make_result()
        packed_state = document["metadata"]["state_1rdm"]
        self.assertEqual(packed_state, STATE)
        raw = luciarel_density()
        self.assertEqual(document["metadata"]["krci_luciarel_density"], raw)
        self.assertIn("input symmetry 1", document["selection"]["selector"])
        self.assertIn("standard root-table symmetry 3", document["selection"]["selector"])
        self.assertIn("LUCIAREL solver symmetry 1", document["selection"]["selector"])

        packed = rio.pack_hdf5(document, self.output, "result.h5")
        receipt = json.loads(self.output.read_text(encoding="utf-8"))
        rio.validate_hdf5(receipt, self.output)
        self.assertEqual(packed["metadata"]["krci_luciarel_density"], raw)
        self.assertEqual(receipt["metadata"]["krci_luciarel_density"], raw)
        self.assertEqual(receipt["metadata"]["state_1rdm"], STATE)

    def test_all_four_state_indices_and_representation_shift_are_required(self):
        for changes in (
            {"wfx_state": 2},
            {"root": True},
            {"input_symmetry_index": 0},
            {"standard_symmetry_index": 4},
            {"solver_symmetry_index": 0},
            {"n_representation_shift": 1},
            {"input_symmetry_index": True},
        ):
            state = {**STATE, **changes}
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                packer.selected_state(state)

    def test_checkpoint_density_provenance_must_match_the_selected_state_and_abi(self):
        invalid = (
            {"state_root": 2},
            {"input_symmetry_index": 2},
            {"standard_symmetry_index": 4},
            {"solver_symmetry_index": 2},
            {"idenslr_state": 2},
            {"native_result_valid": 0},
            {"rdm_convention": "D[q,p]"},
            {"density_source": "MCDENS fallback"},
            {"restart_provenance": "prior checkpoint density"},
            {"rdm_used_unmodified": False},
            {"checkpoint_sha256": "not-a-digest"},
        )
        for changes in invalid:
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                self.make_result(density={**luciarel_density(), **changes})
        for state_changes in ({"root": 2}, {"input_symmetry_index": 2},
                              {"standard_symmetry_index": 4}, {"solver_symmetry_index": 2}):
            with self.subTest(state_changes=state_changes), self.assertRaises(ValueError):
                self.make_result(state={**STATE, **state_changes})

    def test_actual_wfx_digest_is_immutable_and_checkpoint_receipt_is_preserved(self):
        replay = replay_document(self.wfx)
        replay["wfx_sha256"] = "0" * 64
        self.replay.write_text(json.dumps(replay), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "WFX digest"):
            packer.make_result(self.replay)

        replay["wfx_sha256"] = hashlib.sha256(self.wfx.read_bytes()).hexdigest()
        self.replay.write_text(json.dumps(replay), encoding="utf-8")
        document = packer.make_result(self.replay)
        self.assertEqual(
            document["provenance"]["input_sha256"],
            hashlib.sha256(self.wfx.read_bytes()).hexdigest(),
        )
        self.assertEqual(document["metadata"]["krci_luciarel_density"]["checkpoint_sha256"], "a" * 64)

    def test_unknown_selected_multiplicity_and_reference_only_wfx_counts_round_trip(self):
        state = {**STATE, **SPIN_REFERENCE}
        density = {**luciarel_density(), **SPIN_REFERENCE}
        document = self.make_result(state=state, density=density)
        self.assertEqual(document["metadata"]["state_1rdm"], state)
        self.assertEqual(document["metadata"]["krci_luciarel_density"], density)

        packed = rio.pack_hdf5(document, self.output, "result.h5")
        receipt = json.loads(self.output.read_text(encoding="utf-8"))
        rio.validate_hdf5(receipt, self.output)
        self.assertEqual(packed["metadata"]["state_1rdm"]["spin_multiplicity"], None)
        self.assertEqual(receipt["metadata"]["krci_luciarel_density"]["reference_spin_projection_status"],
                         "reference_only")

    def test_spin_unknown_and_reference_only_counts_fail_closed_on_contradiction(self):
        for changes in (
            {"spin_multiplicity": 1},
            {"spin_multiplicity_status": "singlet"},
            {"reference_beta_electrons": 0},
            {"reference_spin_projection_status": "selected_state"},
            {"reference_spin_projection_source": "guessed from fractional occupations"},
        ):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                packer.selected_state({**STATE, **SPIN_REFERENCE, **changes})

        state = {**STATE, **SPIN_REFERENCE}
        record = {**luciarel_density(), **SPIN_REFERENCE,
                  "reference_beta_electrons": 0}
        with self.assertRaisesRegex(ValueError, "spin provenance"):
            self.make_result(state=state, density=record)

    def test_strict_selector_verifies_wfx_native_tags_and_checkpoint_digest(self):
        native_dir = self.root / "native"
        native_dir.mkdir()
        checkpoint = native_dir / "native-selected.h5"
        checkpoint.write_bytes(b"synthetic native LUCIAREL checkpoint")
        density = luciarel_density()
        density["checkpoint_basename"] = checkpoint.name
        density["checkpoint_sha256"] = hashlib.sha256(checkpoint.read_bytes()).hexdigest()
        self.wfx.write_text(
            "<Nuclear Names>\nHe\n</Nuclear Names>\n"
            "<State Ensemble Metadata>\n1\n"
            " 1 8 1 1.0 -2.0 KRCI_LUCIAREL_ROOT_1_INPUT_SYM_1\n"
            "</State Ensemble Metadata>\n"
            "<State Specific 1-RDMs>\n<RDM Block>\n 1 KRCI_LUCIAREL_UNRELAXED\n</RDM Block>\n"
            "</State Specific 1-RDMs>\n"
            "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n"
            " 1 KRCI_LUCIAREL_UNRELAXED 2\n<Real Part>\n1 0 0 1\n</Real Part>\n"
            "<Imag Part>\n0 0 0 0\n</Imag Part>\n</KRDM Block>\n"
            "</Kramers State Specific Spinor 1-RDMs>\n"
            "<KRCI LUCIAREL Density Provenance>\n"
            + json.dumps(density, separators=(",", ":"))
            + "\n</KRCI LUCIAREL Density Provenance>\n<End of WFX File>\n",
            encoding="utf-8",
        )
        replay = replay_document(self.wfx, state=STATE, density=density)
        self.replay.write_text(json.dumps(replay), encoding="utf-8")
        document = packer.make_result(
            self.replay, exact_state="KRCI_LUCIAREL_UNRELAXED:1:1:1", state_checkpoint=checkpoint
        )
        identity = document["metadata"]["state_identity"]
        self.assertEqual(identity["native_state"]["root"], 1)
        self.assertEqual(identity["native_state"]["symmetry_index_role"], "solver_symmetry_index")
        self.assertEqual(identity["native_state"]["wfx_ordinal"], 1)
        self.assertEqual(identity["wfx"]["container_1rdm_kind"], packer.LUCIAREL_KIND)
        self.assertEqual(identity["source"]["checkpoint_sha256"], density["checkpoint_sha256"])

        packed = rio.pack_hdf5(document, self.output, "strict.h5")
        receipt = json.loads(self.output.read_text(encoding="utf-8"))
        rio.validate_hdf5(receipt, self.output)
        self.assertEqual(receipt["metadata"]["state_identity"], identity)

        with self.assertRaisesRegex(ValueError, "selector root"):
            packer.make_result(self.replay, exact_state="KRCI_LUCIAREL_UNRELAXED:2:1:1")

        wrong_checkpoint = self.root / "wrong-checkpoint.h5"
        wrong_checkpoint.write_bytes(b"different native checkpoint")
        with self.assertRaisesRegex(ValueError, "checkpoint SHA-256"):
            packer.make_result(
                self.replay, exact_state="KRCI_LUCIAREL_UNRELAXED:1:1:1",
                state_checkpoint=wrong_checkpoint,
            )

if __name__ == "__main__":
    unittest.main()
