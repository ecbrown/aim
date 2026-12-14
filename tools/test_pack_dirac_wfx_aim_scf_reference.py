# Copyright (C) 2026 Eric Brown
"""Opt-in archive transport for root-free native DIRAC SCF references."""

from __future__ import annotations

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


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class ScfReferenceIdentityTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory(prefix="aim-scf-identity-")
        self.root = Path(self.temporary.name)
        self.wfx = self.root / "selected.wfx"
        self.checkpoint = self.root / "CHECKPOINT.h5"
        self.input = self.root / "dhf.inp"
        self.molecule = self.root / "molecule.mol"
        self.capture = self.root / "capture.json"
        self.receipt = self.root / "scf-verification.json"
        self.replay = self.root / "replay.json"
        self.native_output = self.root / "aim_fixture.out"
        self.wfx.write_text(
            """<Relativistic Hamiltonian>
 4C-DC  1.37035999177E+02
</Relativistic Hamiltonian>
<Kramers Symmetry Mode>
 KR
</Kramers Symmetry Mode>
<State Ensemble Metadata>
 1
 1  0  1  1.000000000000000E+00  -2.800000000000000E+00  4C-DHF_AOC
</State Ensemble Metadata>
<Number of Electrons>
 2
</Number of Electrons>
<State Specific 1-RDMs>
<RDM Block>
 1  CI_UNRELAXED
</RDM Block>
</State Specific 1-RDMs>
""", encoding="utf-8")
        self.checkpoint.write_bytes(b"synthetic native checkpoint")
        self.input.write_text("**WAVE FUNCTIONS\n.HF\n.OPEN SHELL\n", encoding="utf-8")
        self.molecule.write_text("He fixture\n", encoding="utf-8")
        wfx_sha, checkpoint_sha = digest(self.wfx), digest(self.checkpoint)
        self.capture.write_text(json.dumps({
            "status": "captured",
            "output_checkpoint_lineage": {"after_invocation": {"sha256": checkpoint_sha}},
            "wfx": [{"sha256": wfx_sha}],
        }), encoding="utf-8")
        self.write_receipt("SCF_AOC_REFERENCE")
        self.replay.write_text(json.dumps({
            "input_title": "AOC SCF fixture",
            "wfx": str(self.wfx),
            "wfx_sha256": wfx_sha,
            "density": "native relativistic electron density",
            "wfx_electrons": 2,
            "n_electrons": 2.0,
            "coordinates_bohr": [[0.0, 0.0, 0.0]],
            "nuclear_charges": [2.0],
            "hamiltonian": "4C-DC",
            "topology": {
                "status": 0, "search_flags": 0, "counts_nbrc": [1, 0, 0, 0],
                "euler": 1, "failed_local_tests": 0, "density_floor": 1.0e-10,
                "critical_points_flat14": [], "bond_paths": [],
            },
        }), encoding="utf-8")

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def write_receipt(self, reference_kind: str) -> None:
        self.capture.write_text(json.dumps({
            "status": "captured",
            "output_checkpoint_lineage": {"after_invocation": {"sha256": digest(self.checkpoint)}},
            "wfx": [{"sha256": digest(self.wfx)}],
        }), encoding="utf-8")
        self.receipt.write_text(json.dumps({
            "schema": "dirac.scf-native-wfx-verification.v1",
            "verified": True,
            "claim_scope": "ordinary DIRAC SCF reference; no resolved COSCI root is asserted",
            "identity": {
                "reference_kind": reference_kind, "source_program": "DIRAC_SCF",
                "root": None, "symmetry": None, "hamiltonian": "4C-DC", "kramers_mode": "KR",
                "native_scf": {
                    "energy_hartree": -2.8, "electron_count": 2, "electron_kramers_pairs": 2,
                    "positronic_kramers_pairs_excluded": 2,
                    "occupation_mode": "average_of_configuration",
                    "fractional_pair_occupations": [1.0],
                    "dataset_sha256": {
                        "orbitals_C1_sha256": "a" * 64, "occupations_C1_sha256": "b" * 64,
                        "eigenvalues_C1_sha256": "c" * 64, "mo_index_C1_sha256": "d" * 64,
                    },
                },
                "wfx": {
                    "path": str(self.wfx), "sha256": digest(self.wfx), "ordinal": 1,
                    "container_density_kind": "CI_UNRELAXED", "ensemble_label": "4C-DHF_AOC",
                    "hamiltonian": "4C-DC", "kramers_mode": "KR",
                },
            },
            "sources": {
                "checkpoint": {"path": str(self.checkpoint), "sha256": digest(self.checkpoint)},
                "input": {"path": str(self.input), "sha256": digest(self.input)},
                "molecule": {"path": str(self.molecule), "sha256": digest(self.molecule)},
                "capture_result": {
                    "path": str(self.capture), "sha256": digest(self.capture),
                    "checkpoint_digest_bound": True, "wfx_digest_bound": True,
                },
                "basis_helper": {"path": "optional-external-helper.py", "sha256": "e" * 64},
            },
            "checks": {
                "embedded_input_and_molecule_match": True,
                "hamiltonian_picture": "4C-DC without picture change",
                "native_wfx_energy_abs_difference_hartree": 0.0,
                "native_to_wfx_pair_occupations": {"max_scaled_difference": 0.0},
                "native_to_wfx_pair_eigenvalues": {"max_scaled_difference": 0.0},
                "native_to_wfx_large_primitive_1rdm": {"relative_frobenius_difference": 1.0e-16},
                "native_to_wfx_small_primitive_1rdm": {"relative_frobenius_difference": 1.0e-16},
                "kramers_phase_rdm_invariance_large": {"relative_frobenius_difference": 1.0e-16},
                "kramers_phase_rdm_invariance_small": {"relative_frobenius_difference": 1.0e-16},
                "native_to_wfx_total_density_probes": {"max_scaled_difference": 1.0e-8},
                "density_probe_count": 8,
            },
        }), encoding="utf-8")

    def pack(self) -> dict:
        return packer.make_result(self.replay, scf_reference_receipt=self.receipt)

    def write_ks_pbe_receipt(self) -> None:
        self.input.write_text("**HAMILTONIAN\n.DFT\n PBE\n**WAVE FUNCTIONS\n.OPEN SHELL\n",
                              encoding="utf-8")
        self.native_output.write_text(
            " * Kohn-Sham calculation using the xc functional: PBE\n"
            "                        PBEx:    1.00000\n"
            "                        PBEC:    1.00000\n"
            "   Total energy                             :    -2.800000000000000\n",
            encoding="utf-8")
        self.write_receipt("SCF_AOC_REFERENCE")
        native_output_sha = digest(self.native_output)
        capture = json.loads(self.capture.read_text(encoding="utf-8"))
        capture.update({
            "files": ["CHECKPOINT.h5", "selected.wfx", self.native_output.name],
            "native_output_path": self.native_output.name,
            "native_output_provenance": {"status": "captured", "path": self.native_output.name,
                                         "sha256": native_output_sha},
            "output_artifacts_sha256": {
                "CHECKPOINT.h5": digest(self.checkpoint), "selected.wfx": digest(self.wfx),
                self.native_output.name: native_output_sha,
            },
        })
        self.capture.write_text(json.dumps(capture), encoding="utf-8")
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["schema"] = "dirac.scf-native-wfx-verification.v3"
        receipt["claim_scope"] = "ordinary DIRAC Kohn-Sham PBE reference; no resolved COSCI root is asserted"
        receipt["verifier"] = {
            "schema": "aim.dirac-scf-native-wfx-verifier.v2",
            "basename": "verify_dirac_scf_reference.py", "sha256": "f" * 64,
        }
        receipt["identity"]["reference_kind"] = "KS_PBE_AOC_REFERENCE"
        receipt["identity"]["source_program"] = "DIRAC_KS_DFT"
        receipt["identity"]["method"] = {
            "source_program": "DIRAC_KS_DFT", "family": "KOHN_SHAM_DFT", "functional": "PBE",
            "exchange_component": "PBEx", "exchange_weight": 1.0,
            "correlation_component": "PBEC", "correlation_weight": 1.0,
        }
        receipt["sources"]["capture_result"]["sha256"] = digest(self.capture)
        receipt["sources"]["capture_result"]["native_output"] = {
            "path": str(self.native_output.resolve()), "basename": self.native_output.name,
            "sha256": native_output_sha, "capture_status": "captured",
        }
        receipt["sources"]["native_output"] = {
            "path": str(self.native_output), "basename": self.native_output.name,
            "sha256": native_output_sha, "capture_status": "captured",
        }
        receipt["checks"]["native_output_method_and_weights_match"] = True
        receipt["checks"]["native_output_energy_abs_difference_hartree"] = 0.0
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")

    def test_scf_aoc_identity_has_no_native_root_and_round_trips_in_hdf5(self) -> None:
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")
        document = self.pack()
        identity = document["metadata"]["state_identity"]
        self.assertEqual(identity["schema"], "aim.state_identity.v2")
        self.assertEqual(identity["reference_kind"], "SCF_AOC_REFERENCE")
        self.assertNotIn("native_state", identity)
        self.assertNotIn("root", identity)
        self.assertNotIn("symmetry", identity)
        self.assertNotIn("state_1rdm", document["metadata"])
        self.assertEqual(identity["wfx"]["container_density_kind"], "CI_UNRELAXED")
        self.assertEqual(identity["source"]["checkpoint_sha256"], digest(self.checkpoint))
        rio.validate_document(document)

        with tempfile.TemporaryDirectory(prefix="aim-scf-hdf5-") as tmp:
            manifest = Path(tmp) / "scf.json"
            packed = rio.pack_hdf5(document, manifest, "scf.h5")
            rio.validate_hdf5(packed, manifest)

    def test_abbreviated_open_shell_directive_is_the_open_shell_directive(self) -> None:
        # DIRAC compares the first seven characters of a keyword (dirrdn.F), so that ".OPEN SHEL" declares an open shell
        self.input.write_text("**WAVE FUNCTIONS\n.HF\n.OPEN SHEL\n", encoding="utf-8")
        self.write_receipt("SCF_AOC_REFERENCE")  # the receipt records the digest of the input
        self.assertEqual(self.pack()["metadata"]["state_identity"]["reference_kind"], "SCF_AOC_REFERENCE")
        self.input.write_text("**WAVE FUNCTIONS\n.HF\n.OPEN\n", encoding="utf-8")
        self.write_receipt("SCF_AOC_REFERENCE")
        with self.assertRaisesRegex(ValueError, "lacks the DIRAC .OPEN SHELL declaration"):
            self.pack()

    def test_default_generic_archive_does_not_gain_state_identity(self) -> None:
        document = packer.make_result(self.replay)
        self.assertNotIn("state_identity", document["metadata"])
        rio.validate_document(document)

    def test_wfx_or_checkpoint_capture_mismatch_fails_closed(self) -> None:
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["sources"]["checkpoint"]["sha256"] = "0" * 64
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "checkpoint source file SHA-256"):
            self.pack()

    def test_scf_aoc_cannot_be_relabelled_as_integer_scf(self) -> None:
        document = self.pack()
        document["metadata"]["state_identity"]["reference_kind"] = "SCF_REFERENCE"
        with self.assertRaisesRegex(rio.ResultFormatError, "integer SCF identity"):
            rio.validate_document(document)

    def test_native_electron_count_must_match_archived_quantity(self) -> None:
        document = self.pack()
        document["quantities"]["electron_count"]["value"] = 4.0
        with self.assertRaisesRegex(rio.ResultFormatError, "electron count"):
            rio.validate_document(document)

    def test_selected_root_metadata_cannot_be_mixed_with_scf_reference(self) -> None:
        replay = json.loads(self.replay.read_text(encoding="utf-8"))
        replay["state_1rdm"] = {"wfx_state": 1, "root": 1, "kind": "CI_UNRELAXED"}
        self.replay.write_text(json.dumps(replay), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "selected correlated-state"):
            self.pack()

    def test_capture_must_bind_both_native_artifacts(self) -> None:
        self.write_receipt("SCF_AOC_REFERENCE")
        capture = json.loads(self.capture.read_text(encoding="utf-8"))
        capture["wfx"] = [{"sha256": "f" * 64}]
        self.capture.write_text(json.dumps(capture), encoding="utf-8")
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["sources"]["capture_result"]["sha256"] = digest(self.capture)
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "capture result artifacts differ"):
            self.pack()

    def test_v2_receipt_transports_verifier_schema_name_and_digest(self) -> None:
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["schema"] = "dirac.scf-native-wfx-verification.v2"
        receipt["verifier"] = {
            "schema": "aim.dirac-scf-native-wfx-verifier.v1",
            "basename": "verify_dirac_scf_reference.py",
            "sha256": "f" * 64,
        }
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")

        document = self.pack()
        source = document["metadata"]["state_identity"]["source"]
        self.assertEqual(source["verification_receipt_schema"],
                         "dirac.scf-native-wfx-verification.v2")
        self.assertEqual(source["verifier_schema"], "aim.dirac-scf-native-wfx-verifier.v1")
        self.assertEqual(source["verifier_basename"], "verify_dirac_scf_reference.py")
        self.assertEqual(source["verifier_sha256"], "f" * 64)
        rio.validate_document(document)

    def test_v2_receipt_requires_verifier_identity(self) -> None:
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["schema"] = "dirac.scf-native-wfx-verification.v2"
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "invalid verifier identity"):
            self.pack()

    def test_typed_ks_pbe_v3_identity_binds_native_output_and_round_trips(self) -> None:
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")
        self.write_ks_pbe_receipt()
        document = self.pack()
        identity = document["metadata"]["state_identity"]
        self.assertEqual(identity["schema"], "aim.state_identity.v3")
        self.assertEqual(identity["reference_kind"], "KS_PBE_AOC_REFERENCE")
        self.assertEqual(identity["method"]["functional"], "PBE")
        self.assertNotIn("root", identity)
        self.assertEqual(identity["source"]["native_output_basename"], self.native_output.name)
        self.assertEqual(identity["source"]["native_output_sha256"], digest(self.native_output))
        rio.validate_document(document)

        with tempfile.TemporaryDirectory(prefix="aim-ks-pbe-hdf5-") as tmp:
            manifest = Path(tmp) / "pbe.json"
            packed = rio.pack_hdf5(document, manifest, "pbe.h5")
            rio.validate_hdf5(packed, manifest)

    def test_generic_v2_identity_fails_closed_for_explicit_dft_input(self) -> None:
        self.input.write_text("**HAMILTONIAN\n.DFT\n PBE\n**WAVE FUNCTIONS\n.OPEN SHELL\n",
                              encoding="utf-8")
        self.write_receipt("SCF_AOC_REFERENCE")
        with self.assertRaisesRegex(ValueError, "generic v1/v2 SCF identity cannot be issued"):
            self.pack()

    def test_v3_rejects_unbound_or_ambiguous_native_output(self) -> None:
        self.write_ks_pbe_receipt()
        capture = json.loads(self.capture.read_text(encoding="utf-8"))
        capture["native_output_provenance"]["status"] = "ambiguous"
        self.capture.write_text(json.dumps(capture), encoding="utf-8")
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["sources"]["capture_result"]["sha256"] = digest(self.capture)
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "sole digest-bound captured output"):
            self.pack()

    def test_v3_rejects_captured_pbe_output_with_checkpoint_energy_mismatch(self) -> None:
        self.write_ks_pbe_receipt()
        self.native_output.write_text(
            self.native_output.read_text(encoding="utf-8").replace("-2.800000000000000", "-2.700000000000000"),
            encoding="utf-8")
        output_sha = digest(self.native_output)
        capture = json.loads(self.capture.read_text(encoding="utf-8"))
        capture["output_artifacts_sha256"][self.native_output.name] = output_sha
        capture["native_output_provenance"]["sha256"] = output_sha
        self.capture.write_text(json.dumps(capture), encoding="utf-8")
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["sources"]["capture_result"]["sha256"] = digest(self.capture)
        receipt["sources"]["capture_result"]["native_output"]["sha256"] = output_sha
        receipt["sources"]["native_output"]["sha256"] = output_sha
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "native PBE output energy"):
            self.pack()

    def test_result_validator_rejects_unsupported_typed_ks_functional(self) -> None:
        self.write_ks_pbe_receipt()
        document = self.pack()
        document["metadata"]["state_identity"]["method"]["functional"] = "PBE0"
        with self.assertRaisesRegex(rio.ResultFormatError, "method.functional"):
            rio.validate_document(document)

    def test_legacy_receipt_can_carry_optional_verifier_identity(self) -> None:
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["verifier"] = {
            "schema": "aim.dirac-scf-native-wfx-verifier.v1",
            "basename": "verify_dirac_scf_reference.py",
            "sha256": "e" * 64,
        }
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        document = self.pack()
        source = document["metadata"]["state_identity"]["source"]
        self.assertEqual(source["verification_receipt_schema"],
                         "dirac.scf-native-wfx-verification.v1")
        self.assertEqual(source["verifier_sha256"], "e" * 64)
        rio.validate_document(document)

    def test_wfx_reserved_state_markers_are_case_insensitive(self) -> None:
        with self.wfx.open("a", encoding="utf-8") as stream:
            stream.write("\n<cOsCi TrDm DeNsItY PrOvEnAnCe>synthetic</cOsCi TrDm DeNsItY PrOvEnAnCe>\n")
        with self.assertRaisesRegex(ValueError, "ordinal-1 CI_UNRELAXED SCF container"):
            packer._scf_wfx_headers(self.wfx)

    def test_state_validator_rejects_partial_verifier_identity(self) -> None:
        receipt = json.loads(self.receipt.read_text(encoding="utf-8"))
        receipt["schema"] = "dirac.scf-native-wfx-verification.v2"
        receipt["verifier"] = {
            "schema": "aim.dirac-scf-native-wfx-verifier.v1",
            "basename": "verify_dirac_scf_reference.py",
            "sha256": "f" * 64,
        }
        self.receipt.write_text(json.dumps(receipt), encoding="utf-8")
        document = self.pack()
        del document["metadata"]["state_identity"]["source"]["verifier_sha256"]
        with self.assertRaisesRegex(rio.ResultFormatError, "verifier identity must be complete"):
            rio.validate_document(document)


if __name__ == "__main__":
    unittest.main()
