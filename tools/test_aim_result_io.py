# Copyright (C) 2026 Eric Brown
"""Small regression checks for strict JSON and the optional HDF5 array path."""

from __future__ import annotations

import copy
import hashlib
import tempfile
import unittest
from pathlib import Path

import aim_result_io as rio


def sample_document() -> dict:
    return {
        "schema": "aim.result.v1",
        "provenance": {
            "input_sha256": "a" * 64,
            "input_uri": "fixture.wfx",
            "producer": {"name": "test-fixture", "version": "1.0"},
        },
        "selection": {
            "field": "electron_density",
            "selector": "grid:small-1",
            "frame": {"id": "molecular_cartesian"},
            "units": {"coordinate": "bohr", "time": "atomic_time"},
        },
        "quantities": {
            "electron_count": {"unit": "electron", "status": "available", "value": 2.0},
            "density": {"unit": "electron/bohr^3", "status": "available", "array": "rho"},
            "unavailable_example": {
                "unit": "hartree", "status": "not_computed", "value": None, "reason": "not requested",
            },
        },
        "arrays": {
            "rho": rio.inline_array([1.0, 0.5, 0.25, 0.125], [2, 2], "electron/bohr^3"),
        },
        "metadata": {"note": "round-trip fixture", "iteration": 3},
    }


class ResultIOTest(unittest.TestCase):
    def test_state_identity_round_trips_through_json_and_hdf5_root_attributes(self) -> None:
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        document = sample_document()
        document["metadata"].update({
            "density_representation": "selected_spinor_1rdm",
            "state_1rdm": {
                "wfx_state": 1, "root": 1, "symmetry": 17,
                "kind": "COSCI_GOSCIP_UNRELAXED",
            },
            "cosci_trdm_density": {
                "source_program": "PAMGOS", "density_kind": "COSCI_GOSCIP_UNRELAXED",
                "state_root": 1, "state_symmetry": 17, "wfx_state": 1,
                "symmetry_label": "1u", "source_wfx_sha256": "a" * 64,
            },
            "state_identity": {
                "schema": "aim.state_identity.v1",
                "native_state": {
                    "root": 1, "symmetry_index": 17, "symmetry_index_role": "source_symmetry_index",
                    "wfx_ordinal": 1, "density_kind": "COSCI_GOSCIP_UNRELAXED",
                },
                "wfx": {
                    "sha256": "a" * 64, "container_1rdm_kind": "CI_UNRELAXED",
                    "kramers_1rdm_kind": "COSCI_GOSCIP_UNRELAXED", "ensemble_label": "COSCI_1u_R1",
                },
                "source": {
                    "program": "PAMGOS", "artifact_kind": "PAMGOS_COSCI_HDF5",
                    "checkpoint_basename": "F-cosci.h5", "checkpoint_sha256": "b" * 64,
                    "checkpoint_file_sha256_verified": True,
                    "receipt": {
                        "kind": "PAMGOS_COSCI_ROOT_MANIFEST", "sha256": "c" * 64,
                        "checkpoint_sha256": "b" * 64,
                        "selected_record": {
                            "source_root": 1, "source_symmetry_index": 17, "source_symmetry_label": "1u",
                            "wfx_sha256": "a" * 64, "wfx_source_program": "PAMGOS",
                            "ci_vector_record_sha256": "d" * 64,
                            "determinant_record_sha256": "e" * 64,
                            "hdf5_active_dm1_record_sha256": "f" * 64,
                            "mdtriv_file_sha256": "0" * 64,
                        },
                    },
                    "native_1rdm_comparison": {
                        "dimension": 20, "max_abs_difference": 0.0,
                        "absolute_tolerance": 1.0e-12, "wfx_ordinal": 1,
                    },
                },
            },
        })
        rio.validate_document(document)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "state.json"
            packed = rio.pack_hdf5(document, manifest, "state.h5")
            rio.validate_hdf5(packed, manifest)
            with h5py.File(root / "state.h5", "r+") as h5:
                self.assertEqual(h5.attrs["aim_state_identity_sha256"],
                                 hashlib.sha256(h5.attrs["aim_state_identity_json"].encode("utf-8")).hexdigest())
                h5.attrs["aim_state_identity_json"] = "{}"
            with self.assertRaisesRegex(rio.ResultFormatError, "state identity attributes"):
                rio.validate_hdf5(packed, manifest)

    def test_json_read_write_and_hdf5_round_trip(self) -> None:
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        original = sample_document()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inline_path = root / "inline.json"
            packed_path = root / "packed.json"
            restored_path = root / "restored.json"
            rio.write_json(original, inline_path)
            loaded = rio.read_json(inline_path)
            self.assertEqual(loaded, original)

            packed = rio.pack_hdf5(loaded, packed_path, "arrays.h5")
            rio.validate_hdf5(packed, packed_path)
            restored = rio.unpack_hdf5(rio.read_json(packed_path), packed_path)
            rio.write_json(restored, restored_path)
            self.assertEqual(rio.read_json(restored_path), original)
            self.assertEqual(packed["metadata"], original["metadata"])
            self.assertEqual(packed["arrays"]["rho"]["storage"], {
                "format": "hdf5", "file": "arrays.h5", "dataset": "/arrays/rho",
            })

    def test_rejects_non_json_nonfinite_and_bad_array_shape(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bad = Path(tmp) / "bad.json"
            bad.write_text('{"not_json": NaN}', encoding="utf-8")
            with self.assertRaises(rio.ResultFormatError):
                rio.read_json(bad)
        document = sample_document()
        document["arrays"]["rho"]["data"] = [1.0]
        with self.assertRaises(rio.ResultFormatError):
            rio.validate_document(document)

    def test_force_does_not_replace_existing_hdf5_generation(self) -> None:
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "result.json"
            sidecar = root / "arrays.h5"
            first = sample_document()
            rio.pack_hdf5(first, manifest, sidecar.name)
            hdf5_before = hashlib.sha256(sidecar.read_bytes()).hexdigest()
            manifest_before = manifest.read_bytes()

            second = sample_document()
            second["metadata"]["note"] = "new generation"
            with self.assertRaises(FileExistsError):
                rio.pack_hdf5(second, manifest, sidecar.name, overwrite=True)

            self.assertEqual(hashlib.sha256(sidecar.read_bytes()).hexdigest(), hdf5_before)
            self.assertEqual(manifest.read_bytes(), manifest_before)

    def test_failed_manifest_commit_removes_only_new_sidecar(self) -> None:
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            blocked_manifest = root / "manifest-is-a-directory"
            blocked_manifest.mkdir()
            sidecar = root / "fresh-arrays.h5"
            with self.assertRaises(OSError):
                rio.pack_hdf5(sample_document(), blocked_manifest, sidecar.name, overwrite=True)
            self.assertTrue(blocked_manifest.is_dir())
            self.assertFalse(sidecar.exists())

    def test_hdf5_external_link_is_rejected(self) -> None:
        try:
            import h5py
            import numpy as np
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            target = root / "target.h5"
            sidecar = root / "arrays.h5"
            manifest = root / "result.json"
            document = copy.deepcopy(sample_document())
            descriptor = document["arrays"]["rho"]
            values = descriptor.pop("data")
            descriptor["storage"] = {"format": "hdf5", "file": sidecar.name,
                                      "dataset": "/arrays/rho"}
            rio.write_json(document, manifest)

            data = np.asarray(values, dtype=np.dtype("<f8")).reshape((2, 2), order="C")
            with h5py.File(target, "w") as h5:
                dataset = h5.create_dataset("/arrays/rho", data=data, dtype=np.dtype("<f8"))
                dataset.attrs["unit"] = descriptor["unit"]
                dataset.attrs["order"] = "row-major"
                dataset.attrs["sha256"] = descriptor["sha256"]
            with h5py.File(sidecar, "w") as h5:
                h5["arrays"] = h5py.ExternalLink(target.name, "/arrays")

            with self.assertRaisesRegex(rio.ResultFormatError, "external or soft links"):
                rio.validate_hdf5(rio.read_json(manifest), manifest)

    def test_pack_into_and_load_from_aim_h5_round_trip(self) -> None:
        try:
            import h5py
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        original = sample_document()
        original["metadata"].update({
            "note": "aim_h5 project test",
            "state_1rdm": {
                "wfx_state": 1, "root": 1, "symmetry": 17,
                "kind": "COSCI_GOSCIP_UNRELAXED",
            },
            "cosci_trdm_density": {
                "source_program": "PAMGOS", "density_kind": "COSCI_GOSCIP_UNRELAXED",
                "state_root": 1, "state_symmetry": 17, "wfx_state": 1,
                "symmetry_label": "1u", "source_wfx_sha256": original["provenance"]["input_sha256"],
            },
            "state_identity": {
                "schema": "aim.state_identity.v1",
                "native_state": {
                    "root": 1, "symmetry_index": 17, "symmetry_index_role": "source_symmetry_index",
                    "wfx_ordinal": 1, "density_kind": "COSCI_GOSCIP_UNRELAXED",
                },
                "wfx": {
                    "sha256": original["provenance"]["input_sha256"], "container_1rdm_kind": "CI_UNRELAXED",
                    "kramers_1rdm_kind": "COSCI_GOSCIP_UNRELAXED", "ensemble_label": "COSCI_1u_R1",
                },
                "source": {
                    "program": "PAMGOS", "artifact_kind": "PAMGOS_COSCI_HDF5",
                    "checkpoint_basename": "F-cosci.h5", "checkpoint_sha256": "b" * 64,
                    "checkpoint_file_sha256_verified": True,
                    "receipt": {
                        "kind": "PAMGOS_COSCI_ROOT_MANIFEST", "sha256": "c" * 64,
                        "checkpoint_sha256": "b" * 64,
                        "selected_record": {
                            "source_root": 1, "source_symmetry_index": 17, "source_symmetry_label": "1u",
                            "wfx_sha256": original["provenance"]["input_sha256"], "wfx_source_program": "PAMGOS",
                            "ci_vector_record_sha256": "d" * 64,
                            "determinant_record_sha256": "e" * 64,
                            "hdf5_active_dm1_record_sha256": "f" * 64,
                            "mdtriv_file_sha256": "0" * 64,
                        },
                    },
                    "native_1rdm_comparison": {
                        "dimension": 20, "max_abs_difference": 0.0,
                        "absolute_tolerance": 1.0e-12, "wfx_ordinal": 1,
                    },
                },
            },
        })
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            aim_h5_path = root / "project.aimh5"
            with h5py.File(aim_h5_path, "w") as h5:
                h5.create_group("geometry")
                h5.create_group("aim")
            packed = rio.pack_into_aim_h5(original, aim_h5_path)
            self.assertEqual(packed["arrays"]["rho"]["storage"], {
                "format": "hdf5",
                "file": "project.aimh5",
                "dataset": "/aim/arrays/rho",
            })
            restored = rio.load_from_aim_h5(aim_h5_path)
            self.assertEqual(restored, original)
            with self.assertRaises(FileExistsError):
                rio.pack_into_aim_h5(original, aim_h5_path, overwrite=False)

    def test_pack_hdf5_libver_and_multi_molecule_aim_h5_round_trip(self) -> None:
        try:
            import h5py
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        doc_a = sample_document()
        doc_b = sample_document()
        doc_b["metadata"]["note"] = "molecule B"
        doc_b["quantities"]["electron_count"]["value"] = 4.0
        doc_b["arrays"]["rho"] = rio.inline_array([2.0, 1.0, 0.5, 0.25], [2, 2], "electron/bohr^3")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "libver.json"
            rio.pack_hdf5(doc_a, manifest, "libver.h5")
            with h5py.File(root / "libver.h5", "r") as h5_lv:
                self.assertEqual(h5_lv.attrs.get("hdf5_libver"), "v110")

            multi = root / "multi.aimh5"
            with h5py.File(multi, "w", libver=("v110", "v110")) as h5:
                proj = h5.create_group("project")
                proj.attrs["active_molecule"] = "mol_a"
                mols = h5.create_group("molecules")
                for mid in ("mol_a", "mol_b"):
                    gm = mols.create_group(mid)
                    gm.create_group("geometry")
                    gm.create_group("aim")

            packed_a = rio.pack_into_aim_h5(doc_a, multi, molecule="mol_a")
            packed_b = rio.pack_into_aim_h5(doc_b, f"{multi}#mol_b")
            self.assertEqual(packed_a["arrays"]["rho"]["storage"]["dataset"], "/molecules/mol_a/aim/arrays/rho")
            self.assertEqual(packed_b["arrays"]["rho"]["storage"]["dataset"], "/molecules/mol_b/aim/arrays/rho")
            self.assertEqual(rio.load_from_aim_h5(f"{multi}#mol_a"), doc_a)
            self.assertEqual(rio.load_from_aim_h5(multi, molecule="mol_b"), doc_b)
            # Active molecule resolution without explicit suffix resolves mol_a
            self.assertEqual(rio.load_from_aim_h5(multi), doc_a)

            # Default .h5 extension for AIM HDF5 multi-molecule container (dirac-tests.h5)
            dirac_h5 = root / "dirac-tests.h5"
            with h5py.File(dirac_h5, "w", libver=("v110", "v110")) as h5:
                h5.attrs["format"] = "aim_h5"
                h5.attrs["format_name"] = "AIM HDF5"
                proj = h5.create_group("project")
                proj.attrs["active_molecule"] = "h2p_asym"
                mols = h5.create_group("molecules")
                gm = mols.create_group("h2p_asym")
                gm.create_group("geometry")
                gm.create_group("aim")
            packed_dirac = rio.pack_into_aim_h5(doc_a, dirac_h5, molecule="h2p_asym")
            self.assertEqual(packed_dirac["arrays"]["rho"]["storage"], {
                "format": "hdf5",
                "file": "dirac-tests.h5",
                "dataset": "/molecules/h2p_asym/aim/arrays/rho",
            })
            manifest_h5 = root / "dirac_manifest.json"
            rio.write_json(packed_dirac, manifest_h5)
            rio.validate_hdf5(rio.read_json(manifest_h5), manifest_h5)
            self.assertEqual(rio.load_from_aim_h5(f"{dirac_h5}#h2p_asym"), doc_a)

    def test_cli_aim_h5_and_h5_flag_synonyms(self) -> None:
        try:
            import h5py
        except ImportError:
            self.skipTest("optional h5py dependency is not installed")

        import contextlib
        import io

        doc = sample_document()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inline_json = root / "inline.json"
            rio.write_json(doc, inline_json)

            for flag in ("--h5", "--aim_h5", "--aimh5"):
                manifest = root / f"packed_{flag.lstrip('-')}.json"
                sibling = f"sibling_{flag.lstrip('-')}.h5"
                with contextlib.redirect_stdout(io.StringIO()):
                    rc = rio.main(["pack", str(inline_json), str(manifest), flag, sibling])
                self.assertEqual(rc, 0)
                self.assertTrue((root / sibling).is_file())
                self.assertEqual(rio.unpack_hdf5(rio.read_json(manifest), manifest), doc)

            for pack_cmd, unpack_cmd, fname in (
                ("pack-aim_h5", "unpack-aim_h5", "c1.h5"),
                ("pack-aimh5", "unpack-aimh5", "c2.aimh5"),
                ("pack-h5", "unpack-h5", "c3.h5"),
            ):
                target = root / fname
                with h5py.File(target, "w", libver=("v110", "v110")) as h5:
                    h5.create_group("geometry")
                    h5.create_group("aim")
                out_json = root / f"out_{fname}.json"
                with contextlib.redirect_stdout(io.StringIO()):
                    rc_p = rio.main([pack_cmd, str(inline_json), str(target)])
                    rc_u = rio.main([unpack_cmd, str(target), str(out_json)])
                self.assertEqual(rc_p, 0)
                self.assertEqual(rc_u, 0)
                self.assertEqual(rio.read_json(out_json), doc)


if __name__ == "__main__":
    unittest.main()
