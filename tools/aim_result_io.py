#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Strict JSON and optional HDF5 I/O for aim.result.v1 envelopes.

The JSON envelope and inline array path use only the Python standard library.
Install ``requirements-hdf5.txt`` to use ``pack`` or ``unpack`` for HDF5-backed
arrays. Array values are IEEE-754 binary64 in flattened row-major order. Their
SHA-256 covers a format tag, rank, shape, and little-endian float64 values.

Commands::

    python tools/aim_result_io.py validate result.json
    python tools/aim_result_io.py pack inline.json packed.json --hdf5 arrays.h5
    python tools/aim_result_io.py unpack packed.json inline.json
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import re
import struct
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable, Sequence


SCHEMA_ID = "aim.result.v1"
STATE_IDENTITY_SCHEMA = "aim.state_identity.v1"
SCF_STATE_IDENTITY_SCHEMA = "aim.state_identity.v2"
KS_PBE_STATE_IDENTITY_SCHEMA = "aim.state_identity.v3"
SCF_VERIFIER_SCHEMA = "aim.dirac-scf-native-wfx-verifier.v1"
KS_PBE_VERIFIER_SCHEMA = "aim.dirac-scf-native-wfx-verifier.v2"
NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_.-]*$")
SHA256_RE = re.compile(r"^[a-f0-9]{64}$")
HDF5_FILE_RE = re.compile(r"^[A-Za-z0-9_.-]+\.(?:h5|aimh5)$")
SIDECAR_HDF5_FILE_RE = re.compile(r"^[A-Za-z0-9_.-]+\.h5$")
HDF5_DATASET_RE = re.compile(r"^(?:/molecules/[A-Za-z0-9_.-]+)?/(?:aim/)?arrays/[A-Za-z][A-Za-z0-9_.-]*$")
RFC3339_RE = re.compile(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?(?:Z|[+-]\d{2}:\d{2})$")
_CHECKSUM_TAG = b"aim-float64-row-major-v1\0"


class ResultFormatError(ValueError):
    """An input document or array does not satisfy aim.result.v1."""


def _reject_constant(token: str) -> None:
    raise ResultFormatError(f"non-JSON numeric constant {token!r} is forbidden")


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ResultFormatError(f"duplicate JSON object key {key!r}")
        result[key] = value
    return result


def _check_json_tree(value: Any, path: str = "$") -> None:
    if isinstance(value, float) and not math.isfinite(value):
        raise ResultFormatError(f"non-finite JSON number at {path}")
    if isinstance(value, str):
        if any(0xD800 <= ord(char) <= 0xDFFF for char in value):
            raise ResultFormatError(f"unpaired surrogate at {path}")
    elif isinstance(value, list):
        for i, item in enumerate(value):
            _check_json_tree(item, f"{path}[{i}]")
    elif isinstance(value, dict):
        for key, item in value.items():
            _check_json_tree(key, f"{path}.<key>")
            _check_json_tree(item, f"{path}.{key}")


def _require_object(value: Any, where: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ResultFormatError(f"{where} must be a JSON object")
    return value


def _require_keys(obj: dict[str, Any], required: set[str], allowed: set[str], where: str) -> None:
    missing = required - obj.keys()
    extra = obj.keys() - allowed
    if missing:
        raise ResultFormatError(f"{where} is missing required key(s): {', '.join(sorted(missing))}")
    if extra:
        raise ResultFormatError(f"{where} has unsupported key(s): {', '.join(sorted(extra))}")


def _check_name(name: Any, where: str) -> str:
    if not isinstance(name, str) or not NAME_RE.fullmatch(name):
        raise ResultFormatError(f"{where} must match {NAME_RE.pattern}")
    return name


def _check_sha256(value: Any, where: str) -> str:
    if not isinstance(value, str) or not SHA256_RE.fullmatch(value):
        raise ResultFormatError(f"{where} must be a lowercase SHA-256 hex digest")
    return value


def _canonical_state_identity(identity: dict[str, Any]) -> str:
    """Return the stable compact JSON representation stored in HDF5 attributes."""
    return json.dumps(identity, ensure_ascii=True, allow_nan=False, sort_keys=True, separators=(",", ":"))


def _validate_state_identity(doc: dict[str, Any]) -> None:
    """Validate optional producer-state identity without changing legacy records."""
    metadata = doc.get("metadata")
    if not isinstance(metadata, dict) or "state_identity" not in metadata:
        return
    identity = _require_object(metadata["state_identity"], "metadata.state_identity")
    if identity.get("schema") in {SCF_STATE_IDENTITY_SCHEMA, KS_PBE_STATE_IDENTITY_SCHEMA}:
        _validate_scf_state_identity(doc, identity)
        return
    _require_keys(identity, {"schema", "native_state", "wfx", "source"},
                  {"schema", "native_state", "wfx", "source"}, "metadata.state_identity")
    if identity["schema"] != STATE_IDENTITY_SCHEMA:
        raise ResultFormatError(f"metadata.state_identity.schema must be {STATE_IDENTITY_SCHEMA!r}")

    native = _require_object(identity["native_state"], "metadata.state_identity.native_state")
    _require_keys(native, {"root", "symmetry_index", "symmetry_index_role", "wfx_ordinal", "density_kind"},
                  {"root", "symmetry_index", "symmetry_index_role", "wfx_ordinal", "density_kind"},
                  "metadata.state_identity.native_state")
    for key in ("root", "symmetry_index", "wfx_ordinal"):
        if type(native[key]) is not int or native[key] < 1:
            raise ResultFormatError(f"metadata.state_identity.native_state.{key} must be a positive integer")
    if not isinstance(native["density_kind"], str) or not native["density_kind"]:
        raise ResultFormatError("metadata.state_identity.native_state.density_kind must be a nonempty string")

    state = metadata.get("state_1rdm")
    if not isinstance(state, dict):
        raise ResultFormatError("metadata.state_identity requires metadata.state_1rdm")
    if (type(state.get("root")) is not int or type(state.get("wfx_state")) is not int
            or state.get("root") < 1 or state.get("wfx_state") < 1):
        raise ResultFormatError("identified state_1rdm root and WFX ordinal must be positive JSON integers")
    if (state.get("kind") != native["density_kind"] or state.get("root") != native["root"]
            or state.get("wfx_state") != native["wfx_ordinal"]):
        raise ResultFormatError("metadata.state_identity native density/root/WFX ordinal differs from state_1rdm")

    wfx = _require_object(identity["wfx"], "metadata.state_identity.wfx")
    _require_keys(wfx, {"sha256", "container_1rdm_kind", "kramers_1rdm_kind", "ensemble_label"},
                  {"sha256", "container_1rdm_kind", "kramers_1rdm_kind", "ensemble_label"},
                  "metadata.state_identity.wfx")
    _check_sha256(wfx["sha256"], "metadata.state_identity.wfx.sha256")
    if wfx["sha256"] != doc["provenance"]["input_sha256"]:
        raise ResultFormatError("metadata.state_identity WFX digest differs from provenance.input_sha256")
    for key in ("container_1rdm_kind", "kramers_1rdm_kind", "ensemble_label"):
        if not isinstance(wfx[key], str) or not wfx[key]:
            raise ResultFormatError(f"metadata.state_identity.wfx.{key} must be a nonempty string")

    source = _require_object(identity["source"], "metadata.state_identity.source")
    common = {"program", "artifact_kind", "checkpoint_basename", "checkpoint_sha256",
              "checkpoint_file_sha256_verified"}
    if not common <= source.keys():
        raise ResultFormatError("metadata.state_identity.source lacks checkpoint identity fields")
    if not isinstance(source["program"], str) or not source["program"]:
        raise ResultFormatError("metadata.state_identity.source.program must be nonempty")
    if not isinstance(source["artifact_kind"], str) or not source["artifact_kind"]:
        raise ResultFormatError("metadata.state_identity.source.artifact_kind must be nonempty")
    basename = source["checkpoint_basename"]
    if not isinstance(basename, str) or not basename or Path(basename).name != basename:
        raise ResultFormatError("metadata.state_identity.source.checkpoint_basename must be a basename")
    _check_sha256(source["checkpoint_sha256"], "metadata.state_identity.source.checkpoint_sha256")
    if source["checkpoint_file_sha256_verified"] is not True:
        raise ResultFormatError("metadata.state_identity source checkpoint must have a verified file hash")

    if native["density_kind"] == "COSCI_GOSCIP_UNRELAXED":
        cosci_source_keys = common | {"receipt", "native_1rdm_comparison"}
        _require_keys(source, cosci_source_keys, cosci_source_keys, "metadata.state_identity.source")
        if (native["symmetry_index_role"] != "source_symmetry_index"
                or wfx["container_1rdm_kind"] != "CI_UNRELAXED"
                or wfx["kramers_1rdm_kind"] != native["density_kind"]
                or source["artifact_kind"] != "PAMGOS_COSCI_HDF5"
                or source["program"] not in {"PAMGOS", "SY_PAMGOS"}):
            raise ResultFormatError("COSCI state identity has inconsistent native/container/source labels")
        cosci = metadata.get("cosci_trdm_density")
        if not isinstance(cosci, dict):
            raise ResultFormatError("COSCI state identity requires cosci_trdm_density provenance")
        if (type(cosci.get("state_root")) is not int
                or type(cosci.get("state_symmetry")) is not int
                or type(cosci.get("wfx_state")) is not int
                or cosci.get("source_program") != source["program"]
                or cosci.get("density_kind") != native["density_kind"]
                or cosci.get("state_root") != native["root"]
                or cosci.get("state_symmetry") != native["symmetry_index"]
                or cosci.get("wfx_state") != native["wfx_ordinal"]
                or cosci.get("source_wfx_sha256") != wfx["sha256"]):
            raise ResultFormatError("COSCI state identity differs from its selected native density provenance")
        receipt = _require_object(source["receipt"], "metadata.state_identity.source.receipt")
        _require_keys(receipt, {"kind", "sha256", "checkpoint_sha256", "selected_record"},
                      {"kind", "sha256", "checkpoint_sha256", "selected_record"},
                      "metadata.state_identity.source.receipt")
        if receipt["kind"] != "PAMGOS_COSCI_ROOT_MANIFEST":
            raise ResultFormatError("COSCI state identity has an unsupported native root receipt")
        _check_sha256(receipt["sha256"], "metadata.state_identity.source.receipt.sha256")
        _check_sha256(receipt["checkpoint_sha256"],
                      "metadata.state_identity.source.receipt.checkpoint_sha256")
        if receipt["checkpoint_sha256"] != source["checkpoint_sha256"]:
            raise ResultFormatError("COSCI receipt checkpoint digest differs from the source identity")
        record = _require_object(receipt["selected_record"],
                                 "metadata.state_identity.source.receipt.selected_record")
        record_keys = {"source_root", "source_symmetry_index", "source_symmetry_label", "wfx_sha256",
                       "wfx_source_program",
                       "ci_vector_record_sha256", "determinant_record_sha256",
                       "hdf5_active_dm1_record_sha256", "mdtriv_file_sha256"}
        _require_keys(record, record_keys, record_keys, "metadata.state_identity.source.receipt.selected_record")
        if (type(record["source_root"]) is not int or record["source_root"] != native["root"]
                or type(record["source_symmetry_index"]) is not int
                or record["source_symmetry_index"] != native["symmetry_index"]
                or not isinstance(record["source_symmetry_label"], str) or not record["source_symmetry_label"]
                or record["wfx_source_program"] != source["program"]
                or record["wfx_sha256"] != wfx["sha256"]
                or cosci.get("symmetry_label") != record["source_symmetry_label"]):
            raise ResultFormatError("COSCI native receipt row differs from the archived state identity")
        if (not isinstance(record["wfx_source_program"], str)
                or record["wfx_source_program"] not in {"PAMGOS", "SY_PAMGOS"}):
            raise ResultFormatError("COSCI native receipt row has an unsupported source program")
        for key in ("wfx_sha256", "ci_vector_record_sha256", "determinant_record_sha256",
                    "hdf5_active_dm1_record_sha256", "mdtriv_file_sha256"):
            _check_sha256(record[key], f"metadata.state_identity.source.receipt.selected_record.{key}")
        comparison = _require_object(source["native_1rdm_comparison"],
                                     "metadata.state_identity.source.native_1rdm_comparison")
        comparison_keys = {"dimension", "max_abs_difference", "absolute_tolerance", "wfx_ordinal"}
        _require_keys(comparison, comparison_keys, comparison_keys,
                      "metadata.state_identity.source.native_1rdm_comparison")
        if (type(comparison["dimension"]) is not int or comparison["dimension"] < 1
                or type(comparison["wfx_ordinal"]) is not int
                or comparison["wfx_ordinal"] != native["wfx_ordinal"]):
            raise ResultFormatError("COSCI native 1-RDM comparison has invalid dimension or WFX ordinal")
        difference = _finite_float(comparison["max_abs_difference"],
                                   "metadata.state_identity.source.native_1rdm_comparison.max_abs_difference")
        tolerance = _finite_float(comparison["absolute_tolerance"],
                                  "metadata.state_identity.source.native_1rdm_comparison.absolute_tolerance")
        if difference < 0.0 or tolerance < 0.0 or tolerance > 1.0e-12 or difference > tolerance:
            raise ResultFormatError("COSCI native 1-RDM comparison exceeds its absolute tolerance")
        expected_symmetry = state.get("symmetry")
        if type(expected_symmetry) is not int or expected_symmetry != native["symmetry_index"]:
            raise ResultFormatError("COSCI native symmetry differs from state_1rdm")
    elif native["density_kind"] == "KRCI_LUCIAREL_UNRELAXED":
        optional = {"density_source", "restart_provenance"}
        _require_keys(source, common | optional, common | optional, "metadata.state_identity.source")
        if (native["symmetry_index_role"] != "solver_symmetry_index"
                or wfx["container_1rdm_kind"] != native["density_kind"]
                or wfx["kramers_1rdm_kind"] != native["density_kind"]
                or source["artifact_kind"] != "LUCIAREL_NATIVE_CHECKPOINT"
                or source["program"] != "DIRAC LUCIAREL/KRCI"):
            raise ResultFormatError("LUCIAREL state identity has inconsistent native/container/source labels")
        luciarel = metadata.get("krci_luciarel_density")
        if not isinstance(luciarel, dict):
            raise ResultFormatError("LUCIAREL state identity requires native density provenance")
        for source_key, record_key in (("checkpoint_sha256", "checkpoint_sha256"),
                                       ("checkpoint_basename", "checkpoint_basename"),
                                       ("density_source", "density_source"),
                                       ("restart_provenance", "restart_provenance")):
            if source[source_key] != luciarel.get(record_key):
                raise ResultFormatError(f"LUCIAREL state identity {source_key} differs from native provenance")
        if (type(state.get("solver_symmetry_index")) is not int
                or type(luciarel.get("state_root")) is not int
                or type(luciarel.get("solver_symmetry_index")) is not int
                or type(luciarel.get("wfx_state")) is not int
                or luciarel.get("state_root") != native["root"]
                or luciarel.get("solver_symmetry_index") != native["symmetry_index"]
                or luciarel.get("wfx_state") != native["wfx_ordinal"]
                or luciarel.get("rdm_kind") != native["density_kind"]):
            raise ResultFormatError("LUCIAREL native state differs from state_identity")
        if state.get("solver_symmetry_index") != native["symmetry_index"]:
            raise ResultFormatError("LUCIAREL native symmetry differs from state_1rdm")
    else:
        raise ResultFormatError("metadata.state_identity density kind is not supported by the strict state gate")


def _validate_scf_state_identity(doc: dict[str, Any], identity: dict[str, Any]) -> None:
    """Validate the root-free identity of an ordinary native SCF reference."""
    where = "metadata.state_identity"
    is_ks_pbe = identity.get("schema") == KS_PBE_STATE_IDENTITY_SCHEMA
    identity_keys = {"schema", "reference_kind", "wfx", "source"}
    if is_ks_pbe:
        identity_keys.add("method")
    _require_keys(identity, identity_keys, identity_keys, where)
    if identity["schema"] not in {SCF_STATE_IDENTITY_SCHEMA, KS_PBE_STATE_IDENTITY_SCHEMA}:
        raise ResultFormatError(f"{where}.schema is unsupported")
    reference_kind = identity["reference_kind"]
    allowed_reference_kinds = ({"KS_PBE_REFERENCE", "KS_PBE_AOC_REFERENCE"} if is_ks_pbe else
                               {"SCF_REFERENCE", "SCF_AOC_REFERENCE"})
    if (not isinstance(reference_kind, str)
            or reference_kind not in allowed_reference_kinds):
        raise ResultFormatError(f"{where}.reference_kind is unsupported")

    expected_method = {
        "source_program": "DIRAC_KS_DFT", "family": "KOHN_SHAM_DFT", "functional": "PBE",
        "exchange_component": "PBEx", "exchange_weight": 1.0,
        "correlation_component": "PBEC", "correlation_weight": 1.0,
    }
    if is_ks_pbe:
        method = _require_object(identity["method"], f"{where}.method")
        _require_keys(method, set(expected_method), set(expected_method), f"{where}.method")
        for key, expected in expected_method.items():
            value = method[key]
            if key.endswith("weight"):
                if isinstance(value, bool) or not isinstance(value, (int, float)) or value != expected:
                    raise ResultFormatError(f"{where}.method.{key} is unsupported")
            elif value != expected:
                raise ResultFormatError(f"{where}.method.{key} is unsupported")

    metadata = doc.get("metadata")
    if not isinstance(metadata, dict):
        raise ResultFormatError(f"{where} requires metadata")
    if any(key in metadata for key in ("state_1rdm", "cosci_trdm_density", "krci_luciarel_density")):
        raise ResultFormatError(f"{where} cannot identify an SCF reference alongside a selected correlated state")

    wfx = _require_object(identity["wfx"], f"{where}.wfx")
    wfx_keys = {"sha256", "ordinal", "container_density_kind", "ensemble_label",
                "hamiltonian", "kramers_mode"}
    _require_keys(wfx, wfx_keys, wfx_keys, f"{where}.wfx")
    _check_sha256(wfx["sha256"], f"{where}.wfx.sha256")
    if wfx["sha256"] != doc["provenance"]["input_sha256"]:
        raise ResultFormatError(f"{where}.wfx digest differs from provenance.input_sha256")
    if type(wfx["ordinal"]) is not int or wfx["ordinal"] != 1:
        raise ResultFormatError(f"{where}.wfx.ordinal must be the single SCF container ordinal 1")
    if (wfx["container_density_kind"] != "CI_UNRELAXED"
            or wfx["hamiltonian"] != "4C-DC" or wfx["kramers_mode"] != "KR"):
        raise ResultFormatError(f"{where}.wfx has unsupported SCF density kind, Hamiltonian, or Kramers mode")
    if not isinstance(wfx["ensemble_label"], str) or not wfx["ensemble_label"]:
        raise ResultFormatError(f"{where}.wfx.ensemble_label must be a nonempty string")

    source = _require_object(identity["source"], f"{where}.source")
    source_keys = {
        "program", "artifact_kind", "checkpoint_basename", "checkpoint_sha256",
        "checkpoint_file_sha256_verified", "input_sha256", "molecule_sha256",
        "capture_result_sha256", "verification_receipt_schema", "verification_receipt_sha256",
        "basis_helper_basename", "basis_helper_sha256",
        "native_scf", "comparison",
    }
    if is_ks_pbe:
        source_keys |= {"native_output_basename", "native_output_sha256"}
    verifier_keys = {"verifier_schema", "verifier_basename", "verifier_sha256"}
    _require_keys(source, source_keys, source_keys | verifier_keys, f"{where}.source")
    if source["program"] != "DIRAC" or source["artifact_kind"] != "DIRAC_SCF_CHECKPOINT":
        raise ResultFormatError(f"{where}.source is not a native DIRAC SCF checkpoint")
    basename = source["checkpoint_basename"]
    if not isinstance(basename, str) or not basename or Path(basename).name != basename:
        raise ResultFormatError(f"{where}.source.checkpoint_basename must be a basename")
    if source["checkpoint_file_sha256_verified"] is not True:
        raise ResultFormatError(f"{where}.source checkpoint file hash was not verified")
    for key in ("checkpoint_sha256", "input_sha256", "molecule_sha256",
                "capture_result_sha256", "verification_receipt_sha256", "basis_helper_sha256"):
        _check_sha256(source[key], f"{where}.source.{key}")
    receipt_schema = source["verification_receipt_schema"]
    allowed_receipt_schemas = ({"dirac.scf-native-wfx-verification.v3"} if is_ks_pbe else {
        "dirac.scf-native-wfx-verification.v1", "dirac.scf-native-wfx-verification.v2"})
    if not isinstance(receipt_schema, str) or receipt_schema not in allowed_receipt_schemas:
        raise ResultFormatError(f"{where}.source.verification_receipt_schema is unsupported")
    present_verifier_keys = verifier_keys & source.keys()
    if present_verifier_keys and present_verifier_keys != verifier_keys:
        raise ResultFormatError(f"{where}.source verifier identity must be complete")
    if (receipt_schema in {"dirac.scf-native-wfx-verification.v2",
                           "dirac.scf-native-wfx-verification.v3"}
            and present_verifier_keys != verifier_keys):
        raise ResultFormatError(f"{where}.source must identify the verifier used for a v2 receipt")
    if present_verifier_keys:
        expected_verifier_schema = KS_PBE_VERIFIER_SCHEMA if is_ks_pbe else SCF_VERIFIER_SCHEMA
        if source["verifier_schema"] != expected_verifier_schema:
            raise ResultFormatError(f"{where}.source.verifier_schema is unsupported")
        verifier_basename = source["verifier_basename"]
        if (not isinstance(verifier_basename, str) or not verifier_basename
                or Path(verifier_basename).name != verifier_basename):
            raise ResultFormatError(f"{where}.source.verifier_basename must be a basename")
        _check_sha256(source["verifier_sha256"], f"{where}.source.verifier_sha256")
    if is_ks_pbe:
        native_output_basename = source["native_output_basename"]
        if (not isinstance(native_output_basename, str) or not native_output_basename
                or Path(native_output_basename).name != native_output_basename
                or not native_output_basename.lower().endswith(".out")):
            raise ResultFormatError(f"{where}.source.native_output_basename must be a .out basename")
        _check_sha256(source["native_output_sha256"], f"{where}.source.native_output_sha256")
    helper_basename = source["basis_helper_basename"]
    if (not isinstance(helper_basename, str) or not helper_basename
            or Path(helper_basename).name != helper_basename):
        raise ResultFormatError(f"{where}.source.basis_helper_basename must be a basename")

    native = _require_object(source["native_scf"], f"{where}.source.native_scf")
    native_keys = {"energy_hartree", "electron_count", "electron_kramers_pairs",
                   "positronic_kramers_pairs_excluded", "occupation_mode",
                   "fractional_pair_occupations", "dataset_sha256"}
    _require_keys(native, native_keys, native_keys, f"{where}.source.native_scf")
    _finite_float(native["energy_hartree"], f"{where}.source.native_scf.energy_hartree")
    for key in ("electron_count", "electron_kramers_pairs"):
        if type(native[key]) is not int or native[key] < 1:
            raise ResultFormatError(f"{where}.source.native_scf.{key} must be a positive integer")
    if (type(native["positronic_kramers_pairs_excluded"]) is not int
            or native["positronic_kramers_pairs_excluded"] < 0):
        raise ResultFormatError(f"{where}.source.native_scf.positronic_kramers_pairs_excluded must be nonnegative")
    if metadata.get("hamiltonian") != "4C-DC" or metadata.get("wfx_electrons") != native["electron_count"]:
        raise ResultFormatError(f"{where} native Hamiltonian or electron count differs from archive metadata")
    electron_quantity = doc["quantities"].get("electron_count")
    if (not isinstance(electron_quantity, dict) or electron_quantity.get("status") != "available"
            or abs(_finite_float(electron_quantity.get("value"), "quantities.electron_count.value")
                   - native["electron_count"]) > 1.0e-8):
        raise ResultFormatError(f"{where} native electron count differs from the archived quantity")
    fractional = native["fractional_pair_occupations"]
    if not isinstance(fractional, list):
        raise ResultFormatError(f"{where}.source.native_scf.fractional_pair_occupations must be an array")
    for index, value in enumerate(fractional):
        number = _finite_float(value, f"{where}.source.native_scf.fractional_pair_occupations[{index}]")
        if not 0.0 < number < 2.0:
            raise ResultFormatError(f"{where}.source.native_scf fractional pair occupations must lie in (0, 2)")
    is_aoc = reference_kind in {"SCF_AOC_REFERENCE", "KS_PBE_AOC_REFERENCE"}
    if is_aoc:
        if native["occupation_mode"] != "average_of_configuration" or not fractional:
            raise ResultFormatError(f"{where} AOC identity lacks fractional average-of-configuration occupations")
    elif native["occupation_mode"] != "closed_or_integer_occupation" or fractional:
        raise ResultFormatError(f"{where} integer SCF identity has inconsistent occupations")
    datasets = _require_object(native["dataset_sha256"], f"{where}.source.native_scf.dataset_sha256")
    dataset_keys = {"orbitals_C1_sha256", "occupations_C1_sha256",
                    "eigenvalues_C1_sha256", "mo_index_C1_sha256"}
    _require_keys(datasets, dataset_keys, dataset_keys, f"{where}.source.native_scf.dataset_sha256")
    for key in dataset_keys:
        _check_sha256(datasets[key], f"{where}.source.native_scf.dataset_sha256.{key}")

    comparison = _require_object(source["comparison"], f"{where}.source.comparison")
    comparison_keys = {
        "native_wfx_energy_abs_difference_hartree", "pair_occupations_max_scaled_difference",
        "pair_eigenvalues_max_scaled_difference", "large_1rdm_relative_frobenius_difference",
        "small_1rdm_relative_frobenius_difference", "phase_gauge_large_relative_frobenius_difference",
        "phase_gauge_small_relative_frobenius_difference", "density_probe_max_scaled_difference",
        "density_probe_count",
    }
    _require_keys(comparison, comparison_keys, comparison_keys, f"{where}.source.comparison")
    limits = {
        "native_wfx_energy_abs_difference_hartree": 1.0e-8,
        "pair_occupations_max_scaled_difference": 1.0,
        "pair_eigenvalues_max_scaled_difference": 1.0,
        "large_1rdm_relative_frobenius_difference": 1.0e-12,
        "small_1rdm_relative_frobenius_difference": 1.0e-12,
        "phase_gauge_large_relative_frobenius_difference": 1.0e-12,
        "phase_gauge_small_relative_frobenius_difference": 1.0e-12,
        "density_probe_max_scaled_difference": 1.0,
    }
    for key, maximum in limits.items():
        value = _finite_float(comparison[key], f"{where}.source.comparison.{key}")
        if value < 0.0 or value > maximum:
            raise ResultFormatError(f"{where}.source.comparison.{key} exceeds its verification limit")
    if type(comparison["density_probe_count"]) is not int or comparison["density_probe_count"] < 1:
        raise ResultFormatError(f"{where}.source.comparison.density_probe_count must be a positive integer")


def _shape_dims(shape: Any, where: str) -> tuple[int, ...]:
    if not isinstance(shape, list) or not 1 <= len(shape) <= 8:
        raise ResultFormatError(f"{where} must be a list with rank from 1 through 8")
    dims: list[int] = []
    for dim in shape:
        if isinstance(dim, bool) or not isinstance(dim, int) or dim < 0 or dim > 0xFFFFFFFFFFFFFFFF:
            raise ResultFormatError(f"{where} dimensions must be unsigned 64-bit integers")
        dims.append(dim)
    return tuple(dims)


def _finite_float(value: Any, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ResultFormatError(f"{where} must be a JSON number")
    try:
        number = float(value)
    except (OverflowError, ValueError) as exc:
        raise ResultFormatError(f"{where} cannot be represented as float64") from exc
    if not math.isfinite(number):
        raise ResultFormatError(f"{where} must be finite in float64")
    return number


def _float64_values(values: Any, shape: Sequence[int], where: str) -> list[float]:
    if not isinstance(values, list):
        raise ResultFormatError(f"{where} data must be a flat JSON array")
    expected = math.prod(shape)
    if len(values) != expected:
        raise ResultFormatError(f"{where} has {len(values)} values but shape requires {expected}")
    out: list[float] = []
    for i, value in enumerate(values):
        out.append(_finite_float(value, f"{where}[{i}]"))
    return out


def array_sha256(values: Sequence[float], shape: Sequence[int]) -> str:
    """Hash the canonical row-major binary64 representation, including shape."""
    digest = hashlib.sha256(_CHECKSUM_TAG)
    digest.update(struct.pack("<I", len(shape)))
    for dim in shape:
        digest.update(struct.pack("<Q", dim))
    for value in values:
        number = float(value)
        if not math.isfinite(number):
            raise ResultFormatError("array checksum input must be finite float64")
        digest.update(struct.pack("<d", number))
    return digest.hexdigest()


def inline_array(values: Iterable[float], shape: Sequence[int], unit: str,
                 description: str | None = None) -> dict[str, Any]:
    """Build a validated inline float64 array descriptor."""
    dims = _shape_dims(list(shape), "shape")
    materialized = list(values)
    converted = _float64_values(materialized, dims, "array")
    if not isinstance(unit, str) or not unit:
        raise ResultFormatError("array unit must be a nonempty string")
    result: dict[str, Any] = {
        "dtype": "float64",
        "shape": list(dims),
        "order": "row-major",
        "unit": unit,
        "sha256": array_sha256(converted, dims),
        "data": converted,
    }
    if description is not None:
        if not isinstance(description, str):
            raise ResultFormatError("array description must be a string")
        result["description"] = description
    return result


def _validate_quantity(name: str, quantity: Any, arrays: dict[str, Any]) -> None:
    where = f"quantities.{name}"
    obj = _require_object(quantity, where)
    allowed = {"unit", "status", "value", "array", "reason", "description"}
    status = obj.get("status")
    if status == "available":
        if "unit" not in obj or not isinstance(obj["unit"], str) or not obj["unit"]:
            raise ResultFormatError(f"{where}.unit must be a nonempty string")
        has_value, has_array = "value" in obj, "array" in obj
        if has_value == has_array:
            raise ResultFormatError(f"{where} must contain exactly one of value or array")
        _require_keys(obj, {"unit", "status", "value"} if has_value else {"unit", "status", "array"},
                      allowed, where)
        if has_value:
            _finite_float(obj["value"], f"{where}.value")
        else:
            ref = _check_name(obj["array"], f"{where}.array")
            if ref not in arrays:
                raise ResultFormatError(f"{where}.array references unknown array {ref!r}")
    elif status in {"unavailable", "not_computed", "not_applicable", "indeterminate"}:
        _require_keys(obj, {"unit", "status", "value", "reason"}, allowed, where)
        if not isinstance(obj["unit"], str) or not obj["unit"]:
            raise ResultFormatError(f"{where}.unit must be a nonempty string")
        if obj["value"] is not None:
            raise ResultFormatError(f"{where}.value must be null for status {status!r}")
        if not isinstance(obj["reason"], str) or not obj["reason"]:
            raise ResultFormatError(f"{where}.reason must explain the null value")
    else:
        raise ResultFormatError(f"{where}.status is not a supported status")
    if "description" in obj and not isinstance(obj["description"], str):
        raise ResultFormatError(f"{where}.description must be a string")


def validate_document(document: Any) -> dict[str, Any]:
    """Validate document-level and array invariants for aim.result.v1."""
    _check_json_tree(document)
    doc = _require_object(document, "result")
    _require_keys(doc, {"schema", "provenance", "selection", "quantities", "arrays"},
                  {"schema", "created_utc", "provenance", "selection", "quantities", "arrays", "metadata"},
                  "result")
    if doc["schema"] != SCHEMA_ID:
        raise ResultFormatError(f"schema must be {SCHEMA_ID!r}")

    if "created_utc" in doc:
        if not isinstance(doc["created_utc"], str) or not RFC3339_RE.fullmatch(doc["created_utc"]):
            raise ResultFormatError("created_utc must be an RFC 3339 date-time string")
        try:
            datetime.fromisoformat(doc["created_utc"].replace("Z", "+00:00"))
        except ValueError as exc:
            raise ResultFormatError("created_utc must be an RFC 3339 date-time string") from exc

    prov = _require_object(doc["provenance"], "provenance")
    _require_keys(prov, {"input_sha256", "producer"}, {"input_sha256", "input_uri", "producer"}, "provenance")
    _check_sha256(prov["input_sha256"], "provenance.input_sha256")
    if "input_uri" in prov and (not isinstance(prov["input_uri"], str) or not prov["input_uri"]):
        raise ResultFormatError("provenance.input_uri must be a nonempty string")
    producer = _require_object(prov["producer"], "provenance.producer")
    _require_keys(producer, {"name", "version"}, {"name", "version", "source_sha256"}, "provenance.producer")
    for key in ("name", "version"):
        if not isinstance(producer[key], str) or not producer[key]:
            raise ResultFormatError(f"provenance.producer.{key} must be a nonempty string")
    if "source_sha256" in producer:
        _check_sha256(producer["source_sha256"], "provenance.producer.source_sha256")

    selection = _require_object(doc["selection"], "selection")
    _require_keys(selection, {"field", "selector", "frame", "units"},
                  {"field", "selector", "frame", "units"}, "selection")
    for key in ("field", "selector"):
        if not isinstance(selection[key], str) or not selection[key]:
            raise ResultFormatError(f"selection.{key} must be a nonempty string")
    frame = _require_object(selection["frame"], "selection.frame")
    _require_keys(frame, {"id"}, {"id", "description"}, "selection.frame")
    if not isinstance(frame["id"], str) or not frame["id"]:
        raise ResultFormatError("selection.frame.id must be a nonempty string")
    if "description" in frame and not isinstance(frame["description"], str):
        raise ResultFormatError("selection.frame.description must be a string")
    units = _require_object(selection["units"], "selection.units")
    if not units or any(not isinstance(key, str) or not isinstance(value, str) or not value
                        for key, value in units.items()):
        raise ResultFormatError("selection.units must map one or more names to nonempty unit strings")

    arrays = _require_object(doc["arrays"], "arrays")
    for name, descriptor in arrays.items():
        _check_name(name, "array name")
        arr = _require_object(descriptor, f"arrays.{name}")
        allowed = {"dtype", "shape", "order", "unit", "sha256", "data", "storage", "description"}
        _require_keys(arr, {"dtype", "shape", "order", "unit", "sha256"}, allowed, f"arrays.{name}")
        if arr["dtype"] != "float64" or arr["order"] != "row-major":
            raise ResultFormatError(f"arrays.{name} must use float64 and row-major order")
        dims = _shape_dims(arr["shape"], f"arrays.{name}.shape")
        if not isinstance(arr["unit"], str) or not arr["unit"]:
            raise ResultFormatError(f"arrays.{name}.unit must be a nonempty string")
        expected_sha = _check_sha256(arr["sha256"], f"arrays.{name}.sha256")
        has_data, has_storage = "data" in arr, "storage" in arr
        if has_data == has_storage:
            raise ResultFormatError(f"arrays.{name} must contain exactly one of data or storage")
        if has_data:
            values = _float64_values(arr["data"], dims, f"arrays.{name}")
            actual_sha = array_sha256(values, dims)
            if actual_sha != expected_sha:
                raise ResultFormatError(f"arrays.{name}.sha256 does not match its data")
        else:
            storage = _require_object(arr["storage"], f"arrays.{name}.storage")
            _require_keys(storage, {"format", "file", "dataset"}, {"format", "file", "dataset"},
                          f"arrays.{name}.storage")
            if storage["format"] != "hdf5":
                raise ResultFormatError(f"arrays.{name}.storage.format must be 'hdf5'")
            if not isinstance(storage["file"], str) or not HDF5_FILE_RE.fullmatch(storage["file"]):
                raise ResultFormatError(f"arrays.{name}.storage.file must be a sibling .h5 or .aimh5 filename")
            if not isinstance(storage["dataset"], str) or not HDF5_DATASET_RE.fullmatch(storage["dataset"]):
                raise ResultFormatError(f"arrays.{name}.storage.dataset is invalid")
            aim_h5_single = f"/aim/arrays/{name}"
            aim_h5_multi_re = rf"/molecules/[A-Za-z0-9_.-]+/aim/arrays/{re.escape(name)}"
            sidecar_ds = f"/arrays/{name}"
            is_aim_h5_ds = (
                storage["dataset"] == aim_h5_single or bool(re.fullmatch(aim_h5_multi_re, storage["dataset"]))
            )
            if storage["file"].endswith(".aimh5"):
                if not is_aim_h5_ds:
                    raise ResultFormatError(
                        f"arrays.{name}.storage.dataset must be {aim_h5_single!r} or match {aim_h5_multi_re!r}"
                    )
            else:
                if storage["dataset"] != sidecar_ds and not is_aim_h5_ds:
                    raise ResultFormatError(
                        f"arrays.{name}.storage.dataset must be {sidecar_ds!r}, {aim_h5_single!r}, or match {aim_h5_multi_re!r}"
                    )
        if "description" in arr and not isinstance(arr["description"], str):
            raise ResultFormatError(f"arrays.{name}.description must be a string")

    quantities = _require_object(doc["quantities"], "quantities")
    if not quantities:
        raise ResultFormatError("quantities must contain at least one entry")
    for name, quantity in quantities.items():
        _check_name(name, "quantity name")
        _validate_quantity(name, quantity, arrays)

    if "metadata" in doc and not isinstance(doc["metadata"], dict):
        raise ResultFormatError("metadata must be a JSON object")
    _validate_state_identity(doc)
    return doc


def read_json(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Read strict UTF-8 JSON and validate the aim.result.v1 envelope."""
    try:
        raw = Path(path).read_text(encoding="utf-8")
        document = json.loads(raw, parse_constant=_reject_constant, object_pairs_hook=_unique_object)
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise ResultFormatError(f"invalid UTF-8 JSON: {exc}") from exc
    return validate_document(document)


def _atomic_write_text(path: Path, text: str, overwrite: bool) -> None:
    if path.exists() and not overwrite:
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp_name: str | None = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent,
                                         prefix=f".{path.name}.", suffix=".tmp", delete=False) as stream:
            temp_name = stream.name
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        if overwrite:
            os.replace(temp_name, path)
        else:
            # A hard link publishes the complete file atomically and refuses to
            # replace a path created by a concurrent writer.
            os.link(temp_name, path)
    finally:
        if temp_name and os.path.exists(temp_name):
            os.unlink(temp_name)


def write_json(document: Any, path: str | os.PathLike[str], *, overwrite: bool = False) -> None:
    """Validate and atomically write a strict RFC 8259 JSON envelope."""
    doc = validate_document(document)
    text = json.dumps(doc, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2) + "\n"
    _atomic_write_text(Path(path), text, overwrite)


def _load_h5py() -> tuple[Any, Any]:
    try:
        import h5py
        import numpy as np
    except ImportError as exc:
        raise RuntimeError("HDF5 support needs h5py; install with: python -m pip install -r requirements-hdf5.txt") from exc
    return h5py, np


def _manifest_h5_path(manifest_path: Path, filename: str) -> Path:
    if not SIDECAR_HDF5_FILE_RE.fullmatch(filename):
        raise ResultFormatError("HDF5 storage file must be a sibling .h5 filename")
    return manifest_path.resolve().parent / filename


def _validate_hdf5_state_identity(h5: Any, doc: dict[str, Any]) -> None:
    metadata = doc.get("metadata")
    identity = metadata.get("state_identity") if isinstance(metadata, dict) else None
    attr_json = h5.attrs.get("aim_state_identity_json")
    attr_digest = h5.attrs.get("aim_state_identity_sha256")
    if identity is None:
        if attr_json is not None or attr_digest is not None:
            raise ResultFormatError("HDF5 sidecar has a state identity absent from its manifest")
        return
    if attr_json is None or attr_digest is None:
        raise ResultFormatError("HDF5 sidecar lacks the state identity declared by its manifest")
    if isinstance(attr_json, bytes):
        try:
            attr_json = attr_json.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ResultFormatError("HDF5 state identity attribute is not UTF-8") from exc
    if isinstance(attr_digest, bytes):
        try:
            attr_digest = attr_digest.decode("ascii")
        except UnicodeDecodeError as exc:
            raise ResultFormatError("HDF5 state identity digest attribute is not ASCII") from exc
    expected_json = _canonical_state_identity(identity)
    expected_digest = hashlib.sha256(expected_json.encode("utf-8")).hexdigest()
    if attr_json != expected_json or attr_digest != expected_digest:
        raise ResultFormatError("HDF5 state identity attributes differ from the JSON manifest")


def pack_hdf5(document: Any, manifest_path: str | os.PathLike[str], hdf5_filename: str,
              *, overwrite: bool = False) -> dict[str, Any]:
    """Move inline arrays to a new sibling HDF5 file and write the JSON manifest.

    HDF5 sidecars are immutable once published. ``overwrite`` applies only to
    the manifest, so callers must choose a fresh sidecar filename for each
    packed generation.
    """
    doc = copy.deepcopy(validate_document(document))
    h5py, np = _load_h5py()
    manifest = Path(manifest_path)
    h5_path = _manifest_h5_path(manifest, hdf5_filename)
    if manifest.exists() and not overwrite:
        raise FileExistsError(manifest)
    if h5_path.exists():
        raise FileExistsError(h5_path)
    for name, descriptor in doc["arrays"].items():
        if "data" not in descriptor:
            raise ResultFormatError(f"arrays.{name} is already packed")

    h5_path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(prefix=f".{h5_path.name}.", suffix=".tmp", dir=h5_path.parent)
    os.close(fd)
    temp_path = Path(temp_name)
    published_identity: tuple[int, int] | None = None
    try:
        with h5py.File(temp_path, "w", libver=("v110", "v110")) as h5:
            h5.attrs["hdf5_libver"] = "v110"
            group = h5.create_group("arrays")
            identity = doc.get("metadata", {}).get("state_identity")
            if identity is not None:
                identity_json = _canonical_state_identity(identity)
                h5.attrs["aim_state_identity_json"] = identity_json
                h5.attrs["aim_state_identity_sha256"] = hashlib.sha256(
                    identity_json.encode("utf-8")
                ).hexdigest()
            for name, descriptor in doc["arrays"].items():
                values = _float64_values(descriptor["data"], descriptor["shape"], f"arrays.{name}")
                dataset = group.create_dataset(name, data=np.asarray(values, dtype=np.dtype("<f8")).reshape(
                    tuple(descriptor["shape"]), order="C"), dtype=np.dtype("<f8"))
                dataset.attrs["unit"] = descriptor["unit"]
                dataset.attrs["order"] = "row-major"
                dataset.attrs["sha256"] = descriptor["sha256"]
                descriptor["storage"] = {"format": "hdf5", "file": hdf5_filename,
                                          "dataset": f"/arrays/{name}"}
                del descriptor["data"]
        # Linking a closed, fully written temporary file gives an atomic
        # no-clobber publication on the same filesystem.
        stat = temp_path.stat()
        os.link(temp_path, h5_path)
        published_identity = (stat.st_dev, stat.st_ino)
        validate_document(doc)
        write_json(doc, manifest, overwrite=overwrite)
    except Exception:
        if published_identity is not None:
            try:
                stat = h5_path.stat()
            except FileNotFoundError:
                pass
            else:
                if (stat.st_dev, stat.st_ino) == published_identity:
                    h5_path.unlink()
        raise
    finally:
        temp_path.unlink(missing_ok=True)
    return doc


def validate_hdf5(document: Any, manifest_path: str | os.PathLike[str]) -> dict[str, Any]:
    """Validate a manifest and verify every referenced HDF5 dataset and digest."""
    doc = validate_document(document)
    h5py, np = _load_h5py()
    manifest = Path(manifest_path)
    opened: dict[Path, Any] = {}
    try:
        for name, descriptor in doc["arrays"].items():
            if "storage" not in descriptor:
                continue
            storage = descriptor["storage"]
            h5_path = manifest.resolve().parent / storage["file"]
            if not HDF5_FILE_RE.fullmatch(storage["file"]):
                raise ResultFormatError("HDF5 storage file must be a sibling .h5 or .aimh5 filename")
            if h5_path not in opened:
                if not h5_path.is_file():
                    raise ResultFormatError(f"HDF5 file for arrays.{name} does not exist: {h5_path}")
                opened[h5_path] = h5py.File(h5_path, "r")
                if "/aim/" in storage["dataset"]:
                    mol_prefix = storage["dataset"].split("/aim/", 1)[0]
                    rv1_node = opened[h5_path].get(f"{mol_prefix}/aim/result_v1")
                    _validate_hdf5_state_identity(rv1_node if rv1_node is not None else opened[h5_path], doc)
                else:
                    _validate_hdf5_state_identity(opened[h5_path], doc)
            h5 = opened[h5_path]
            dataset_path = storage["dataset"]
            current = ""
            components = dataset_path.strip("/").split("/")
            for index, component in enumerate(components):
                current += f"/{component}"
                link = h5.get(current, getlink=True)
                if link is None:
                    raise ResultFormatError(f"HDF5 dataset for arrays.{name} is missing: {dataset_path}")
                if not isinstance(link, h5py.HardLink):
                    raise ResultFormatError(f"HDF5 arrays.{name} must not use external or soft links")
                node = h5.get(current)
                if index < len(components) - 1 and not isinstance(node, h5py.Group):
                    raise ResultFormatError(f"HDF5 arrays.{name} path has a non-group parent")
            dataset = h5[dataset_path]
            if not isinstance(dataset, h5py.Dataset):
                raise ResultFormatError(f"HDF5 arrays.{name} path must name a dataset")
            if dataset.external or dataset.is_virtual:
                raise ResultFormatError(f"HDF5 arrays.{name} must store data locally")
            if dataset.dtype.kind != "f" or dataset.dtype.itemsize != 8:
                raise ResultFormatError(f"HDF5 arrays.{name} must be a float64 dataset")
            if tuple(dataset.shape) != tuple(descriptor["shape"]):
                raise ResultFormatError(f"HDF5 arrays.{name} shape does not match the manifest")
            values = np.asarray(dataset[...], dtype=np.dtype("<f8")).reshape(-1, order="C").tolist()
            values = _float64_values(values, descriptor["shape"], f"HDF5 arrays.{name}")
            actual_sha = array_sha256(values, descriptor["shape"])
            if actual_sha != descriptor["sha256"] or dataset.attrs.get("sha256") != actual_sha:
                raise ResultFormatError(f"HDF5 arrays.{name} checksum does not match the manifest/dataset")
            if dataset.attrs.get("unit") != descriptor["unit"] or dataset.attrs.get("order") != "row-major":
                raise ResultFormatError(f"HDF5 arrays.{name} unit/order metadata does not match the manifest")
    finally:
        for h5 in opened.values():
            h5.close()
    return doc


def unpack_hdf5(document: Any, manifest_path: str | os.PathLike[str]) -> dict[str, Any]:
    """Return an inline-array copy of an HDF5-backed result manifest."""
    doc = copy.deepcopy(validate_hdf5(document, manifest_path))
    h5py, np = _load_h5py()
    manifest = Path(manifest_path)
    opened: dict[Path, Any] = {}
    try:
        for name, descriptor in doc["arrays"].items():
            if "storage" not in descriptor:
                continue
            h5_path = _manifest_h5_path(manifest, descriptor["storage"]["file"])
            if h5_path not in opened:
                opened[h5_path] = h5py.File(h5_path, "r")
            dataset = opened[h5_path][descriptor["storage"]["dataset"]]
            values = np.asarray(dataset[...], dtype=np.dtype("<f8")).reshape(-1, order="C").tolist()
            descriptor["data"] = _float64_values(values, descriptor["shape"], f"HDF5 arrays.{name}")
            del descriptor["storage"]
    finally:
        for h5 in opened.values():
            h5.close()
    return validate_document(doc)


def _check_aim_h5_hardlink_chain(h5: Any, dataset_path: str, label: str) -> Any:
    import h5py
    current = ""
    components = [c for c in dataset_path.strip("/").split("/") if c]
    for index, component in enumerate(components):
        current += f"/{component}"
        link = h5.get(current, getlink=True)
        if link is None:
            raise ResultFormatError(f"HDF5 dataset for {label} is missing: {dataset_path}")
        if not isinstance(link, h5py.HardLink):
            raise ResultFormatError(f"HDF5 {label} must not use external or soft links")
        node = h5.get(current)
        if index < len(components) - 1 and not isinstance(node, h5py.Group):
            raise ResultFormatError(f"HDF5 {label} path has a non-group parent")
    dataset = h5[dataset_path]
    if not isinstance(dataset, h5py.Dataset):
        raise ResultFormatError(f"HDF5 {label} path must name a dataset")
    if dataset.external or dataset.is_virtual:
        raise ResultFormatError(f"HDF5 {label} must store data locally")
    return dataset


def _split_aim_h5_target(aim_h5_path: str | os.PathLike[str],
                        molecule: str | None = None) -> tuple[Path, str | None]:
    raw = os.fspath(aim_h5_path)
    parsed_mol = molecule
    if "#" in raw:
        prefix, suffix = raw.rsplit("#", 1)
        if prefix.lower().endswith((".aimh5", ".h5")) and suffix:
            raw = prefix
            if parsed_mol is None:
                parsed_mol = suffix
            elif parsed_mol != suffix:
                raise ResultFormatError(
                    f"conflicting molecule identifiers {parsed_mol!r} vs {suffix!r}"
                )
    if parsed_mol is not None and not re.fullmatch(r"[A-Za-z0-9_.-]+", parsed_mol):
        raise ResultFormatError(f"invalid aim_h5 molecule identifier {parsed_mol!r}")
    return Path(raw), parsed_mol


def _resolve_aim_h5_mol_prefix(h5: Any, target: Path, molecule: str | None) -> str:
    if molecule is not None:
        mols = h5.get("molecules")
        if mols is None or molecule not in mols:
            raise ResultFormatError(f"{target} does not contain /molecules/{molecule}")
        return f"/molecules/{molecule}"
    if "geometry" in h5 or "multicomponent" in h5:
        return ""
    if "molecules" in h5:
        active = None
        if "project" in h5:
            proj = h5["project"]
            raw_act = proj.attrs.get("active_molecule")
            if raw_act is None and "active_molecule" in proj:
                raw_act = proj["active_molecule"][()]
            if raw_act is not None:
                active = raw_act.decode("utf-8") if isinstance(raw_act, (bytes, bytearray)) else str(raw_act)
                active = active.strip() or None
        if active is not None and active in h5["molecules"]:
            return f"/molecules/{active}"
        keys = list(h5["molecules"].keys())
        if len(keys) == 1:
            return f"/molecules/{keys[0]}"
        raise ResultFormatError(
            f"{target} is a multi-molecule project container; specify molecule or '#<mol_id>'"
        )
    raise ResultFormatError(f"{target} is not a valid aim_h5 project file (missing /geometry or /molecules)")


def pack_into_aim_h5(document: Any, aim_h5_path: str | os.PathLike[str], *,
                    molecule: str | None = None,
                    overwrite: bool = True) -> dict[str, Any]:
    """Store a validated ``aim.result.v1`` manifest and its arrays inside ``/aim`` (or ``/molecules/<mol_id>/aim``) of an ``.aimh5`` file."""
    doc = copy.deepcopy(validate_document(document))
    h5py, np = _load_h5py()
    target, mol_id = _split_aim_h5_target(aim_h5_path, molecule)
    if not target.is_file():
        raise FileNotFoundError(target)
    if target.is_symlink():
        raise ResultFormatError(f"aim_h5 target must not be a symlink: {target}")
    filename = target.name

    with h5py.File(target, "r+") as h5:
        mol_prefix = _resolve_aim_h5_mol_prefix(h5, target, mol_id)
        mol_root = h5 if not mol_prefix else h5[mol_prefix]
        gq = mol_root.require_group("aim")
        if ("result_v1" in gq or "arrays" in gq) and not overwrite:
            raise FileExistsError(f"{target} already contains {mol_prefix}/aim/result_v1 or arrays")
        for sub in ("result_v1", "arrays"):
            if sub in gq:
                del gq[sub]
        g_arrays = gq.create_group("arrays")
        g_rv1 = gq.create_group("result_v1")

        for name, descriptor in doc["arrays"].items():
            if "data" in descriptor:
                values = _float64_values(descriptor["data"], descriptor["shape"], f"arrays.{name}")
                del descriptor["data"]
            else:
                raise ResultFormatError(f"arrays.{name} must carry inline 'data' when packing into aim_h5")
            dataset = g_arrays.create_dataset(
                name,
                data=np.asarray(values, dtype=np.dtype("<f8")).reshape(tuple(descriptor["shape"]), order="C"),
                dtype=np.dtype("<f8"),
            )
            dataset.attrs["unit"] = descriptor["unit"]
            dataset.attrs["order"] = "row-major"
            dataset.attrs["sha256"] = descriptor["sha256"]
            descriptor["storage"] = {
                "format": "hdf5",
                "file": filename,
                "dataset": f"{mol_prefix}/aim/arrays/{name}",
            }

        validate_document(doc)
        manifest_text = json.dumps(doc, ensure_ascii=True, allow_nan=False, indent=2, sort_keys=True) + "\n"
        dt_str = h5py.string_dtype(encoding="utf-8")
        g_rv1.create_dataset("schema", data=doc["schema"], dtype=dt_str)
        g_rv1.create_dataset("manifest_json", data=manifest_text, dtype=dt_str)
        identity = doc.get("metadata", {}).get("state_identity")
        if identity is not None:
            identity_json = _canonical_state_identity(identity)
            g_rv1.attrs["aim_state_identity_json"] = identity_json
            g_rv1.attrs["aim_state_identity_sha256"] = hashlib.sha256(
                identity_json.encode("utf-8")
            ).hexdigest()
        if "has_result_v1" in gq:
            del gq["has_result_v1"]
        gq.create_dataset("has_result_v1", data=np.int32(1), dtype=np.dtype("<i4"))
    return doc


def load_from_aim_h5(aim_h5_path: str | os.PathLike[str], *,
                    molecule: str | None = None) -> dict[str, Any]:
    """Load and verify a ``aim.result.v1`` document packed in ``/aim`` (or ``/molecules/<mol_id>/aim``) of an ``.aimh5`` file."""
    h5py, np = _load_h5py()
    source, mol_id = _split_aim_h5_target(aim_h5_path, molecule)
    if not source.is_file():
        raise FileNotFoundError(source)
    with h5py.File(source, "r") as h5:
        mol_prefix = _resolve_aim_h5_mol_prefix(h5, source, mol_id)
        rv1_path = f"{mol_prefix}/aim/result_v1"
        manifest_dset = _check_aim_h5_hardlink_chain(h5, f"{rv1_path}/manifest_json", "result_v1.manifest_json")
        raw = manifest_dset[()]
        if isinstance(raw, bytes):
            raw_text = raw.decode("utf-8")
        else:
            raw_text = str(raw)
        try:
            doc = json.loads(raw_text, parse_constant=_reject_constant, object_pairs_hook=_unique_object)
        except (json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise ResultFormatError(f"invalid embedded {rv1_path}/manifest_json in {source}: {exc}") from exc
        doc = copy.deepcopy(validate_document(doc))

        g_rv1 = h5[rv1_path]
        _validate_hdf5_state_identity(g_rv1, doc)

        for name, descriptor in doc["arrays"].items():
            if "storage" not in descriptor:
                continue
            dataset_path = descriptor["storage"]["dataset"]
            dataset = _check_aim_h5_hardlink_chain(h5, dataset_path, f"arrays.{name}")
            if dataset.dtype.kind != "f" or dataset.dtype.itemsize != 8:
                raise ResultFormatError(f"HDF5 arrays.{name} must be a float64 dataset")
            if tuple(dataset.shape) != tuple(descriptor["shape"]):
                raise ResultFormatError(f"HDF5 arrays.{name} shape does not match embedded manifest")
            values = np.asarray(dataset[...], dtype=np.dtype("<f8")).reshape(-1, order="C").tolist()
            values = _float64_values(values, descriptor["shape"], f"HDF5 arrays.{name}")
            actual_sha = array_sha256(values, descriptor["shape"])
            if actual_sha != descriptor["sha256"] or dataset.attrs.get("sha256") != actual_sha:
                raise ResultFormatError(f"HDF5 arrays.{name} checksum mismatch in {source}")
            if dataset.attrs.get("unit") != descriptor["unit"] or dataset.attrs.get("order") != "row-major":
                raise ResultFormatError(f"HDF5 arrays.{name} unit/order mismatch in {source}")
            descriptor["data"] = values
            del descriptor["storage"]
    return validate_document(doc)


def _cmd_validate(args: argparse.Namespace) -> int:
    doc = read_json(args.input)
    if any("storage" in desc for desc in doc["arrays"].values()):
        validate_hdf5(doc, args.input)
        print("valid aim.result.v1 JSON/HDF5 envelope")
    else:
        print("valid aim.result.v1 JSON envelope")
    return 0


def _cmd_pack(args: argparse.Namespace) -> int:
    doc = read_json(args.input)
    pack_hdf5(doc, args.output, args.hdf5, overwrite=args.force)
    print(f"wrote packed manifest {args.output} and HDF5 arrays {args.hdf5}")
    return 0


def _cmd_unpack(args: argparse.Namespace) -> int:
    doc = unpack_hdf5(read_json(args.input), args.input)
    write_json(doc, args.output, overwrite=args.force)
    print(f"wrote inline-array JSON envelope {args.output}")
    return 0


def _cmd_pack_aim_h5(args: argparse.Namespace) -> int:
    doc = read_json(args.input)
    pack_into_aim_h5(doc, args.aim_h5, molecule=args.molecule, overwrite=args.force)
    print(f"packed aim.result.v1 from {args.input} into {args.aim_h5}")
    return 0


def _cmd_unpack_aim_h5(args: argparse.Namespace) -> int:
    doc = load_from_aim_h5(args.aim_h5, molecule=args.molecule)
    write_json(doc, args.output, overwrite=args.force)
    print(f"extracted inline-array aim.result.v1 from {args.aim_h5} to {args.output}")
    return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("validate", help="validate JSON and any referenced HDF5 arrays")
    p.add_argument("input", type=Path)
    p.set_defaults(func=_cmd_validate)
    p = sub.add_parser("pack", help="move inline arrays into a sibling HDF5 file")
    p.add_argument("input", type=Path, help="input envelope with inline arrays")
    p.add_argument("output", type=Path, help="output HDF5-backed JSON manifest")
    p.add_argument("--hdf5", "--h5", "--aim_h5", "--aim-h5", "--aimh5", dest="hdf5", required=True, help="sibling .h5 / .aimh5 filename")
    p.add_argument("--force", action="store_true", help="replace existing outputs")
    p.set_defaults(func=_cmd_pack)
    p = sub.add_parser("unpack", help="materialize HDF5 arrays into inline JSON")
    p.add_argument("input", type=Path, help="input HDF5-backed manifest")
    p.add_argument("output", type=Path, help="output inline JSON envelope")
    p.add_argument("--force", action="store_true", help="replace an existing output")
    p.set_defaults(func=_cmd_unpack)
    p = sub.add_parser("pack-aim-h5", aliases=["pack-aim_h5", "pack-aimh5", "pack-h5"], help="store a aim.result.v1 envelope inside /aim of an .h5/.aimh5 file")
    p.add_argument("input", type=Path, help="input inline JSON envelope")
    p.add_argument("aim_h5", type=str, help="existing .h5/.aimh5 file or path#mol_id target to update")
    p.add_argument("--molecule", default=None, help="optional molecule ID inside /molecules/<mol_id>")
    p.add_argument("--force", action="store_true", help="overwrite existing /aim/result_v1")
    p.set_defaults(func=_cmd_pack_aim_h5)
    p = sub.add_parser("unpack-aim-h5", aliases=["unpack-aim_h5", "unpack-aimh5", "unpack-h5"], help="extract an inline JSON envelope from /aim/result_v1 of an .h5/.aimh5 file")
    p.add_argument("aim_h5", type=str, help="input .h5/.aimh5 file or path#mol_id target")
    p.add_argument("output", type=Path, help="output inline JSON envelope")
    p.add_argument("--molecule", default=None, help="optional molecule ID inside /molecules/<mol_id>")
    p.add_argument("--force", action="store_true", help="replace an existing output")
    p.set_defaults(func=_cmd_unpack_aim_h5)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (OSError, ResultFormatError, RuntimeError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 2


if __name__ == "__main__":
    sys.exit(main())
