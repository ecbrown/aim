#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Package a DIRAC WFX AIM replay as a aim.result.v1 JSON/HDF5 pair."""

from __future__ import annotations

from datetime import datetime, timezone
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from typing import Any, Sequence

import aim_result_io as rio


ROOT = Path(__file__).resolve().parents[1]
LUCIAREL_KIND = "KRCI_LUCIAREL_UNRELAXED"
LUCIAREL_RDM_CONVENTION = (
    "D[p,q] = <Psi|a_p^+ a_q|Psi>; rho_L/S(r) = Re sum_pq "
    "D[p,q] psi_p,L/S(r)^+ psi_q,L/S(r)"
)
LUCIAREL_BASIS_ORDER = (
    "WFX spinor index order: canonical Kramers pair order from kp_to_iorb; pair k uses the "
    "1-based original DIRAC MO column kp_to_iorb[k], with unbarred then barred member. The "
    "full C1 coefficient array is reshaped in Fortran order as "
    "(n_ao_c1,n_mo_c1,nzc1), so AO is fastest, original DIRAC MO is next, and C1 quaternion "
    "component is outermost. molfdir_to_spinor maps the active DENS1 order into this full "
    "canonical spinor order."
)
LUCIAREL_ENERGY_CONVENTION = (
    "native selected-root LUCIAREL KRCI FINEIG: active Davidson root eigenvalue "
    "plus EIGSHF, in hartree; read from result/krci_luciarel/state_energy"
)
LUCIAREL_ROOT_TABLE_ENERGY_CONVENTION = (
    "native selected-root LUCIAREL KRCI FINEIG: active Davidson root eigenvalue "
    "plus EIGSHF, in hartree; read from the selected "
    "result/krci_luciarel/root_records/<record_index>/state_energy"
)
LUCIAREL_NATIVE_DENSITY_CONVENTION = (
    "D(p,q)=<a_p^+ a_q>; DENS1 creator then annihilator; NZ=1 stores one real block, "
    "NZ=2 stores real and imaginary blocks unchanged; row-major, q fastest"
)
LUCIAREL_SPIN_MULTIPLICITY_STATUS = "unknown_for_relativistic_spinor_state"
LUCIAREL_REFERENCE_SPIN_SOURCE_PREFIX = "/result/wavefunctions/scf/mobasis/occupations: "
LUCIAREL_DENSITY_SOURCE = (
    "LUCIAREL DENS1 recomputed from the selected current LUC root vector with "
    "IDENSLR_STATE set explicitly"
)
LUCIAREL_RESTART_PROVENANCE = (
    "RDM is recomputed after the current native KRCI solve; no SCF, MCDENS, "
    "GASCIP, or prior-checkpoint density is used"
)
COSCI_KIND = "COSCI_GOSCIP_UNRELAXED"
COSCI_SOURCE_PROGRAMS = {"PAMGOS", "SY_PAMGOS"}
STATE_IDENTITY_SCHEMA = "aim.state_identity.v1"
SCF_STATE_IDENTITY_SCHEMA = "aim.state_identity.v2"
KS_PBE_STATE_IDENTITY_SCHEMA = "aim.state_identity.v3"
SCF_VERIFIER_SCHEMA = "aim.dirac-scf-native-wfx-verifier.v1"
KS_PBE_VERIFIER_SCHEMA = "aim.dirac-scf-native-wfx-verifier.v2"
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def file_sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def exact_state_spec(value: str) -> dict[str, Any]:
    """Parse KIND:ROOT:SYMMETRY:WFX_ORDINAL for the strict archive gate."""
    parts = value.split(":")
    if len(parts) != 4:
        raise ValueError("exact state must be KIND:ROOT:SYMMETRY:WFX_ORDINAL")
    kind, root_text, symmetry_text, wfx_text = parts
    if kind not in {COSCI_KIND, LUCIAREL_KIND}:
        raise ValueError("exact state kind must be COSCI_GOSCIP_UNRELAXED or KRCI_LUCIAREL_UNRELAXED")
    if any(not part.isdecimal() for part in (root_text, symmetry_text, wfx_text)):
        raise ValueError("exact state root, symmetry, and WFX ordinal must be positive decimal integers")
    root, symmetry, wfx_state = map(int, (root_text, symmetry_text, wfx_text))
    if min(root, symmetry, wfx_state) < 1:
        raise ValueError("exact state root, symmetry, and WFX ordinal must be positive")
    return {"kind": kind, "root": root, "symmetry_index": symmetry, "wfx_state": wfx_state}


def _exact_state_object(value: Any) -> dict[str, Any]:
    if isinstance(value, str):
        return exact_state_spec(value)
    if (not isinstance(value, dict)
            or set(value) != {"kind", "root", "symmetry_index", "wfx_state"}
            or value.get("kind") not in {COSCI_KIND, LUCIAREL_KIND}
            or any(type(value.get(key)) is not int or value[key] < 1
                   for key in ("root", "symmetry_index", "wfx_state"))):
        raise ValueError("exact state selector must contain kind, native root, symmetry index, and WFX ordinal")
    return value


def _wfx_tag(text: str, name: str) -> str:
    matches = re.findall(
        rf"<{re.escape(name)}\s*>(.*?)</{re.escape(name)}\s*>", text, flags=re.S | re.I
    )
    if len(matches) != 1:
        raise ValueError(f"strict state verification requires exactly one WFX <{name}> block")
    return matches[0].strip()


def _wfx_one_record(text: str, tag: str, record_tag: str) -> tuple[int, str, list[str]]:
    block = _wfx_tag(text, tag)
    records = re.findall(
        rf"<{re.escape(record_tag)}\s*>(.*?)</{re.escape(record_tag)}\s*>", block,
        flags=re.S | re.I,
    )
    if len(records) != 1:
        raise ValueError(f"strict state verification requires one <{record_tag}> in <{tag}>")
    lines = [line.strip() for line in records[0].splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"WFX <{record_tag}> has no header")
    fields = lines[0].split()
    if len(fields) < 2 or not fields[0].isdecimal():
        raise ValueError(f"WFX <{record_tag}> has an invalid ordinal/kind header")
    return int(fields[0]), fields[1], fields


def _wfx_state_ensemble(text: str) -> tuple[int, list[str]]:
    block = _wfx_tag(text, "State Ensemble Metadata")
    lines = [line.strip() for line in block.splitlines() if line.strip()]
    if not lines or not lines[0].isdecimal():
        raise ValueError("WFX State Ensemble Metadata has no valid record count")
    count = int(lines[0])
    if count != 1 or len(lines) != count + 1:
        raise ValueError("strict state verification requires exactly one WFX ensemble-state row")
    fields = lines[1].split()
    if len(fields) < 6 or not fields[0].isdecimal() or not fields[2].isdecimal():
        raise ValueError("WFX State Ensemble Metadata row has an invalid ordinal or symmetry")
    return int(fields[0]), fields


def _wfx_key_values(block: str) -> dict[str, str]:
    fields: dict[str, str] = {}
    for line in block.splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) == 2:
            if parts[0] in fields:
                raise ValueError(f"duplicate WFX provenance field {parts[0]!r}")
            fields[parts[0]] = parts[1].strip()
    return fields


def _require_digest(value: Any, where: str) -> str:
    if not isinstance(value, str) or not SHA256_RE.fullmatch(value):
        raise ValueError(f"{where} must be a lowercase SHA-256 digest")
    return value


def _wfx_state_identity(path: Path, state: dict[str, Any]) -> dict[str, Any]:
    """Read the container and native state labels written into the selected WFX."""
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise ValueError(f"strict state verification could not read UTF-8 WFX: {path}") from exc

    wfx_state, ensemble_row = _wfx_state_ensemble(text)
    container_ordinal, container_kind, _ = _wfx_one_record(
        text, "State Specific 1-RDMs", "RDM Block"
    )
    kramers_ordinal, native_kind, _ = _wfx_one_record(
        text, "Kramers State Specific Spinor 1-RDMs", "KRDM Block"
    )
    if (wfx_state != state["wfx_state"] or container_ordinal != wfx_state
            or kramers_ordinal != wfx_state):
        raise ValueError("WFX ordinal differs between the state ensemble and 1-RDM blocks")

    if state["kind"] == COSCI_KIND:
        provenance = _wfx_key_values(_wfx_tag(text, "COSCI TRDM Density Provenance"))
        required = {
            "source_program", "density_kind", "density_type", "wfx_state", "state_root",
            "state_symmetry", "symmetry_label",
        }
        if not required <= provenance.keys():
            raise ValueError("COSCI WFX lacks complete producer-specific density provenance")
        if (container_kind != "CI_UNRELAXED" or native_kind != COSCI_KIND
                or provenance["source_program"] not in COSCI_SOURCE_PROGRAMS
                or provenance["density_kind"] != COSCI_KIND
                or provenance["density_type"] != "CI_UNRELAXED_DIAGONAL_STANDALONE_COSCI_GOSCIP_1RDM"
                or provenance["wfx_state"] != str(state["wfx_state"])
                or provenance["state_root"] != str(state["root"])
                or provenance["state_symmetry"] != str(state["symmetry_index"])
                or ensemble_row[2] != str(state["symmetry_index"])
                or not ensemble_row[-1].endswith(f"_R{state['root']}")):
            raise ValueError("COSCI WFX container tag, native density kind, root, or symmetry disagrees")
        return {
            "container_1rdm_kind": container_kind,
            "native_kramers_1rdm_kind": native_kind,
            "source_program": provenance["source_program"],
            "native_density_kind": provenance["density_kind"],
            "symmetry_label": provenance["symmetry_label"],
            "ensemble_label": ensemble_row[-1],
            "wfx_provenance": provenance,
        }

    try:
        provenance = json.loads(_wfx_tag(text, "KRCI LUCIAREL Density Provenance"))
    except json.JSONDecodeError as exc:
        raise ValueError("LUCIAREL WFX native provenance is not valid JSON") from exc
    if not isinstance(provenance, dict):
        raise ValueError("LUCIAREL WFX native provenance must be an object")
    if (container_kind != LUCIAREL_KIND or native_kind != LUCIAREL_KIND
            or provenance.get("wfx_state") != state["wfx_state"]
            or provenance.get("state_root") != state["root"]
            or provenance.get("solver_symmetry_index") != state["symmetry_index"]
            or provenance.get("rdm_kind") != LUCIAREL_KIND
            or ensemble_row[2] != str(provenance.get("input_symmetry_index"))
            or f"_ROOT_{state['root']}_INPUT_SYM_{provenance.get('input_symmetry_index')}"
            not in ensemble_row[-1]):
        raise ValueError("LUCIAREL WFX container tag, native density kind, root, or symmetry disagrees")
    return {
        "container_1rdm_kind": container_kind,
        "native_kramers_1rdm_kind": native_kind,
        "source_program": "DIRAC LUCIAREL/KRCI",
        "native_density_kind": provenance["rdm_kind"],
        "symmetry_label": None,
        "ensemble_label": ensemble_row[-1],
        "wfx_provenance": provenance,
    }


def _cosci_source_identity(receipt_path: Path, state: dict[str, Any], actual_wfx_sha: str,
                           cosci: dict[str, Any], wfx_path: Path) -> dict[str, Any]:
    try:
        receipt_bytes = receipt_path.read_bytes()
        receipt = json.loads(receipt_bytes)
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot read COSCI native root receipt: {receipt_path}") from exc
    if not isinstance(receipt, dict) or not isinstance(receipt.get("roots"), list):
        raise ValueError("COSCI source receipt must contain the native roots table")
    checkpoint_digest = _require_digest(receipt.get("checkpoint_hdf5_sha256"),
                                        "COSCI checkpoint_hdf5_sha256")
    checkpoint_value = receipt.get("checkpoint_hdf5_path")
    if not isinstance(checkpoint_value, str) or not checkpoint_value:
        raise ValueError("COSCI source receipt has no checkpoint_hdf5_path")
    checkpoint_path = Path(checkpoint_value)
    if not checkpoint_path.is_absolute():
        checkpoint_path = receipt_path.parent / checkpoint_path
    try:
        checkpoint_path = checkpoint_path.resolve(strict=True)
    except FileNotFoundError as exc:
        raise ValueError("COSCI checkpoint named by the native receipt is not available for hash verification") from exc
    if file_sha256(checkpoint_path) != checkpoint_digest:
        raise ValueError("COSCI native checkpoint SHA-256 differs from its root receipt")

    candidates = [row for row in receipt["roots"]
                  if isinstance(row, dict)
                  and row.get("source_root") == state["root"]
                  and row.get("source_symmetry_index") == state["symmetry_index"]]
    if len(candidates) != 1:
        raise ValueError("COSCI native receipt does not uniquely identify the requested root and symmetry")
    row = candidates[0]
    row_wfx_sha = _require_digest(row.get("wfx_sha256"), "COSCI native root WFX SHA-256")
    if row_wfx_sha != actual_wfx_sha:
        raise ValueError("COSCI native root receipt selects a different WFX digest")
    selector_verified = row.get(
        "selector_verified_by_native_symmetry_group_and_paired_output",
        row.get("selector_verified_by_high_index_group_and_paired_output"),
    )
    if selector_verified is not True:
        raise ValueError("COSCI native root receipt lacks the selector verification flag")

    for key in ("ci_vector_record_sha256", "determinant_record_sha256",
                "hdf5_active_dm1_record_sha256", "mdtriv_file_sha256"):
        _require_digest(row.get(key), f"COSCI native root {key}")
    if row.get("wfx_source_program") != cosci.get("source_program"):
        raise ValueError("COSCI native receipt and selected density name different producers")
    if row.get("source_symmetry_label") != cosci.get("symmetry_label"):
        raise ValueError("COSCI native receipt and selected density name different symmetry labels")
    for record_key, receipt_key in (
        ("checkpoint_energy_hartree", "hdf5_root_energy_hartree"),
        ("paired_output_energy_hartree", "paired_dirac_output_energy_hartree"),
    ):
        if not math.isclose(finite(cosci.get(record_key), f"COSCI {record_key}"),
                            finite(row.get(receipt_key), f"COSCI {receipt_key}"),
                            rel_tol=1.0e-12, abs_tol=1.0e-12):
            raise ValueError(f"COSCI native receipt {receipt_key} differs from the selected density")

    try:
        from dirac_cosci_state import verify_cosci_state_matrix
    except ImportError as exc:
        raise ValueError("strict COSCI state verification requires tools/dirac_cosci_state.py") from exc
    comparison = verify_cosci_state_matrix(checkpoint_path, wfx_path, state["symmetry_index"], state["root"])
    if (not isinstance(comparison, dict)
            or type(comparison.get("dimension")) is not int or comparison["dimension"] < 1
            or type(comparison.get("wfx_ordinal")) is not int
            or comparison["wfx_ordinal"] != state["wfx_state"]):
        raise ValueError("COSCI native-to-WFX matrix verifier returned an invalid identity record")
    maximum_difference = finite(comparison.get("max_abs_difference"),
                                "COSCI native-to-WFX matrix maximum difference")
    absolute_tolerance = finite(comparison.get("absolute_tolerance"),
                                "COSCI native-to-WFX matrix tolerance")
    if maximum_difference < 0.0 or absolute_tolerance < 0.0 or maximum_difference > absolute_tolerance:
        raise ValueError("COSCI native-to-WFX matrix comparison exceeds its absolute tolerance")
    comparison = {
        "dimension": comparison["dimension"],
        "max_abs_difference": maximum_difference,
        "absolute_tolerance": absolute_tolerance,
        "wfx_ordinal": comparison["wfx_ordinal"],
    }

    selected_record = {
        "source_root": state["root"],
        "source_symmetry_index": state["symmetry_index"],
        "source_symmetry_label": row["source_symmetry_label"],
        "wfx_sha256": row_wfx_sha,
        "wfx_source_program": row["wfx_source_program"],
        "ci_vector_record_sha256": row["ci_vector_record_sha256"],
        "determinant_record_sha256": row["determinant_record_sha256"],
        "hdf5_active_dm1_record_sha256": row["hdf5_active_dm1_record_sha256"],
        "mdtriv_file_sha256": row["mdtriv_file_sha256"],
    }
    return {
        "program": cosci["source_program"],
        "artifact_kind": "PAMGOS_COSCI_HDF5",
        "checkpoint_basename": checkpoint_path.name,
        "checkpoint_sha256": checkpoint_digest,
        "checkpoint_file_sha256_verified": True,
        "receipt": {
            "kind": "PAMGOS_COSCI_ROOT_MANIFEST",
            "sha256": hashlib.sha256(receipt_bytes).hexdigest(),
            "checkpoint_sha256": checkpoint_digest,
            "selected_record": selected_record,
        },
        "native_1rdm_comparison": comparison,
    }


def _luciarel_source_identity(replay_path: Path, luciarel: dict[str, Any],
                              checkpoint_override: Path | None = None) -> dict[str, Any]:
    checkpoint_digest = _require_digest(luciarel.get("checkpoint_sha256"),
                                        "LUCIAREL checkpoint_sha256")
    basename = luciarel.get("checkpoint_basename")
    if not isinstance(basename, str) or not basename or Path(basename).name != basename:
        raise ValueError("LUCIAREL checkpoint_basename must name one local file")
    checkpoint_path = checkpoint_override or (replay_path.parent / basename)
    try:
        checkpoint_path = checkpoint_path.resolve(strict=True)
    except FileNotFoundError as exc:
        raise ValueError("LUCIAREL checkpoint named by the density record is not available for hash verification") from exc
    if file_sha256(checkpoint_path) != checkpoint_digest:
        raise ValueError("LUCIAREL checkpoint SHA-256 differs from its density record")
    return {
        "program": "DIRAC LUCIAREL/KRCI",
        "artifact_kind": "LUCIAREL_NATIVE_CHECKPOINT",
        "checkpoint_basename": basename,
        "checkpoint_sha256": checkpoint_digest,
        "checkpoint_file_sha256_verified": True,
        "density_source": luciarel["density_source"],
        "restart_provenance": luciarel["restart_provenance"],
    }


def _strict_state_identity(metadata: dict[str, Any], replay_path: Path, wfx_path: Path,
                           actual_wfx_sha: str, exact_state: Any,
                           source_receipt_path: Path | None,
                           checkpoint_override: Path | None) -> dict[str, Any]:
    requested = _exact_state_object(exact_state)
    state = selected_state(metadata.get("state_1rdm"))
    if state is None or state.get("kind") != requested["kind"]:
        raise ValueError("exact state selector density kind differs from state_1rdm")
    if state.get("root") != requested["root"] or state.get("wfx_state") != requested["wfx_state"]:
        raise ValueError("exact state selector root or WFX ordinal differs from state_1rdm")

    if state["kind"] == COSCI_KIND:
        symmetry_index = state.get("symmetry")
        if type(symmetry_index) is not int or symmetry_index != requested["symmetry_index"]:
            raise ValueError("exact state selector native symmetry differs from state_1rdm")
        cosci = metadata.get("cosci_trdm_density")
        if not isinstance(cosci, dict):
            raise ValueError("exact COSCI state requires its native density provenance")
        if source_receipt_path is None:
            raise ValueError("exact COSCI state requires --state-source-receipt")
        wfx_info = _wfx_state_identity(wfx_path, requested)
        for key in ("source_program", "density_kind", "density_type", "wfx_state", "state_root",
                    "state_symmetry", "symmetry_label"):
            raw = wfx_info["wfx_provenance"].get(key)
            expected = cosci.get(key)
            if isinstance(expected, int):
                if raw != str(expected):
                    raise ValueError(f"COSCI WFX provenance {key} differs from the replay result")
            elif raw != expected:
                raise ValueError(f"COSCI WFX provenance {key} differs from the replay result")
        if (cosci.get("kind") != COSCI_KIND or cosci.get("density_kind") != COSCI_KIND
                or cosci.get("wfx_state") != requested["wfx_state"]
                or cosci.get("state_root") != requested["root"]
                or cosci.get("state_symmetry") != requested["symmetry_index"]
                or cosci.get("source_wfx_sha256") != actual_wfx_sha):
            raise ValueError("COSCI replay provenance differs from the exact WFX state")
        source = _cosci_source_identity(source_receipt_path.resolve(strict=True), requested,
                                        actual_wfx_sha, cosci, wfx_path)
        symmetry_role = "source_symmetry_index"
    else:
        symmetry_index = state.get("solver_symmetry_index")
        if type(symmetry_index) is not int or symmetry_index != requested["symmetry_index"]:
            raise ValueError("exact state selector solver symmetry differs from state_1rdm")
        luciarel = metadata.get("krci_luciarel_density")
        if not isinstance(luciarel, dict):
            raise ValueError("exact LUCIAREL state requires its native DENS1 provenance")
        wfx_info = _wfx_state_identity(wfx_path, requested)
        wfx_provenance = wfx_info["wfx_provenance"]
        for key in ("checkpoint_basename", "checkpoint_sha256", "density_source", "density_was_renormalized",
                    "idenslr_state", "input_symmetry_index", "standard_symmetry_index",
                    "solver_symmetry_index", "n_representation_shift", "state_root", "rdm_kind", "wfx_state"):
            if wfx_provenance.get(key) != luciarel.get(key):
                raise ValueError(f"LUCIAREL WFX provenance {key} differs from the replay result")
        source = _luciarel_source_identity(replay_path, luciarel, checkpoint_override)
        if source_receipt_path is not None:
            raise ValueError("--state-source-receipt is only supported for COSCI root manifests")
        symmetry_role = "solver_symmetry_index"

    return {
        "schema": STATE_IDENTITY_SCHEMA,
        "native_state": {
            "root": requested["root"],
            "symmetry_index": requested["symmetry_index"],
            "symmetry_index_role": symmetry_role,
            "wfx_ordinal": requested["wfx_state"],
            "density_kind": requested["kind"],
        },
        "wfx": {
            "sha256": actual_wfx_sha,
            "container_1rdm_kind": wfx_info["container_1rdm_kind"],
            "kramers_1rdm_kind": wfx_info["native_kramers_1rdm_kind"],
            "ensemble_label": wfx_info["ensemble_label"],
        },
        "source": source,
    }


def _receipt_file_hash(record: Any, where: str) -> tuple[Path, str]:
    if not isinstance(record, dict) or not isinstance(record.get("path"), str) or not record["path"]:
        raise ValueError(f"{where} must record a local source path")
    expected = _require_digest(record.get("sha256"), f"{where}.sha256")
    try:
        path = Path(record["path"]).resolve(strict=True)
    except FileNotFoundError as exc:
        raise ValueError(f"{where} source file is unavailable for hash verification") from exc
    if file_sha256(path) != expected:
        raise ValueError(f"{where} source file SHA-256 differs from the verification receipt")
    return path, expected


def _strict_input_functional(path: Path) -> str | None:
    """Recognize only the exact DIRAC `.DFT PBE` input form in this gate."""
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise ValueError("cannot read the source input for functional identity") from exc
    directives = [index for index, line in enumerate(lines)
                  if re.match(r"^\s*\.DFT(?:\s|$)", line, flags=re.I)]
    if not directives:
        return None
    if len(directives) != 1:
        raise ValueError("multiple .DFT directives are unsupported by the SCF identity gate")
    index = directives[0]
    value = re.sub(r"^\s*\.DFT\s*", "", lines[index], flags=re.I).strip()
    if not value:
        for following in lines[index + 1:]:
            candidate = following.strip()
            if not candidate or candidate.startswith(("!", "#")):
                continue
            value = candidate
            break
    tokens = value.split()
    if len(tokens) != 1:
        raise ValueError("only an exact .DFT PBE input is supported by the typed KS identity")
    if tokens[0].upper() != "PBE":
        raise ValueError(f"unsupported explicit DIRAC DFT functional {tokens[0]!r}")
    return "PBE"


def _strict_ks_pbe_output(path: Path) -> dict[str, float]:
    """Recheck PBE method, unit component weights and total energy in native output."""
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise ValueError("cannot read captured native DIRAC output") from exc
    functionals = re.findall(r"^\s*\*\s*Kohn-Sham calculation using the xc functional:\s*(\S+)\s*$",
                            text, flags=re.M | re.I)
    if len(functionals) != 1 or functionals[0].upper() != "PBE":
        raise ValueError("native output does not identify exactly one Kohn-Sham PBE calculation")
    weights: dict[str, float] = {}
    for component in ("PBEx", "PBEC"):
        values = re.findall(rf"^\s*{component}\s*:\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)\s*$",
                            text, flags=re.M | re.I)
        if len(values) != 1:
            raise ValueError(f"native output must report exactly one {component} component weight")
        try:
            weights[component] = float(values[0].replace("D", "E").replace("d", "e"))
        except ValueError as exc:
            raise ValueError(f"native output has invalid {component} component weight") from exc
        if not math.isfinite(weights[component]) or abs(weights[component] - 1.0) > 5.0e-6:
            raise ValueError(f"native output {component} component weight is not unit PBE")
    values = re.findall(r"^\s*Total energy\s*:\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)\s*$",
                        text, flags=re.M | re.I)
    if len(values) != 1:
        raise ValueError("native output must contain exactly one total energy")
    try:
        energy = float(values[0].replace("D", "E").replace("d", "e"))
    except ValueError as exc:
        raise ValueError("native output total energy is invalid") from exc
    if not math.isfinite(energy):
        raise ValueError("native output total energy is non-finite")
    return {"PBEx": weights["PBEx"], "PBEC": weights["PBEC"], "energy_hartree": energy}


def _capture_native_output(capture_path: Path, output_path: Path, output_sha: str) -> str:
    """Require the capture to name/hash the sole fresh native output file."""
    try:
        data = json.loads(capture_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("cannot read native SCF capture result") from exc
    if not isinstance(data, dict):
        raise ValueError("native SCF capture result must be a JSON object")
    basename = output_path.name
    outputs = data.get("output_artifacts_sha256")
    output_entries = ({name: value for name, value in outputs.items()
                       if isinstance(name, str) and name.lower().endswith(".out")}
                      if isinstance(outputs, dict) else {})
    provenance = data.get("native_output_provenance")
    files = data.get("files")
    if (data.get("native_output_path") != basename or len(output_entries) != 1
            or output_entries.get(basename) != output_sha
            or not isinstance(files, list) or basename not in files
            or not isinstance(provenance, dict)
            or set(provenance) != {"status", "path", "sha256"}
            or provenance.get("status") != "captured"
            or provenance.get("path") != basename
            or provenance.get("sha256") != output_sha):
        raise ValueError("native output is not the sole digest-bound captured output")
    return basename


def _capture_digests(capture_path: Path) -> tuple[set[str], set[str]]:
    try:
        data = json.loads(capture_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("cannot read native SCF capture result") from exc
    if not isinstance(data, dict):
        raise ValueError("native SCF capture result must be a JSON object")
    h5_hashes: set[str] = set()
    wfx_hashes: set[str] = set()
    outputs = data.get("output_artifacts_sha256")
    if isinstance(outputs, dict):
        for name, digest in outputs.items():
            if not isinstance(digest, str):
                continue
            if name.lower().endswith(".h5"):
                h5_hashes.add(digest)
            if name.lower().endswith(".wfx"):
                wfx_hashes.add(digest)
    lineage = data.get("output_checkpoint_lineage")
    after = lineage.get("after_invocation") if isinstance(lineage, dict) else None
    if isinstance(after, dict) and isinstance(after.get("sha256"), str):
        h5_hashes.add(after["sha256"])
    records = data.get("wfx")
    if isinstance(records, list):
        wfx_hashes.update(row["sha256"] for row in records
                          if isinstance(row, dict) and isinstance(row.get("sha256"), str))
    for name in ("native_scf_checkpoint", "native_wfx", "expanded_wfx"):
        row = data.get(name)
        if isinstance(row, dict) and isinstance(row.get("sha256"), str):
            if name == "native_scf_checkpoint":
                h5_hashes.add(row["sha256"])
            else:
                wfx_hashes.add(row["sha256"])
    return h5_hashes, wfx_hashes


def _scf_wfx_headers(path: Path) -> dict[str, Any]:
    """Check root-free SCF tags directly in the digest-matched WFX container."""
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"cannot read UTF-8 SCF WFX {path}") from exc
    hamiltonian = _wfx_tag(text, "Relativistic Hamiltonian").split()
    mode = _wfx_tag(text, "Kramers Symmetry Mode").upper()
    if not hamiltonian or hamiltonian[0].upper() != "4C-DC" or mode != "KR":
        raise ValueError("SCF WFX requires a native 4C-DC Hamiltonian and KR representation")
    ordinal, ensemble = _wfx_state_ensemble(text)
    container_ordinal, container_kind, _ = _wfx_one_record(text, "State Specific 1-RDMs", "RDM Block")
    folded = text.casefold()
    if (ordinal != 1 or container_ordinal != ordinal or container_kind != "CI_UNRELAXED"
            or "<cosci trdm density provenance>" in folded
            or "<kramers state specific spinor 1-rdms>" in folded
            or "<krci luciarel density provenance>" in folded):
        raise ValueError("SCF WFX must identify the ordinal-1 CI_UNRELAXED SCF container")
    try:
        weight, energy = float(ensemble[3].replace("D", "E").replace("d", "e")), float(
            ensemble[4].replace("D", "E").replace("d", "e"))
        electron_count = int(_wfx_tag(text, "Number of Electrons").split()[0])
    except (ValueError, IndexError) as exc:
        raise ValueError("SCF WFX ensemble row or electron count is invalid") from exc
    if not math.isfinite(weight) or abs(weight - 1.0) > 1.0e-12 or not math.isfinite(energy):
        raise ValueError("SCF WFX ensemble row must contain one finite unit-weight reference")
    return {"ordinal": ordinal, "container_density_kind": container_kind,
            "ensemble_label": ensemble[-1], "energy_hartree": energy,
            "electron_count": electron_count}


def _strict_scf_reference_identity(receipt_path: Path, metadata: dict[str, Any],
                                   wfx_path: Path, actual_wfx_sha: str) -> dict[str, Any]:
    """Bind a previously verified native SCF comparison receipt to this WFX replay."""
    try:
        receipt_bytes = receipt_path.read_bytes()
        receipt = json.loads(receipt_bytes)
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot read native SCF verification receipt: {receipt_path}") from exc
    receipt_schema = receipt.get("schema") if isinstance(receipt, dict) else None
    is_ks_pbe = receipt_schema == "dirac.scf-native-wfx-verification.v3"
    if (not isinstance(receipt, dict)
            or not isinstance(receipt_schema, str)
            or receipt_schema not in {
                "dirac.scf-native-wfx-verification.v1",
                "dirac.scf-native-wfx-verification.v2",
                "dirac.scf-native-wfx-verification.v3",
            }
            or receipt.get("verified") is not True
            or receipt.get("claim_scope") !=
            ("ordinary DIRAC Kohn-Sham PBE reference; no resolved COSCI root is asserted"
             if is_ks_pbe else
             "ordinary DIRAC SCF reference; no resolved COSCI root is asserted")):
        raise ValueError("SCF verification receipt has an unsupported schema or claim scope")
    verifier_record = receipt.get("verifier")
    if verifier_record is None:
        if receipt_schema in {"dirac.scf-native-wfx-verification.v2",
                              "dirac.scf-native-wfx-verification.v3"}:
            raise ValueError("SCF verification receipt has an invalid verifier identity")
        verifier_sha = None
    else:
        if (not isinstance(verifier_record, dict)
                or set(verifier_record) != {"schema", "basename", "sha256"}
                or verifier_record.get("schema") != (
                    KS_PBE_VERIFIER_SCHEMA if is_ks_pbe else SCF_VERIFIER_SCHEMA)
                or not isinstance(verifier_record.get("basename"), str)
                or not verifier_record["basename"]
                or Path(verifier_record["basename"]).name != verifier_record["basename"]):
            raise ValueError("SCF verification receipt has an invalid verifier identity")
        verifier_sha = _require_digest(verifier_record.get("sha256"), "SCF verifier SHA-256")
    verified = receipt.get("identity")
    sources = receipt.get("sources")
    checks = receipt.get("checks")
    if not isinstance(verified, dict) or not isinstance(sources, dict) or not isinstance(checks, dict):
        raise ValueError("SCF verification receipt lacks identity, sources, or checks")
    if any(verified.get(key) is not None for key in ("root", "symmetry", "native_state")):
        raise ValueError("SCF reference identity must not invent native root or symmetry fields")

    reference_kind = verified.get("reference_kind")
    allowed_kinds = ({"KS_PBE_REFERENCE", "KS_PBE_AOC_REFERENCE"} if is_ks_pbe else
                     {"SCF_REFERENCE", "SCF_AOC_REFERENCE"})
    if not isinstance(reference_kind, str) or reference_kind not in allowed_kinds:
        raise ValueError("SCF verification receipt has an unsupported reference kind")
    if verified.get("source_program") != ("DIRAC_KS_DFT" if is_ks_pbe else "DIRAC_SCF"):
        raise ValueError("SCF verification receipt names a different native source program")
    method = verified.get("method")
    expected_method = {
        "source_program": "DIRAC_KS_DFT", "family": "KOHN_SHAM_DFT",
        "functional": "PBE", "exchange_component": "PBEx", "exchange_weight": 1.0,
        "correlation_component": "PBEC", "correlation_weight": 1.0,
    }
    if is_ks_pbe:
        if not isinstance(method, dict) or set(method) != set(expected_method):
            raise ValueError("KS-PBE verification receipt lacks its typed method identity")
        for key, expected in expected_method.items():
            value = method.get(key)
            if key.endswith("weight"):
                if isinstance(value, bool) or not isinstance(value, (int, float)) or value != expected:
                    raise ValueError("KS-PBE verification receipt has unsupported functional component weights")
            elif value != expected:
                raise ValueError("KS-PBE verification receipt names an unsupported method or functional")
    elif method is not None or reference_kind.startswith("KS_PBE_"):
        raise ValueError("generic SCF verification receipt cannot identify a DFT reference")
    if verified.get("hamiltonian") != "4C-DC" or verified.get("kramers_mode") != "KR":
        raise ValueError("SCF verification receipt has an unsupported Hamiltonian or Kramers mode")
    if metadata.get("hamiltonian") != "4C-DC":
        raise ValueError("SCF AIM replay Hamiltonian differs from the verified native reference")
    if (checks.get("embedded_input_and_molecule_match") is not True
            or checks.get("hamiltonian_picture") != "4C-DC without picture change"):
        raise ValueError("SCF verification receipt lacks matching embedded sources or the supported picture")

    wfx = verified.get("wfx")
    native = verified.get("native_scf")
    if not isinstance(wfx, dict) or not isinstance(native, dict):
        raise ValueError("SCF verification receipt lacks WFX or native SCF identity")
    if any(native.get(key) is not None for key in ("root", "symmetry", "state_root", "state_symmetry")):
        raise ValueError("native SCF reference must not contain a resolved root or symmetry")
    if (wfx.get("sha256") != actual_wfx_sha
            or wfx.get("ordinal") != 1
            or wfx.get("container_density_kind") != "CI_UNRELAXED"
            or wfx.get("hamiltonian") not in (None, "4C-DC")
            or wfx.get("kramers_mode") not in (None, "KR")):
        raise ValueError("SCF WFX digest, ordinal, container kind, or relativistic mode differs")
    if not isinstance(wfx.get("ensemble_label"), str) or not wfx["ensemble_label"]:
        raise ValueError("SCF WFX ensemble label is missing")
    if (metadata.get("state_1rdm") is not None
            or any(key in metadata for key in ("cosci_trdm_density", "krci_luciarel_density"))):
        raise ValueError("SCF reference archive cannot carry selected correlated-state provenance")

    wfx_source = wfx_path.resolve(strict=True)
    if file_sha256(wfx_source) != actual_wfx_sha:
        raise ValueError("SCF replay WFX changed after its digest was checked")
    parsed_wfx = _scf_wfx_headers(wfx_source)
    if (parsed_wfx["ordinal"] != wfx.get("ordinal")
            or parsed_wfx["container_density_kind"] != wfx.get("container_density_kind")
            or parsed_wfx["ensemble_label"] != wfx.get("ensemble_label")):
        raise ValueError("SCF verification receipt WFX labels differ from the digest-matched file")
    native_energy = finite(native.get("energy_hartree"), "native SCF energy")
    native_electrons = _native_int(native.get("electron_count"), "native SCF electron count")
    if (parsed_wfx["electron_count"] != native_electrons
            or metadata.get("wfx_electrons") != native_electrons
            or abs(parsed_wfx["energy_hartree"] - native_energy) > 1.0e-8):
        raise ValueError("SCF WFX electron count or energy differs from the native checkpoint")
    receipt_wfx_path_value = wfx.get("path")
    if not isinstance(receipt_wfx_path_value, str) or not receipt_wfx_path_value:
        raise ValueError("SCF verification receipt has no WFX source path")
    try:
        receipt_wfx_path = Path(receipt_wfx_path_value).resolve(strict=True)
    except FileNotFoundError as exc:
        raise ValueError("SCF verification receipt WFX source is unavailable") from exc
    if file_sha256(receipt_wfx_path) != actual_wfx_sha:
        raise ValueError("SCF verification receipt WFX source digest differs from the replay")

    checkpoint_path, checkpoint_sha = _receipt_file_hash(sources.get("checkpoint"), "SCF checkpoint")
    input_path, input_sha = _receipt_file_hash(sources.get("input"), "SCF input")
    molecule_path, molecule_sha = _receipt_file_hash(sources.get("molecule"), "SCF molecule")
    capture_path, capture_sha = _receipt_file_hash(sources.get("capture_result"), "SCF capture result")
    capture = sources.get("capture_result")
    if (not isinstance(capture, dict)
            or capture.get("checkpoint_digest_bound") is not True
            or capture.get("wfx_digest_bound") is not True):
        raise ValueError("SCF capture result does not bind both the checkpoint and WFX")
    captured_h5, captured_wfx = _capture_digests(capture_path)
    if checkpoint_sha not in captured_h5 or actual_wfx_sha not in captured_wfx:
        raise ValueError("SCF capture result artifacts differ from the selected native checkpoint/WFX")
    functional = _strict_input_functional(input_path)
    if is_ks_pbe:
        if functional != "PBE":
            raise ValueError("KS-PBE receipt input does not contain the exact .DFT PBE declaration")
    elif functional is not None:
        raise ValueError("generic v1/v2 SCF identity cannot be issued for an explicit DFT input")
    native_output_identity = None
    if is_ks_pbe:
        output_path, output_sha = _receipt_file_hash(sources.get("native_output"), "native DIRAC output")
        output_record = sources.get("native_output")
        if (not isinstance(output_record, dict)
                or output_record.get("basename") != output_path.name
                or output_record.get("capture_status") != "captured"):
            raise ValueError("KS-PBE receipt has invalid native-output provenance")
        output_basename = _capture_native_output(capture_path, output_path, output_sha)
        if output_basename != output_path.name:
            raise ValueError("KS-PBE output basename differs from its capture record")
        capture_output = capture.get("native_output")
        if (not isinstance(capture_output, dict)
                or set(capture_output) != {"path", "basename", "sha256", "capture_status"}
                or capture_output.get("basename") != output_basename
                or capture_output.get("sha256") != output_sha
                or capture_output.get("capture_status") != "captured"
                or capture_output.get("path") != str(output_path)):
            raise ValueError("KS-PBE verification receipt does not bind the captured native output")
        output_info = _strict_ks_pbe_output(output_path)
        if (checks.get("native_output_method_and_weights_match") is not True
                or abs(finite(checks.get("native_output_energy_abs_difference_hartree"),
                             "native output/checkpoint energy difference") -
                       abs(output_info["energy_hartree"] - finite(
                           native.get("energy_hartree"), "native SCF energy"))) > 1.0e-12
                or abs(output_info["energy_hartree"] - finite(
                    native.get("energy_hartree"), "native SCF energy")) > 1.0e-8):
            raise ValueError("native PBE output energy does not match the checkpoint or verification check")
        native_output_identity = {"basename": output_path.name, "sha256": output_sha}
    basis_helper = sources.get("basis_helper")
    if (not isinstance(basis_helper, dict) or not isinstance(basis_helper.get("path"), str)
            or not basis_helper["path"]):
        raise ValueError("SCF verification receipt omits its basis reconstruction helper")
    basis_helper_sha = _require_digest(basis_helper.get("sha256"), "SCF basis helper SHA-256")
    basis_helper_basename = Path(basis_helper["path"]).name
    if not basis_helper_basename:
        raise ValueError("SCF basis reconstruction helper path has no basename")

    def check_record(name: str) -> dict[str, Any]:
        record = checks.get(name)
        if not isinstance(record, dict):
            raise ValueError(f"SCF verification receipt lacks {name} comparison data")
        return record

    occupation_mode = native.get("occupation_mode")
    fractional = native.get("fractional_pair_occupations")
    if not isinstance(fractional, list):
        raise ValueError("SCF verification receipt has malformed fractional occupations")
    if reference_kind in {"SCF_AOC_REFERENCE", "KS_PBE_AOC_REFERENCE"}:
        if occupation_mode != "average_of_configuration" or not fractional:
            raise ValueError("AOC reference lacks its fractional native occupations")
        try:
            input_text = input_path.read_text(encoding="utf-8").upper()
        except (OSError, UnicodeError) as exc:
            raise ValueError("cannot read the source input for the AOC identity check") from exc
        # DIRAC compares the first seven characters of a keyword (src/dirac/dirrdn.F, the table with '.OPEN S')
        if ".OPEN S" not in input_text:
            raise ValueError("AOC reference input lacks the DIRAC .OPEN SHELL declaration")
    elif occupation_mode != "closed_or_integer_occupation" or fractional:
        raise ValueError("integer SCF reference has inconsistent native occupations")

    comparison = {
        "native_wfx_energy_abs_difference_hartree": finite(
            checks.get("native_wfx_energy_abs_difference_hartree"), "native/WFX energy difference"),
        "pair_occupations_max_scaled_difference": finite(
            check_record("native_to_wfx_pair_occupations").get("max_scaled_difference"),
            "pair-occupation comparison"),
        "pair_eigenvalues_max_scaled_difference": finite(
            check_record("native_to_wfx_pair_eigenvalues").get("max_scaled_difference"),
            "pair-energy comparison"),
        "large_1rdm_relative_frobenius_difference": finite(
            check_record("native_to_wfx_large_primitive_1rdm").get("relative_frobenius_difference"),
            "large-component native 1-RDM comparison"),
        "small_1rdm_relative_frobenius_difference": finite(
            check_record("native_to_wfx_small_primitive_1rdm").get("relative_frobenius_difference"),
            "small-component native 1-RDM comparison"),
        "phase_gauge_large_relative_frobenius_difference": finite(
            check_record("kramers_phase_rdm_invariance_large").get("relative_frobenius_difference"),
            "large-component phase-gauge comparison"),
        "phase_gauge_small_relative_frobenius_difference": finite(
            check_record("kramers_phase_rdm_invariance_small").get("relative_frobenius_difference"),
            "small-component phase-gauge comparison"),
        "density_probe_max_scaled_difference": finite(
            check_record("native_to_wfx_total_density_probes").get("max_scaled_difference"),
            "native/WFX density-probe comparison"),
        "density_probe_count": _native_int(checks.get("density_probe_count"), "density probe count"),
    }
    # The general result validator applies the same published numerical bounds.
    native_identity = {
        "energy_hartree": finite(native.get("energy_hartree"), "native SCF energy"),
        "electron_count": _native_int(native.get("electron_count"), "native SCF electron count"),
        "electron_kramers_pairs": _native_int(
            native.get("electron_kramers_pairs"), "native SCF Kramers-pair count"),
        "positronic_kramers_pairs_excluded": _native_int(
            native.get("positronic_kramers_pairs_excluded"), "excluded positronic pair count",
            minimum=0),
        "occupation_mode": occupation_mode,
        "fractional_pair_occupations": fractional,
        "dataset_sha256": native.get("dataset_sha256"),
    }
    if not isinstance(native_identity["dataset_sha256"], dict):
        raise ValueError("SCF verification receipt lacks native dataset digests")

    identity = {
        "schema": KS_PBE_STATE_IDENTITY_SCHEMA if is_ks_pbe else SCF_STATE_IDENTITY_SCHEMA,
        "reference_kind": reference_kind,
        "wfx": {
            "sha256": actual_wfx_sha, "ordinal": 1,
            "container_density_kind": "CI_UNRELAXED",
            "ensemble_label": wfx["ensemble_label"],
            "hamiltonian": "4C-DC", "kramers_mode": "KR",
        },
        "source": {
            "program": "DIRAC", "artifact_kind": "DIRAC_SCF_CHECKPOINT",
            "checkpoint_basename": checkpoint_path.name, "checkpoint_sha256": checkpoint_sha,
            "checkpoint_file_sha256_verified": True,
            "input_sha256": input_sha, "molecule_sha256": molecule_sha,
            "capture_result_sha256": capture_sha,
            "verification_receipt_schema": receipt["schema"],
            "verification_receipt_sha256": hashlib.sha256(receipt_bytes).hexdigest(),
            "basis_helper_basename": basis_helper_basename, "basis_helper_sha256": basis_helper_sha,
            "native_scf": native_identity, "comparison": comparison,
            **({"native_output_basename": native_output_identity["basename"],
                "native_output_sha256": native_output_identity["sha256"]}
               if native_output_identity is not None else {}),
        },
    }
    if is_ks_pbe:
        identity["method"] = expected_method
    if verifier_record is not None:
        identity["source"].update({
            "verifier_schema": verifier_record["schema"],
            "verifier_basename": verifier_record["basename"],
            "verifier_sha256": verifier_sha,
        })
    return identity


def _native_int(value: Any, where: str, *, minimum: int = 1) -> int:
    if type(value) is not int or value < minimum:
        raise ValueError(f"{where} must be an integer greater than or equal to {minimum}")
    return value


def finite(value: Any, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{where} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{where} must be finite")
    return result


def vector(values: Any, width: int, where: str) -> list[float]:
    if not isinstance(values, list) or len(values) != width:
        raise ValueError(f"{where} must have {width} entries")
    return [finite(value, f"{where}[{index}]") for index, value in enumerate(values)]


def rows(values: Any, width: int, where: str) -> list[list[float]]:
    if not isinstance(values, list):
        raise ValueError(f"{where} must be an array")
    return [vector(row, width, f"{where}[{index}]") for index, row in enumerate(values)]


def topology_search_metadata(topology: dict[str, Any]) -> dict[str, Any]:
    """Preserve the search decision while keeping the selected points in HDF5."""
    if "search_attempts" not in topology:
        return {}
    attempts = topology["search_attempts"]
    selected_index = topology.get("selected_search_attempt_index")
    if not isinstance(attempts, list) or type(selected_index) is not int or not 0 <= selected_index < len(attempts):
        raise ValueError("invalid selected topology search attempt")
    summaries = []
    for index, attempt in enumerate(attempts):
        if (not isinstance(attempt, dict) or attempt.get("attempt_index") != index
                or not isinstance(attempt.get("critical_points_flat14"), list)
                or attempt.get("n_written") != len(attempt["critical_points_flat14"])):
            raise ValueError("invalid critical-point search attempt record")
        summaries.append({key: value for key, value in attempt.items() if key != "critical_points_flat14"})
    selected = attempts[selected_index]
    for key in ("status", "search_flags", "counts_nbrc", "euler", "failed_local_tests", "density_floor",
                "sampled_box_face_density_max", "critical_points_flat14", "cp_description_projection"):
        if selected.get(key) != topology.get(key):
            raise ValueError(f"selected topology search attempt disagrees with {key}")
    return {
        "selected_search_attempt_index": selected_index,
        "automatic_box_expansion": topology.get("automatic_box_expansion"),
        "bond_path_tracing": topology.get("bond_path_tracing"),
        "search_attempts": summaries,
    }


def flattened(matrix: Sequence[Sequence[float]]) -> list[float]:
    return [float(value) for row in matrix for value in row]


def available(value: float, unit: str, description: str | None = None) -> dict[str, Any]:
    result: dict[str, Any] = {"unit": unit, "status": "available", "value": finite(value, "quantity")}
    if description:
        result["description"] = description
    return result


def unavailable(unit: str, reason: str) -> dict[str, Any]:
    return {"unit": unit, "status": "indeterminate", "value": None, "reason": reason}


def not_computed(unit: str, reason: str) -> dict[str, Any]:
    return {"unit": unit, "status": "not_computed", "value": None, "reason": reason}


def selected_state(value: Any) -> dict[str, Any] | None:
    if value is None:
        return None
    if isinstance(value, list) and len(value) == 2:
        value = {"root": value[0], "kind": value[1]}
    if not isinstance(value, dict):
        raise ValueError("state_1rdm must identify a root and density kind")
    if value.get("kind") == "MP2_UNRELAXED":
        if type(value.get("wfx_state")) is not int or value["wfx_state"] != 1 or "root" in value:
            raise ValueError("MP2 state_1rdm must identify the sole WFX ordinal")
        return value
    if value.get("kind") == LUCIAREL_KIND:
        expected = {
            "wfx_state", "root", "input_symmetry_index", "standard_symmetry_index",
            "solver_symmetry_index", "n_representation_shift", "kind",
        }
        if "density_nz" in value:
            expected.add("density_nz")
            if type(value["density_nz"]) is not int or value["density_nz"] not in (1, 2):
                raise ValueError("LUCIAREL state_1rdm requires a supported native DENS1 layout")
        spin_fields = {
            "spin_multiplicity", "spin_multiplicity_status", "reference_alpha_electrons",
            "reference_beta_electrons", "reference_spin_projection_status",
            "reference_spin_projection_source",
        }
        present_spin_fields = spin_fields & set(value)
        if present_spin_fields:
            if present_spin_fields != spin_fields:
                raise ValueError("LUCIAREL state_1rdm requires the complete typed spin-reference record")
            expected |= spin_fields
            if (value["spin_multiplicity"] is not None
                    or value["spin_multiplicity_status"] != LUCIAREL_SPIN_MULTIPLICITY_STATUS
                    or value["reference_spin_projection_status"] != "reference_only"):
                raise ValueError("LUCIAREL selected relativistic spin multiplicity must be explicitly unknown")
            alpha = value["reference_alpha_electrons"]
            beta = value["reference_beta_electrons"]
            source = (LUCIAREL_REFERENCE_SPIN_SOURCE_PREFIX
                      + f"{alpha} doubly occupied Kramers pairs in the native closed-shell SCF reference")
            if (type(alpha) is not int or type(beta) is not int or alpha < 0 or beta < 0
                    or alpha != beta or value["reference_spin_projection_source"] != source):
                raise ValueError("LUCIAREL state_1rdm reference spin counts lack exact native SCF provenance")
        if set(value) != expected:
            raise ValueError("LUCIAREL state_1rdm must carry the exact root and three symmetry indices")
        positive = (
            "wfx_state", "root", "input_symmetry_index",
            "standard_symmetry_index", "solver_symmetry_index",
        )
        if any(type(value.get(key)) is not int or value[key] < 1 for key in positive):
            raise ValueError("LUCIAREL state_1rdm indices must be positive JSON integers")
        shift = value.get("n_representation_shift")
        if type(shift) is not int or shift < 0:
            raise ValueError("LUCIAREL state_1rdm representation shift must be a nonnegative integer")
        if (value["wfx_state"] != 1
                or value["standard_symmetry_index"] != value["input_symmetry_index"] + shift):
            raise ValueError("LUCIAREL state_1rdm has inconsistent WFX or shifted symmetry indices")
        return value
    root, kind = value.get("root"), value.get("kind")
    if isinstance(root, str) and root.isdecimal():
        root = int(root)
    if type(root) is not int or root < 1 or kind not in (
            "CI_UNRELAXED", "ZVEC_RELAXED", "CCSDG_LAMBDA_UNRELAXED", "KRMC_NATURAL_UNRELAXED",
            "KRCI_GASCIP_UNRELAXED", "COSCI_GOSCIP_UNRELAXED"):
        raise ValueError("state_1rdm must identify a positive root and a recognized density kind")
    if kind == "COSCI_GOSCIP_UNRELAXED":
        symmetry = value.get("symmetry")
        if (type(value.get("wfx_state")) is not int or value["wfx_state"] != 1
                or type(symmetry) is not int or symmetry < 1):
            raise ValueError("COSCI state_1rdm must identify WFX ordinal 1 and a positive root/symmetry")
    return {**value, "root": root, "kind": kind}


def _validate_luciarel_density(metadata: dict[str, Any], state: dict[str, Any], actual_wfx_sha: str) -> None:
    """Check the selected native DENS1 provenance before it enters a packed result."""
    record = metadata.get("krci_luciarel_density")
    j0 = metadata.get("j0_evidence")
    if not isinstance(record, dict):
        raise ValueError("LUCIAREL result lacks raw native checkpoint-density provenance")

    native_layout_fields = {"density_nz", "density_convention"}
    if "density_nz" in state:
        if (type(record.get("density_nz")) is not int or record["density_nz"] != state["density_nz"]
                or record.get("density_convention") != LUCIAREL_NATIVE_DENSITY_CONVENTION):
            raise ValueError("LUCIAREL native DENS1 layout differs from the selected WFX identity")
    elif record.keys() & native_layout_fields:
        raise ValueError("LUCIAREL result has native DENS1 layout fields absent from the selected WFX identity")

    spin_fields = {
        "spin_multiplicity", "spin_multiplicity_status", "reference_alpha_electrons",
        "reference_beta_electrons", "reference_spin_projection_status",
        "reference_spin_projection_source",
    }
    state_spin_fields = spin_fields & set(state)
    record_spin_fields = spin_fields & set(record)
    if state_spin_fields:
        if state_spin_fields != spin_fields or record_spin_fields != spin_fields:
            raise ValueError("LUCIAREL spin provenance must be complete in both native and selected-state records")
        for key in spin_fields:
            if record.get(key) != state.get(key) or type(record.get(key)) is not type(state.get(key)):
                raise ValueError(f"LUCIAREL spin provenance {key} differs from the selected WFX state")
        alpha = record["reference_alpha_electrons"]
        beta = record["reference_beta_electrons"]
        if (type(alpha) is not int or type(beta) is not int
                or alpha + beta != record.get("electron_count")):
            raise ValueError("LUCIAREL reference-only spin counts do not close to the native electron count")
    elif record_spin_fields:
        raise ValueError("LUCIAREL result has spin provenance absent from the selected WFX identity")

    paired_integer_fields = {
        "wfx_state": state["wfx_state"],
        "state_root": state["root"],
        "input_symmetry_index": state["input_symmetry_index"],
        "standard_symmetry_index": state["standard_symmetry_index"],
        "solver_symmetry_index": state["solver_symmetry_index"],
        "n_representation_shift": state["n_representation_shift"],
    }
    for key, expected in paired_integer_fields.items():
        if type(record.get(key)) is not int or record[key] != expected:
            raise ValueError(f"LUCIAREL provenance {key} differs from the selected WFX state")

    for key in ("native_result_valid", "state_converged", "solver_converged", "nooccn_density_run"):
        if type(record.get(key)) is not int or record[key] != 1:
            raise ValueError(f"LUCIAREL native provenance requires {key}=1")
    solver_roots = record.get("solver_n_roots")
    if type(solver_roots) is not int or solver_roots < state["root"]:
        raise ValueError("LUCIAREL selected root is outside the converged native solver roots")
    if type(record.get("idenslr_state")) is not int or record["idenslr_state"] != state["root"]:
        raise ValueError("LUCIAREL DENS1 root differs from the selected solver root")
    if type(record.get("state_symmetry")) is not int or record["state_symmetry"] != state["input_symmetry_index"]:
        raise ValueError("LUCIAREL source symmetry alias differs from the .CIROOTS input index")

    energy_convention = record.get("energy_convention")
    if (energy_convention != LUCIAREL_ROOT_TABLE_ENERGY_CONVENTION
            and (energy_convention != LUCIAREL_ENERGY_CONVENTION or state["root"] != 1 or solver_roots != 1)):
        raise ValueError("LUCIAREL energy convention does not match the selected root layout")
    if (record.get("rdm_kind") != LUCIAREL_KIND
            or record.get("rdm_convention") != LUCIAREL_RDM_CONVENTION
            or record.get("basis_order") != LUCIAREL_BASIS_ORDER
            or record.get("density_source") != LUCIAREL_DENSITY_SOURCE
            or record.get("restart_provenance") != LUCIAREL_RESTART_PROVENANCE
            or record.get("rdm_used_unmodified") is not True
            or record.get("density_was_renormalized") is not False):
        raise ValueError("LUCIAREL raw density/operator/restart provenance is unsupported or contradictory")
    if not isinstance(j0, dict) or j0.get("definition") != "J0 = rho_L + rho_S":
        raise ValueError("LUCIAREL result lacks full-spinor J0 evidence")
    if metadata.get("density_representation") != "selected_spinor_1rdm":
        raise ValueError("LUCIAREL result does not identify its selected full-spinor 1-RDM")

    electron_count = record.get("electron_count")
    active_electrons = record.get("n_active_electrons")
    active_spinors = record.get("n_active_spinors")
    inactive_pairs = record.get("n_inactive_kramers_pairs")
    wfx_electrons = metadata.get("wfx_electrons")
    if (type(electron_count) is not int or type(wfx_electrons) is not int
            or electron_count != wfx_electrons
            or type(active_electrons) is not int or active_electrons < 0
            or type(active_spinors) is not int or active_spinors < 1
            or type(inactive_pairs) is not int or inactive_pairs < 0
            or active_electrons + 2 * inactive_pairs != electron_count
            or active_electrons > active_spinors):
        raise ValueError("LUCIAREL active and inactive populations do not close to the WFX electron count")

    kp_to_iorb = record.get("kp_to_iorb")
    active_map = record.get("molfdir_to_spinor")
    dimension = record.get("rdm_dimension_spinors")
    if (type(dimension) is not int or dimension < 1
            or not isinstance(kp_to_iorb, list) or len(kp_to_iorb) * 2 != dimension
            or any(type(index) is not int or index < 1 for index in kp_to_iorb)
            or len(set(kp_to_iorb)) != len(kp_to_iorb)
            or not isinstance(active_map, list) or len(active_map) != active_spinors
            or any(type(index) is not int or index < 1 or index > dimension for index in active_map)
            or len(set(active_map)) != len(active_map)):
        raise ValueError("LUCIAREL canonical Kramers-pair or active-to-spinor maps are invalid")

    checkpoint_hash = record.get("checkpoint_sha256")
    checkpoint_name = record.get("checkpoint_basename")
    if not isinstance(checkpoint_hash, str) or re.fullmatch(r"[0-9a-f]{64}", checkpoint_hash) is None:
        raise ValueError("LUCIAREL provenance has no valid native checkpoint SHA-256")
    if (not isinstance(checkpoint_name, str) or not checkpoint_name
            or Path(checkpoint_name).name != checkpoint_name):
        raise ValueError("LUCIAREL checkpoint basename is invalid")

    energy = finite(record.get("energy_hartree"), "LUCIAREL selected-root energy")
    trace = finite(record.get("trace_from_rdm"), "LUCIAREL 1-RDM trace")
    trace_error = finite(record.get("trace_error"), "LUCIAREL native trace error")
    hermiticity = finite(record.get("hermiticity_residual"), "LUCIAREL Hermiticity residual")
    occupation_min = finite(record.get("natural_occupation_min"), "LUCIAREL minimum occupation")
    occupation_max = finite(record.get("natural_occupation_max"), "LUCIAREL maximum occupation")
    tolerance = 1.0e-9 * max(1.0, float(electron_count))
    if (abs(trace - electron_count) > tolerance or abs(trace_error) > tolerance
            or hermiticity < 0.0 or occupation_min < -1.0e-12
            or occupation_max > 1.0 + 1.0e-12 or occupation_min > occupation_max):
        raise ValueError("LUCIAREL trace, Hermiticity or natural-occupation provenance is inconsistent")
    source_wfx_sha = record.get("source_wfx_sha256")
    if source_wfx_sha is not None and source_wfx_sha != actual_wfx_sha:
        raise ValueError("LUCIAREL density provenance refers to a different WFX digest")


def _validate_cosci_signed_channels(metadata: dict[str, Any], cosci: dict[str, Any]) -> dict[str, Any]:
    """Validate the signed COSCI AIM channels and return scalar HDF provenance."""
    import numpy as np

    evidence = metadata.get("cosci_signed_channel_evidence")
    if (not isinstance(evidence, dict)
            or evidence.get("schema") != "cosci_signed_channel_replay.v1"
            or evidence.get("aim_signed_weight_mode") is not True
            or evidence.get("channel_weights_were_clipped") is not False
            or evidence.get("source_matrix_was_modified") is not False
            or evidence.get("density_was_renormalized") is not False):
        raise ValueError("COSCI signed AIM replay lacks its no-clipping preservation evidence")
    if (cosci.get("signed_roundoff_admissible") is not True
            or cosci.get("rdm_used_unmodified") is not True
            or cosci.get("density_was_renormalized") is not False):
        raise ValueError("COSCI signed AIM spectrum does not carry the selected roundoff-only proof")
    probe = evidence.get("native_behavior_probe")
    if not isinstance(probe, dict) or probe.get("passed") is not True:
        raise ValueError("COSCI signed AIM replay lacks a passing native negative-weight behavior probe")
    probe_error = finite(probe.get("max_relative_error"), "native signed behavior-probe error")
    if probe_error > 2.0e-12:
        raise ValueError("native signed behavior probe exceeds its analytic comparison tolerance")

    def matrix(name, shape):
        values = np.asarray(evidence.get(name), dtype=np.float64)
        if values.shape != shape or not np.all(np.isfinite(values)):
            raise ValueError(f"COSCI signed evidence {name} has invalid shape or non-finite values")
        return values

    dimension = cosci.get("rdm_dimension_spinors")
    support = cosci.get("rdm_eigensolver_support_spinors")
    if type(dimension) is not int or dimension < 1 or type(support) is not int or not 1 <= support <= dimension:
        raise ValueError("COSCI signed density has invalid WFX or eigensolver dimensions")
    rdm_re = matrix("full_source_rdm_real", (dimension, dimension))
    rdm_im = matrix("full_source_rdm_imag", (dimension, dimension))
    occupations = matrix("natural_occupations_e", (support,))
    vectors_re = matrix("natural_vectors_real", (dimension, support))
    vectors_im = matrix("natural_vectors_imag", (dimension, support))
    coefficients = np.asarray(evidence.get("normalized_scalar_channel_coefficients"), dtype=np.float64)
    weights = matrix("effective_signed_channel_weights_e", (len(coefficients),))
    primitive_centers = evidence.get("primitive_centers_zero_based")
    primitive_angular = evidence.get("primitive_angular_momenta_xyz")
    primitive_exponents = evidence.get("primitive_exponents_bohr_minus2")
    channel_labels = evidence.get("channel_labels")
    if (coefficients.ndim != 2 or coefficients.shape[0] < 1 or coefficients.shape[1] < 1
            or not np.all(np.isfinite(coefficients))
            or not isinstance(channel_labels, list) or len(channel_labels) != coefficients.shape[0]
            or not isinstance(primitive_centers, list) or len(primitive_centers) != coefficients.shape[1]
            or any(type(center) is not int or center < 0 for center in primitive_centers)
            or not isinstance(primitive_angular, list) or len(primitive_angular) != coefficients.shape[1]
            or any(not isinstance(item, list) or len(item) != 3
                   or any(type(momentum) is not int or momentum < 0 for momentum in item)
                   for item in primitive_angular)
            or not isinstance(primitive_exponents, list) or len(primitive_exponents) != coefficients.shape[1]
            or not np.all(np.isfinite(np.asarray(primitive_exponents, dtype=np.float64)))
            or np.any(np.asarray(primitive_exponents, dtype=np.float64) <= 0.0)):
        raise ValueError("COSCI signed scalar channels do not match their stored primitive basis")
    if (not np.allclose(occupations, np.asarray(cosci.get("natural_occupations_e", occupations)), rtol=0.0, atol=0.0)
            or int(np.count_nonzero(occupations < 0.0)) != cosci.get("negative_occupation_count")
            or float(np.min(occupations)) != float(cosci.get("natural_occupation_min"))
            or float(np.max(occupations)) != float(cosci.get("natural_occupation_max"))
            or not math.isclose(float(-occupations[occupations < 0.0].sum()),
                                float(cosci.get("negative_occupation_l1", 0.0)), rel_tol=1e-8, abs_tol=1e-30)):
        raise ValueError("COSCI signed HDF channels disagree with the recorded occupation proof")
    bound = float(cosci.get("occupation_bound_tolerance", math.nan))
    negative_l1 = float(-occupations[occupations < 0.0].sum())
    if (not math.isfinite(bound) or bound <= 0.0 or negative_l1 > bound
            or float(np.min(occupations)) < -bound):
        raise ValueError("COSCI signed HDF occupations exceed their roundoff-only admissibility bound")
    source_rdm = rdm_re + 1j * rdm_im
    eigenvectors = vectors_re + 1j * vectors_im
    reconstructed = (eigenvectors * occupations[None, :]) @ eigenvectors.conj().T
    residual = reconstructed - source_rdm
    residual_max = float(np.max(np.abs(residual)))
    residual_frobenius = float(np.linalg.norm(residual))
    recorded_max = finite(cosci.get("rdm_spectral_reconstruction_max_abs"),
                          "COSCI spectral reconstruction maximum residual")
    recorded_frobenius = finite(cosci.get("rdm_spectral_reconstruction_frobenius"),
                                 "COSCI spectral reconstruction Frobenius residual")
    reconstruction_bound = 100.0 * np.finfo(np.float64).eps * dimension * max(
        1.0, float(np.max(np.abs(source_rdm)))
    )
    if (recorded_max < 0.0 or recorded_frobenius < 0.0
            or not math.isfinite(residual_max) or not math.isfinite(residual_frobenius)
            or recorded_max > reconstruction_bound or recorded_frobenius > reconstruction_bound
            or residual_max > reconstruction_bound or residual_frobenius > reconstruction_bound):
        raise ValueError("COSCI signed HDF eigensystem exceeds its scale-based spectral residual bound")
    if int(np.count_nonzero(weights < 0.0)) != evidence.get("negative_channel_count"):
        raise ValueError("COSCI signed channel count disagrees with its HDF evidence")
    recorded_negative_weight = finite(evidence.get("negative_channel_weight_sum_e"),
                                      "COSCI negative channel-weight sum")
    actual_negative_weight = float(np.sum(weights[weights < 0.0]))
    if not math.isclose(recorded_negative_weight, actual_negative_weight, rel_tol=1.0e-12, abs_tol=1.0e-30):
        raise ValueError("COSCI negative channel weights disagree with their scalar proof")

    return {
        key: value for key, value in evidence.items()
        if key not in {
            "full_source_rdm_real", "full_source_rdm_imag", "natural_occupations_e",
            "natural_vectors_real", "natural_vectors_imag", "normalized_scalar_channel_coefficients",
            "effective_signed_channel_weights_e", "primitive_centers_zero_based",
            "primitive_angular_momenta_xyz", "primitive_exponents_bohr_minus2",
        }
    }


def make_result(replay_path: Path, wfx_override: Path | None = None, *,
                exact_state: Any | None = None,
                state_source_receipt: Path | None = None,
                state_checkpoint: Path | None = None,
                scf_reference_receipt: Path | None = None) -> dict[str, Any]:
    replay_bytes = replay_path.read_bytes()
    replay = json.loads(replay_bytes)
    wfx_path = (wfx_override or Path(replay["wfx"])).resolve(strict=True)
    actual_wfx_sha = file_sha256(wfx_path)
    if actual_wfx_sha != replay.get("wfx_sha256"):
        raise ValueError("WFX digest does not match the replay record")

    metadata = replay
    state = selected_state(metadata.get("state_1rdm"))
    cosci_signed_evidence = None
    if state is not None and state["kind"] == "CCSDG_LAMBDA_UNRELAXED":
        ccsdg = metadata.get("ccsdg_density")
        j0 = metadata.get("j0_evidence")
        if (not isinstance(ccsdg, dict) or ccsdg.get("kind") != state["kind"]
                or ccsdg.get("selected_root") != state["root"]
                or ccsdg.get("rdm_used_unmodified") is not True
                or not isinstance(j0, dict) or j0.get("definition") != "J0 = rho_L + rho_S"):
            raise ValueError("CCSDG result lacks matching selected-root density and J0 evidence")
    if state is not None and state["kind"] == "KRMC_NATURAL_UNRELAXED":
        krmc = metadata.get("krmc_natural_density")
        j0 = metadata.get("j0_evidence")
        if (not isinstance(krmc, dict) or krmc.get("kind") != state["kind"]
                or krmc.get("state_root") != state["root"] or krmc.get("selected_root") != state["root"]
                or krmc.get("electron_count") != metadata.get("wfx_electrons")
                or krmc.get("rdm_used_unmodified") is not True or krmc.get("density_was_renormalized") is not False
                or metadata.get("density_representation") != "selected_spinor_1rdm"
                or not isinstance(j0, dict) or j0.get("definition") != "J0 = rho_L + rho_S"):
            raise ValueError("KR-MCSCF result lacks matching selected natural spinor density evidence")
    if state is not None and state["kind"] == "KRCI_GASCIP_UNRELAXED":
        krci = metadata.get("krci_gascip_density")
        j0 = metadata.get("j0_evidence")
        symmetry = state.get("symmetry")
        if (type(symmetry) is not int or symmetry < 1 or state.get("wfx_state") != 1
                or not isinstance(krci, dict) or krci.get("wfx_state") != state["wfx_state"]
                or krci.get("state_root") != state["root"] or krci.get("selected_root") != state["root"]
                or krci.get("state_symmetry") != symmetry
                or krci.get("electron_count") != metadata.get("wfx_electrons")
                or krci.get("rdm_used_unmodified") is not True or krci.get("density_was_renormalized") is not False
                or metadata.get("density_representation") != "selected_spinor_1rdm"
                or not isinstance(j0, dict) or j0.get("definition") != "J0 = rho_L + rho_S"):
            raise ValueError("KRCI GASCIP result lacks matching selected-root spinor density and J0 evidence")
    if state is not None and state["kind"] == LUCIAREL_KIND:
        _validate_luciarel_density(metadata, state, actual_wfx_sha)
    if state is not None and state["kind"] == "COSCI_GOSCIP_UNRELAXED":
        cosci = metadata.get("cosci_trdm_density")
        j0 = metadata.get("j0_evidence")
        symmetry = state["symmetry"]
        if (not isinstance(cosci, dict) or cosci.get("kind") != state["kind"]
                or cosci.get("density_kind") != state["kind"]
                or cosci.get("density_type") != "CI_UNRELAXED_DIAGONAL_STANDALONE_COSCI_GOSCIP_1RDM"
                or cosci.get("source_program") not in COSCI_SOURCE_PROGRAMS
                or cosci.get("wfx_state") != 1 or cosci.get("selected_wfx_state") != 1
                or cosci.get("state_root") != state["root"]
                or cosci.get("selected_state_root") != state["root"]
                or cosci.get("state_symmetry") != symmetry
                or cosci.get("selected_state_symmetry") != symmetry
                or cosci.get("source_wfx_sha256") != actual_wfx_sha
                or cosci.get("electron_count") != metadata.get("wfx_electrons")
                or cosci.get("rdm_used_unmodified") is not True
                or cosci.get("density_was_renormalized") is not False
                or cosci.get("exact_zero_support_restriction") is not True
                or metadata.get("density_representation") != "selected_spinor_1rdm"
                or not isinstance(j0, dict) or j0.get("definition") != "J0 = rho_L + rho_S"):
            raise ValueError("COSCI result lacks matching root/symmetry, WFX digest or selected-spinor evidence")
        if cosci.get("negative_occupation_count", 0) > 0:
            cosci_signed_evidence = _validate_cosci_signed_channels(metadata, cosci)
    if state is not None and state["kind"] == "MP2_UNRELAXED":
        mp2 = metadata.get("mp2_unrelaxed_density")
        j0 = metadata.get("j0_evidence")
        if (not isinstance(mp2, dict) or mp2.get("wfx_state") != state["wfx_state"]
                or mp2.get("reference_density_added") != 1
                or mp2.get("reference_electrons") != metadata.get("wfx_electrons")
                or abs(finite(mp2.get("density_trace"), "MP2 density trace") -
                       finite(metadata.get("wfx_electrons"), "WFX electron count")) > 1e-8
                or mp2.get("rdm_used_unmodified") is not True or mp2.get("density_was_renormalized") is not False
                or metadata.get("density_representation") != "selected_spinor_1rdm"
                or not isinstance(j0, dict) or j0.get("definition") != "J0 = rho_L + rho_S"):
            raise ValueError("MP2 result lacks matching total spinor density and J0 evidence")
    if state_source_receipt is not None and exact_state is None:
        raise ValueError("--state-source-receipt requires --exact-state")
    if state_checkpoint is not None and exact_state is None:
        raise ValueError("--state-checkpoint requires --exact-state")
    if scf_reference_receipt is not None and any(
            value is not None for value in (exact_state, state_source_receipt, state_checkpoint)):
        raise ValueError("--scf-reference-receipt is a separate root-free identity route")
    state_identity = None
    if exact_state is not None:
        requested_state = _exact_state_object(exact_state)
        if state_checkpoint is not None and requested_state["kind"] != LUCIAREL_KIND:
            raise ValueError("--state-checkpoint is only supported for exact LUCIAREL states")
        state_identity = _strict_state_identity(
            metadata, replay_path, wfx_path, actual_wfx_sha, exact_state, state_source_receipt,
            state_checkpoint,
        )
    elif scf_reference_receipt is not None:
        state_identity = _strict_scf_reference_identity(
            scf_reference_receipt.resolve(strict=True), metadata, wfx_path, actual_wfx_sha)
    selector = "Density-gradient critical points and basins from the archived DIRAC WFX state."
    if state is not None:
        if state["kind"] == "MP2_UNRELAXED":
            selector = "Density-gradient critical points and basins from the unrelaxed MP2 ground-state density."
        elif state["kind"] == "KRCI_GASCIP_UNRELAXED":
            selector = (f"Density-gradient critical points and basins from KRCI GASCIP root {state['root']}"
                        f" in symmetry sector {state['symmetry']}.")
        elif state["kind"] == LUCIAREL_KIND:
            selector = (
                f"Density-gradient critical points and basins from LUCIAREL KRCI root {state['root']}: "
                f".CIROOTS input symmetry {state['input_symmetry_index']}, standard root-table symmetry "
                f"{state['standard_symmetry_index']}, LUCIAREL solver symmetry {state['solver_symmetry_index']} "
                f"(representation shift {state['n_representation_shift']})."
            )
        elif state["kind"] == "COSCI_GOSCIP_UNRELAXED":
            selector = (f"Density-gradient critical points and basins from standalone COSCI/GOSCIP root "
                        f"{state['root']} in symmetry sector {state['symmetry']}.")
        else:
            selector = f"Density-gradient critical points and basins from root {state['root']} ({state['kind']})."
    elif state_identity is not None and state_identity["schema"] in {
            SCF_STATE_IDENTITY_SCHEMA, KS_PBE_STATE_IDENTITY_SCHEMA}:
        if state_identity["reference_kind"] == "SCF_AOC_REFERENCE":
            selector = "Density-gradient critical points and basins from the native DIRAC average-of-configuration SCF reference."
        elif state_identity["reference_kind"] == "KS_PBE_AOC_REFERENCE":
            selector = "Density-gradient critical points and basins from the native DIRAC Kohn-Sham PBE average-of-configuration reference."
        elif state_identity["reference_kind"] == "KS_PBE_REFERENCE":
            selector = "Density-gradient critical points and basins from the native DIRAC Kohn-Sham PBE reference."
        else:
            selector = "Density-gradient critical points and basins from the native DIRAC SCF reference."
    topology = metadata["topology"]
    basin_result = metadata.get("basin_integration")
    if basin_result is not None and not isinstance(basin_result, dict):
        raise ValueError("basin_integration must be an object when present")
    basin_reuse = metadata.get("basin_integration_reuse")
    if basin_reuse is not None:
        if not isinstance(basin_reuse, dict) or basin_reuse.get("reused") is not True or basin_result is None:
            raise ValueError("basin_integration_reuse must identify a reused basin integration")
        for key in ("source_wfx_sha256", "source_result_sha256", "source_manifest_sha256", "source_hdf5_sha256",
                    "field_sha256", "topology_sha256"):
            digest = basin_reuse.get(key)
            if not isinstance(digest, str) or re.fullmatch(r"[0-9a-f]{64}", digest) is None:
                raise ValueError(f"basin_integration_reuse has no valid {key}")
        if (basin_reuse.get("aim_library_sha256") != metadata.get("library_sha256")
                or basin_reuse.get("aim_worker_ceiling") != metadata.get("aim_worker_ceiling")
                or basin_reuse.get("basin_symmetry_mode") != metadata.get("basin_symmetry_mode")):
            raise ValueError("reused basin integration has different library, worker or symmetry provenance")

    nuclei = rows(metadata["coordinates_bohr"], 3, "coordinates_bohr")
    charges = [finite(value, f"nuclear_charges[{index}]")
               for index, value in enumerate(metadata["nuclear_charges"])]
    if len(nuclei) != len(charges):
        raise ValueError("nuclear coordinate and charge counts differ")
    with wfx_path.open(encoding="utf-8", errors="replace") as stream:
        wfx_header = stream.read(65536)
    names = re.search(r"<Nuclear Names>\s*(.*?)\s*</Nuclear Names>", wfx_header, flags=re.S)
    nuclear_labels = [line.strip() for line in names[1].splitlines() if line.strip()] if names else []
    if len(nuclear_labels) != len(nuclei):
        nuclear_labels = []

    critical_points = rows(topology["critical_points_flat14"], 14, "critical_points_flat14")
    cp_projection = topology.get("cp_description_projection")
    if cp_projection is not None:
        if not isinstance(cp_projection, dict):
            raise ValueError("CP description projection must be an object")
        requested, active, count = (cp_projection.get(key) for key in
                                    ("requested", "exact_operation_path", "descriptions_projected"))
        if (type(requested) is not bool or type(active) is not bool or type(count) is not int or count < 0
                or (active and not requested) or (count and not active)
                or cp_projection.get("seed_schedule") != "full"):
            raise ValueError("invalid CP description projection report")
    basins = basin_result["basins"] if basin_result is not None else []

    arrays: dict[str, Any] = {}
    quantities: dict[str, Any] = {}

    def store(name: str, values: Sequence[float], shape: Sequence[int], unit: str,
              description: str | None = None) -> None:
        arrays[name] = rio.inline_array(values, shape, unit, description)
        quantities[name] = {"unit": unit, "status": "available", "array": name}

    store("nuclear_coordinates", flattened(nuclei), [len(nuclei), 3], "bohr",
          "Nuclear coordinates in the Cartesian molecular frame.")
    store("nuclear_charges", charges, [len(charges)], "elementary_charge",
          "Charges recorded by the WFX, including effective charges in pseudopotential calculations.")

    cosci_signed_array_refs = None
    if cosci_signed_evidence is not None:
        evidence = metadata["cosci_signed_channel_evidence"]
        dimension = len(evidence["full_source_rdm_real"])
        support = len(evidence["natural_occupations_e"])
        channel_count = len(evidence["effective_signed_channel_weights_e"])
        primitive_count = len(evidence["primitive_centers_zero_based"])
        channel_coefficients = evidence["normalized_scalar_channel_coefficients"]
        if len(channel_coefficients) != channel_count or any(len(row) != primitive_count for row in channel_coefficients):
            raise ValueError("COSCI signed channel coefficient array has inconsistent dimensions")
        cosci_signed_array_refs = {
            "source_rdm_real": "cosci_source_rdm_real",
            "source_rdm_imag": "cosci_source_rdm_imag",
            "natural_occupations": "cosci_natural_occupations",
            "natural_vectors_real": "cosci_natural_vectors_real",
            "natural_vectors_imag": "cosci_natural_vectors_imag",
            "normalized_channel_coefficients": "cosci_normalized_channel_coefficients",
            "effective_signed_channel_weights": "cosci_effective_signed_channel_weights",
            "primitive_centers": "cosci_primitive_centers",
            "primitive_angular_momenta": "cosci_primitive_angular_momenta",
            "primitive_exponents": "cosci_primitive_exponents",
        }
        store(cosci_signed_array_refs["source_rdm_real"], flattened(evidence["full_source_rdm_real"]),
              [dimension, dimension], "electron", "Real part of the complete source COSCI spinor 1-RDM.")
        store(cosci_signed_array_refs["source_rdm_imag"], flattened(evidence["full_source_rdm_imag"]),
              [dimension, dimension], "electron", "Imaginary part of the complete source COSCI spinor 1-RDM.")
        store(cosci_signed_array_refs["natural_occupations"], evidence["natural_occupations_e"],
              [support], "electron", "Unclipped signed eigenvalues of the exact-support COSCI 1-RDM.")
        store(cosci_signed_array_refs["natural_vectors_real"], flattened(evidence["natural_vectors_real"]),
              [dimension, support], "1", "Real part of the retained complex natural-spinor eigenvectors.")
        store(cosci_signed_array_refs["natural_vectors_imag"], flattened(evidence["natural_vectors_imag"]),
              [dimension, support], "1", "Imaginary part of the retained complex natural-spinor eigenvectors.")
        store(cosci_signed_array_refs["normalized_channel_coefficients"], flattened(channel_coefficients),
              [channel_count, primitive_count], "basis_coefficient",
              "Overlap-normalized real scalar channels used by the native signed-weight AIM kernel.")
        store(cosci_signed_array_refs["effective_signed_channel_weights"], evidence["effective_signed_channel_weights_e"],
              [channel_count], "electron", "Signed channel weights after overlap normalization; no clipping.")
        store(cosci_signed_array_refs["primitive_centers"], evidence["primitive_centers_zero_based"],
              [primitive_count], "index", "Zero-based nuclear center indices for the stored scalar channels.")
        store(cosci_signed_array_refs["primitive_angular_momenta"],
              flattened(evidence["primitive_angular_momenta_xyz"]), [primitive_count, 3], "1",
              "Cartesian primitive angular momenta for the stored scalar channels.")
        store(cosci_signed_array_refs["primitive_exponents"], evidence["primitive_exponents_bohr_minus2"],
              [primitive_count], "bohr^-2", "Gaussian exponents for the stored scalar channels.")
        cosci_signed_evidence["hdf5_arrays"] = cosci_signed_array_refs

    cp_coordinates = [point[:3] for point in critical_points]
    store("critical_point_coordinates", flattened(cp_coordinates), [len(critical_points), 3], "bohr")
    store("critical_point_density", [point[3] for point in critical_points],
          [len(critical_points)], "electron/bohr^3")
    store("critical_point_gradient_norm", [point[4] for point in critical_points],
          [len(critical_points)], "electron/bohr^4")
    store("critical_point_hessian_eigenvalues", flattened([point[5:8] for point in critical_points]),
          [len(critical_points), 3], "electron/bohr^5",
          "Ascending Hessian eigenvalues for each listed critical point.")
    store("critical_point_laplacian", [point[8] for point in critical_points],
          [len(critical_points)], "electron/bohr^5")
    store("critical_point_test_radius", [point[9] for point in critical_points],
          [len(critical_points)], "bohr",
          "Reported radius estimate for the sampled local contraction test; this is not a proof radius.")

    basin_properties = {
        "basin_population": ("population_e", "electron"),
        "basin_charge": ("charge_e", "elementary_charge"),
        "basin_dipole": ("dipole_e_bohr", "elementary_charge*bohr"),
        "basin_G": ("G_hartree", "hartree"),
        "basin_K": ("K_hartree", "hartree"),
        "basin_L": ("L_hartree", "hartree"),
        "basin_radial_population_error": ("radial_error_e", "electron"),
        "basin_radial_L_error": ("radial_error_L_hartree", "hartree"),
    }
    for quantity, (field, unit) in basin_properties.items():
        if basin_result is None:
            quantities[quantity] = not_computed(unit, "The WFX replay stopped after critical-point search.")
            continue
        values = [basin[field] for basin in basins]
        if field == "dipole_e_bohr":
            parsed = rows(values, 3, field)
            store(quantity, flattened(parsed), [len(parsed), 3], unit)
        else:
            parsed_values = [finite(value, f"{field}[{index}]")
                             for index, value in enumerate(values)]
            store(quantity, parsed_values, [len(parsed_values)], unit)

    angular_errors = [basin.get("angular_error_e") for basin in basins]
    if basin_result is None:
        quantities["basin_angular_population_error"] = not_computed(
            "electron", "The WFX replay stopped after critical-point search.")
    elif all(value is not None and math.isfinite(float(value)) for value in angular_errors):
        store("basin_angular_population_error", [float(value) for value in angular_errors],
              [len(angular_errors)], "electron")
    else:
        quantities["basin_angular_population_error"] = unavailable(
            "electron", "At least one basin has no finite embedded angular-error estimate.")

    quantities.update({
        "electron_count": available(metadata["n_electrons"], "electron"),
        "critical_point_count": available(len(critical_points), "count"),
        "euler_sum": available(topology["euler"], "count"),
        "basin_count": (available(len(basins), "count") if basin_result is not None else
                        not_computed("count", "The WFX replay stopped after critical-point search.")),
    })
    for name, field, unit, description in (
        ("raw_population_sum", "population_sum_e", "electron", "Unnormalized sum of integrated basin populations."),
        ("raw_population_residual", "raw_closure_e", "electron", "Population sum minus the wavefunction electron count."),
        ("raw_sum_L", "raw_sum_L_hartree", "hartree", "Unnormalized sum of basin Lagrangians."),
    ):
        value = basin_result.get(field) if basin_result is not None else None
        if basin_result is None:
            quantities[name] = not_computed(unit, "The WFX replay stopped after critical-point search.")
        else:
            quantities[name] = (available(value, unit, description) if value is not None else
                                unavailable(unit, f"The replay did not report {field}."))

    cp_records = []
    for index, point in enumerate(critical_points):
        cp_records.append({
            "index": index,
            "rank": int(point[10]),
            "signature": int(point[11]),
            "type": int(point[12]),
            "local_test_passed": bool(point[13]),
        })

    bond_paths = []
    for path_index, bond in enumerate(topology.get("bond_paths", [])):
        halves = []
        for half_index, half in enumerate(bond.get("halves", [])):
            path_xyz = rows(half.get("xyz_bohr", []), 3, "bond path coordinates")
            name = f"bond_path_{path_index + 1:03d}_half_{half_index + 1:02d}_coordinates"
            if path_xyz:
                store(name, flattened(path_xyz), [len(path_xyz), 3], "bohr")
            halves.append({
                "half": half_index + 1,
                "endpoint_atom_index": int(half["endpoint_atom_index"]),
                "length_or_status": int(half["length_or_status"]),
                "coordinate_array": name if path_xyz else None,
                "coordinate_count": len(path_xyz),
            })
        bond_paths.append({"saddle_xyz_bohr": vector(bond["saddle_xyz_bohr"], 3, "bond saddle"),
                           "halves": halves})

    counts = topology["counts_nbrc"]
    if len(counts) != 4:
        raise ValueError("counts_nbrc must have four entries")
    geometry = {"nuclear_attractors": int(counts[0]), "bond_critical_points": int(counts[1]),
                "ring_critical_points": int(counts[2]), "cage_critical_points": int(counts[3])}
    basin_projection = basin_result.get("symmetry_projection") if basin_result is not None else None
    if basin_projection is not None:
        if (not isinstance(basin_projection, dict)
                or basin_projection.get("requested_mode") != metadata.get("basin_symmetry_mode")
                or not isinstance(basin_projection.get("basins"), list)
                or len(basin_projection["basins"]) != len(basins)):
            raise ValueError("native symmetry report disagrees with replay mode or basin rows")
    basin_audit = [{
        "center_bohr": basin["center_bohr"], "converged": bool(basin["converged"]),
        "rays": int(basin["rays"]), "unconverged_panels": int(basin["unconverged_panels"]),
        "angular_error_e": basin.get("angular_error_e"),
        "radial_error_e": basin["radial_error_e"],
        "radial_error_L_hartree": basin["radial_error_L_hartree"],
    } for basin in basins] if basin_result is not None else []

    basin_metadata = ({
        "status": int(basin_result["status"]),
        "flags": int(basin_result["flags"]),
        "starting_grid": basin_result["starting_grid"],
        "tolerance_e": basin_result["tolerance_e"],
        "maximum_rays_per_basin": basin_result["maximum_rays_per_basin"],
        "n_non_nuclear": int(basin_result["n_non_nuclear"]),
        "n_unconverged": int(basin_result["n_unconverged"]),
        "basin_audit": basin_audit,
        **({"symmetry_mode": metadata["basin_symmetry_mode"]} if "basin_symmetry_mode" in metadata else {}),
        **({"symmetry_projection": basin_projection} if basin_projection is not None else {}),
        **({"reuse": basin_reuse} if basin_reuse is not None else {}),
    } if basin_result is not None else {
        "status": "not_computed",
        "reason": "This replay was requested in topology-only mode.",
        "basin_audit": [],
    })

    try:
        commit = subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"], text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = "unknown"

    return {
        "schema": rio.SCHEMA_ID,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": {
            "input_uri": str(wfx_path),
            "input_sha256": actual_wfx_sha,
            "producer": {
                "name": "aim_dirac_wfx_aim_packer",
                "version": "1",
                "source_sha256": file_sha256(Path(__file__).resolve()),
            },
        },
        "selection": {
            "field": metadata["density"],
            "selector": selector,
            "frame": {"id": "molecular_cartesian_bohr",
                      "description": "Cartesian frame and coordinates as recorded in the DIRAC WFX."},
            "units": {"coordinate": "bohr", "density": "electron/bohr^3", "population": "electron",
                      "energy": "hartree", "dipole": "elementary_charge*bohr"},
        },
        "quantities": quantities,
        "arrays": arrays,
        "metadata": {
            **({"state_1rdm": state} if state is not None else {}),
            **({"state_identity": state_identity} if state_identity is not None else {}),
            **{key: metadata[key] for key in ("density_representation", "ccsdg_density", "krmc_natural_density",
                                              "krci_gascip_density", "krci_luciarel_density", "cosci_trdm_density",
                                              "mp2_unrelaxed_density", "j0_evidence")
               if key in metadata},
            **({"cosci_signed_channel_evidence": cosci_signed_evidence}
               if cosci_signed_evidence is not None else {}),
            "hamiltonian": metadata.get("hamiltonian"),
            **({"nuclear_labels": nuclear_labels} if nuclear_labels else {}),
            "wfx_title": metadata.get("input_title"),
            "wfx_electrons": metadata.get("wfx_electrons"),
            "n_raw_primitives": metadata.get("n_raw_primitives"),
            "aim_library": metadata.get("aim_library"),
            "aim_library_sha256": metadata.get("library_sha256"),
            "aim_worker_ceiling": metadata.get("aim_worker_ceiling"),
            "probe_max_abs_delta": metadata.get("probe_max_abs_delta"),
            **({"verified_coordinate_symmetries": metadata["verified_coordinate_symmetries"]}
               if "verified_coordinate_symmetries" in metadata else {}),
            **({"coordinate_symmetry_unavailable": metadata["coordinate_symmetry_unavailable"]}
               if "coordinate_symmetry_unavailable" in metadata else {}),
            "aim_commit": commit,
            "replay_result_uri": str(replay_path.resolve()),
            "replay_result_sha256": hashlib.sha256(replay_bytes).hexdigest(),
            "topology": {
                "status": int(topology["status"]),
                "search_flags": int(topology["search_flags"]),
                "counts_nbrc": geometry,
                "euler": int(topology["euler"]),
                "failed_local_tests": int(topology["failed_local_tests"]),
                "density_floor": topology["density_floor"],
                "requested_box_margin_bohr": topology.get("requested_box_margin_bohr"),
                "sampled_box_face_density_max": topology.get("sampled_box_face_density_max"),
                **topology_search_metadata(topology),
                "critical_points": cp_records,
                "bond_paths": bond_paths,
                **({"cp_description_projection": cp_projection} if cp_projection is not None else {}),
                **({"projected_bond_halves": topology["projected_bond_halves"]}
                   if "projected_bond_halves" in topology else {}),
            },
            "basin_integration": basin_metadata,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_result", type=Path, help="complete result.json from replay_wfx.py")
    parser.add_argument("output", type=Path, help="packed aim.result.v1 JSON manifest")
    parser.add_argument("--wfx", type=Path, help="copy of the replay's WFX with the same SHA-256")
    parser.add_argument("--hdf5", help="sibling HDF5 filename; defaults to OUTPUT stem plus .h5")
    parser.add_argument(
        "--exact-state", type=exact_state_spec, metavar="KIND:ROOT:SYMMETRY:WFX_ORDINAL",
        help="require an exact native COSCI or LUCIAREL state and persist its verified identity",
    )
    parser.add_argument(
        "--state-source-receipt", type=Path,
        help="native COSCI root manifest; required with --exact-state COSCI_GOSCIP_UNRELAXED:...",
    )
    parser.add_argument(
        "--state-checkpoint", type=Path,
        help="LUCIAREL native checkpoint; use when it is not beside the replay result",
    )
    parser.add_argument(
        "--scf-reference-receipt", type=Path,
        help="verified, root-free native DIRAC SCF/AOC-to-WFX comparison receipt",
    )
    args = parser.parse_args()
    if args.state_source_receipt is not None and args.exact_state is None:
        parser.error("--state-source-receipt requires --exact-state")
    if args.state_checkpoint is not None and args.exact_state is None:
        parser.error("--state-checkpoint requires --exact-state")
    if args.scf_reference_receipt is not None and any(
            value is not None for value in (args.exact_state, args.state_source_receipt, args.state_checkpoint)):
        parser.error("--scf-reference-receipt is exclusive with selected-root identity options")
    if args.exact_state is not None:
        is_cosci = args.exact_state["kind"] == COSCI_KIND
        if is_cosci != (args.state_source_receipt is not None):
            parser.error("COSCI exact state requires --state-source-receipt; LUCIAREL exact state does not use it")
        if args.state_checkpoint is not None and is_cosci:
            parser.error("--state-checkpoint is only supported for exact LUCIAREL states")
    document = make_result(
        args.replay_result.resolve(strict=True), args.wfx,
        exact_state=args.exact_state, state_source_receipt=args.state_source_receipt,
        state_checkpoint=args.state_checkpoint, scf_reference_receipt=args.scf_reference_receipt,
    )
    hdf5_name = args.hdf5 or f"{args.output.stem}.h5"
    packed = rio.pack_hdf5(document, args.output, hdf5_name)
    rio.validate_hdf5(packed, args.output)
    print(f"packed {len(packed['arrays'])} arrays in {args.output.with_name(hdf5_name)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
