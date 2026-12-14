#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Verify a native DIRAC SCF reference against WFX using an explicit basis helper.

This optional verifier reconstructs native C1 orbitals on a common unnormalized
primitive basis, then checks WFX Kramers-pair occupations, large/small
primitive 1-RDMs, density probes, and phase-gauge invariance. It supports
4C-DC, Kramers-restricted SCF references only. Supply --basis-helper explicitly.

Superseded by wolfram/verifiers/VerifyDiracSCFReference.wls (package wolfram/AIMDiracSCF.wl), which carries the
basis unfolding itself, so that no helper is needed, calls the SCF check of libaim, writes the same receipt schema, and
also types the reference (Hartree-Fock or Kohn-Sham PBE). This script stays: its receipts are the baseline that the
Wolfram script reproduces, and its tests still run. The Wolfram script differs in three ways: it uses fixed probe points
and phases where this tool draws random ones, it refuses an input whose .DFT directive names a functional other than PBE
(this tool accepted one as a generic reference), and its Kohn-Sham PBE receipts (schema v3) are read by the packer
(tools/pack_dirac_wfx_aim.py, which has the packer half of the staging patch).
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import sys
from typing import Any

import h5py
import numpy as np

BOHR_ANGSTROM = 0.529177210903
SCHEMA = "dirac.scf-native-wfx-verification.v2"
VERIFIER_SCHEMA = "aim.dirac-scf-native-wfx-verifier.v1"


class VerificationError(ValueError):
    """A source, representation, or numerical identity check failed."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verifier_record() -> dict[str, str]:
    """Identify the exact verifier code that emitted a receipt."""
    path = Path(__file__).resolve(strict=True)
    return {"schema": VERIFIER_SCHEMA, "basename": path.name, "sha256": sha256_file(path)}


def _tag(text: str, name: str) -> str:
    blocks = re.findall(rf"<{re.escape(name)}\s*>(.*?)</{re.escape(name)}\s*>", text,
                        flags=re.S | re.I)
    if len(blocks) != 1:
        raise VerificationError(f"WFX requires exactly one <{name}> block")
    return blocks[0].strip()


def _numbers(block: str, dtype: Any = float) -> np.ndarray:
    try:
        values = np.asarray(block.replace("D", "E").replace("d", "e").split(), dtype=dtype)
    except (ValueError, TypeError, OverflowError) as exc:
        raise VerificationError("WFX numeric block contains an invalid value") from exc
    if dtype is float and not np.isfinite(values).all():
        raise VerificationError("WFX numeric block contains a non-finite value")
    return values


def _one_int(text: str, name: str) -> int:
    values = _numbers(_tag(text, name), int)
    if values.size != 1:
        raise VerificationError(f"WFX <{name}> must contain one integer")
    return int(values[0])


def _parse_wfx(path: Path) -> dict[str, Any]:
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise VerificationError(f"cannot read UTF-8 WFX {path}") from exc

    ham = _tag(text, "Relativistic Hamiltonian").split()
    if not ham or ham[0].upper() != "4C-DC":
        value = ham[0] if ham else "empty"
        raise VerificationError(f"unsupported Hamiltonian/picture {value!r}; requires native 4C-DC")
    mode = _tag(text, "Kramers Symmetry Mode").strip().upper()
    if mode != "KR":
        raise VerificationError(f"unsupported Kramers mode {mode!r}; requires KR")

    n_atoms = _one_int(text, "Number of Nuclei")
    n_electrons = _one_int(text, "Number of Electrons")
    atomic_numbers = _numbers(_tag(text, "Atomic Numbers"), int)
    charges = _numbers(_tag(text, "Nuclear Charges"))
    coords = _numbers(_tag(text, "Nuclear Cartesian Coordinates")).reshape(-1, 3)
    net_charge = float(_numbers(_tag(text, "Net Charge"))[0])
    if (n_atoms <= 0 or atomic_numbers.shape != (n_atoms,) or charges.shape != (n_atoms,)
            or coords.shape != (n_atoms, 3) or n_electrons <= 0 or not math.isfinite(net_charge)):
        raise VerificationError("WFX nuclear or electron counts are inconsistent")
    if abs(float(np.sum(charges)) - net_charge - n_electrons) > 1.0e-8:
        raise VerificationError("WFX electron count disagrees with nuclear charge and net charge")

    n_l = _one_int(text, "Number of Primitives")
    p_l = {"centers": _numbers(_tag(text, "Primitive Centers"), int),
           "types": _numbers(_tag(text, "Primitive Types"), int),
           "exponents": _numbers(_tag(text, "Primitive Exponents"))}
    n_s = _one_int(text, "Small Component Primitive Count")
    p_s = {"centers": _numbers(_tag(text, "Small Component Primitive Centers"), int),
           "types": _numbers(_tag(text, "Small Component Primitive Types"), int),
           "exponents": _numbers(_tag(text, "Small Component Primitive Exponents"))}
    if n_s <= 0 or any(x.shape != (n_l,) for x in p_l.values()) or any(x.shape != (n_s,) for x in p_s.values()):
        raise VerificationError("WFX large/small primitive arrays have inconsistent sizes")

    section = _tag(text, "Kramers Spinor Quaternion Coefficients")
    records = re.findall(r"<Kramers Pair\s*>(.*?)</Kramers Pair\s*>", section, flags=re.S | re.I)
    if not records:
        raise VerificationError("WFX has no Kramers-pair coefficient records")
    ids, energies, occupations, shells, large, small = [], [], [], [], [], []
    for index, record in enumerate(records, start=1):
        head = re.search(r"^\s*(\d+)\s+(\S+)\s+(\S+)\s+(-?\d+)\s*$", record, flags=re.M)
        if head is None:
            raise VerificationError(f"WFX Kramers pair {index} has an invalid header")
        try:
            energy = float(head.group(2).replace("D", "E").replace("d", "e"))
            occupation = float(head.group(3).replace("D", "E").replace("d", "e"))
        except ValueError as exc:
            raise VerificationError(f"WFX Kramers pair {index} has invalid energy or occupation") from exc
        if int(head.group(1)) != index or not math.isfinite(energy) or not 0.0 <= occupation <= 2.0:
            raise VerificationError(f"WFX Kramers pair {index} has invalid ordinal or occupation")
        ql = re.search(r"<Large Quaternion Q0 Q1 Q2 Q3\s*>(.*?)</Large Quaternion Q0 Q1 Q2 Q3\s*>",
                       record, flags=re.S | re.I)
        qs = re.search(r"<Small Quaternion Q0 Q1 Q2 Q3\s*>(.*?)</Small Quaternion Q0 Q1 Q2 Q3\s*>",
                       record, flags=re.S | re.I)
        if ql is None or qs is None:
            raise VerificationError(f"WFX Kramers pair {index} lacks a large or small quaternion block")
        ql_values, qs_values = _numbers(ql.group(1)).reshape(-1, 4), _numbers(qs.group(1)).reshape(-1, 4)
        if ql_values.shape != (n_l, 4) or qs_values.shape != (n_s, 4):
            raise VerificationError(f"WFX Kramers pair {index} quaternion dimensions are invalid")
        ids.append(index)
        energies.append(energy)
        occupations.append(occupation)
        shells.append(int(head.group(4)))
        large.append(ql_values)
        small.append(qs_values)

    rows = [line.strip() for line in _tag(text, "State Ensemble Metadata").splitlines() if line.strip()]
    if len(rows) != 2 or rows[0] != "1":
        raise VerificationError("SCF WFX requires exactly one ensemble metadata row")
    ensemble = rows[1].split()
    if len(ensemble) < 6:
        raise VerificationError("SCF WFX ensemble row is incomplete")
    try:
        weight, energy = (float(ensemble[i].replace("D", "E").replace("d", "e")) for i in (3, 4))
    except ValueError as exc:
        raise VerificationError("SCF WFX ensemble row has invalid weight or energy") from exc
    if not math.isfinite(weight) or not math.isfinite(energy) or abs(weight - 1.0) > 1.0e-12:
        raise VerificationError("SCF WFX ensemble must contain one finite unit-weight state")

    rdm = re.findall(r"<RDM Block\s*>(.*?)</RDM Block\s*>", _tag(text, "State Specific 1-RDMs"), flags=re.S | re.I)
    if len(rdm) != 1 or re.search(r"^\s*1\s+CI_UNRELAXED\s*$", rdm[0], flags=re.M) is None:
        raise VerificationError("SCF WFX container must be ordinal 1 / CI_UNRELAXED")
    folded = text.casefold()
    if ("<cosci trdm density provenance>" in folded
            or "<kramers state specific spinor 1-rdms>" in folded
            or "<krci luciarel density provenance>" in folded):
        raise VerificationError("WFX contains a selected correlated spinor state, not a plain SCF reference")
    return {
        "hamiltonian": "4C-DC", "kramers_mode": mode,
        "n_electrons": n_electrons, "atomic_numbers": atomic_numbers,
        "nuclear_charges": charges, "coords": coords, "net_charge": net_charge,
        "prim_l": p_l, "prim_s": p_s,
        "pair_ids": np.asarray(ids, dtype=np.int64),
        "pair_energies": np.asarray(energies), "pair_occupations": np.asarray(occupations),
        "pair_shells": np.asarray(shells, dtype=np.int64),
        "q_l": np.asarray(large), "q_s": np.asarray(small),
        "ensemble": ensemble, "ensemble_weight": weight, "ensemble_energy": energy,
        "container": {"ordinal": 1, "kind": "CI_UNRELAXED"},
        "title": _tag(text, "Title").strip(),
    }


def _load_basis_helper(path: Path):
    path = path.resolve(strict=True)
    utils = path.parent if path.parent.name == "utils" else path.parent.parent / "utils"
    if utils.is_dir():
        sys.path.insert(0, str(utils))
    spec = importlib.util.spec_from_file_location("scf_verifier_basis_helper", path)
    if spec is None or spec.loader is None:
        raise VerificationError(f"cannot load basis helper {path}")
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    except Exception as exc:
        raise VerificationError(f"cannot import basis helper {path}: {exc}") from exc
    if not callable(getattr(module, "align_geometry_to_basis", None)) or not callable(
            getattr(module, "unfold_c1_basis_group", None)):
        raise VerificationError("basis helper lacks the native C1 unfolding functions")
    return module


def _h5_text_rows(dataset: h5py.Dataset) -> list[str]:
    if dataset.ndim != 1:
        raise VerificationError(f"embedded input {dataset.name} must be a vector")
    return [value.decode("utf-8", errors="strict").rstrip()
            if isinstance(value, (bytes, np.bytes_)) else str(value).rstrip()
            for value in dataset[...]]


def _relative_error(actual: np.ndarray, expected: np.ndarray, *, atol: float, rtol: float) -> dict[str, float]:
    actual, expected = np.asarray(actual, dtype=np.float64), np.asarray(expected, dtype=np.float64)
    if actual.shape != expected.shape:
        raise VerificationError(f"array shape mismatch: {actual.shape} vs {expected.shape}")
    delta = np.abs(actual - expected)
    limit = atol + rtol * np.maximum(np.abs(actual), np.abs(expected))
    scaled = np.divide(delta, limit, out=np.zeros_like(delta), where=limit > 0.0)
    return {"max_abs_difference": float(np.max(delta)) if delta.size else 0.0,
            "max_scaled_difference": float(np.max(scaled)) if scaled.size else 0.0,
            "atol": float(atol), "rtol": float(rtol)}


def _matrix_error(actual: np.ndarray, expected: np.ndarray, *, rtol: float = 1.0e-12) -> dict[str, float]:
    """Compare redundant primitive-basis matrices with a norm-scaled tolerance."""
    actual, expected = np.asarray(actual, dtype=np.float64), np.asarray(expected, dtype=np.float64)
    if actual.shape != expected.shape:
        raise VerificationError(f"matrix shape mismatch: {actual.shape} vs {expected.shape}")
    difference = actual - expected
    scale = max(1.0, float(np.linalg.norm(actual)), float(np.linalg.norm(expected)))
    relative_frobenius = float(np.linalg.norm(difference) / scale)
    return {"max_abs_difference": float(np.max(np.abs(difference))) if difference.size else 0.0,
            "relative_frobenius_difference": relative_frobenius,
            "relative_tolerance": float(rtol)}


def density_matrix(q: np.ndarray, occupations: np.ndarray) -> np.ndarray:
    """Spin-summed primitive density matrix, invariant under each pair's phase gauge."""
    if q.ndim != 3 or q.shape[2] != 4 or q.shape[0] != len(occupations):
        raise VerificationError("quaternion MO coefficient and occupation shapes disagree")
    return np.einsum("k,kpc,kqc->pq", occupations, q, q, optimize=True)


def phase_rotate_quaternion_pairs(q: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """Apply independent U(1) Kramers-pair phases to all quaternion coefficients."""
    if q.ndim != 3 or q.shape[2] != 4 or phases.shape != (q.shape[0],):
        raise VerificationError("phase-gauge dimensions do not match Kramers pairs")
    result = q.copy()
    c, s = np.cos(phases), np.sin(phases)
    q0, q1, q2, q3 = (q[:, :, i] for i in range(4))
    result[:, :, 0] = c[:, None] * q0 - s[:, None] * q1
    result[:, :, 1] = s[:, None] * q0 + c[:, None] * q1
    result[:, :, 2] = c[:, None] * q2 + s[:, None] * q3
    result[:, :, 3] = -s[:, None] * q2 + c[:, None] * q3
    return result


def _primitive_values(points: np.ndarray, primitive: dict[str, Any], coords: np.ndarray) -> np.ndarray:
    centers = np.asarray(primitive["centers"], dtype=np.int64)
    exponents = np.asarray(primitive["exponents"], dtype=np.float64)
    lmn = np.asarray(primitive["lmn"], dtype=np.int64)
    if lmn.shape != (centers.size, 3) or np.any(centers < 1) or np.any(centers > len(coords)):
        raise VerificationError("unfolded primitive centers or powers are invalid")
    xyz = points[:, None, :] - coords[centers[None, :] - 1, :]
    return np.prod(np.power(xyz, lmn[None, :, :]), axis=2) * np.exp(
        -np.sum(xyz * xyz, axis=2) * exponents[None, :])


def _basis_match(wfx_basis: dict[str, np.ndarray], native_basis: dict[str, Any], label: str) -> None:
    for key in ("centers", "types"):
        if not np.array_equal(wfx_basis[key], np.asarray(native_basis[key])):
            raise VerificationError(f"WFX {label} primitive {key} differ from the checkpoint basis")
    err = _relative_error(wfx_basis["exponents"], np.asarray(native_basis["exponents"]), atol=1.0e-13, rtol=1.0e-13)
    if err["max_scaled_difference"] > 1.0:
        raise VerificationError(f"WFX {label} exponents differ from the checkpoint basis")


def _check_capture(path: Path | None, checkpoint_hash: str, wfx_hash: str) -> dict[str, Any] | None:
    if path is None:
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise VerificationError(f"cannot read capture result {path}") from exc
    h5_hashes, wfx_hashes = set(), set()
    artifacts: dict[str, dict[str, str]] = {}
    outputs = data.get("output_artifacts_sha256", {})
    if isinstance(outputs, dict):
        for key, value in outputs.items():
            if not isinstance(value, str):
                continue
            if key.lower().endswith(".h5"):
                h5_hashes.add(value)
            if key.lower().endswith(".wfx"):
                wfx_hashes.add(value)
            artifacts[key] = {"sha256": value}
    lineage = data.get("output_checkpoint_lineage", {})
    after = lineage.get("after_invocation", {}) if isinstance(lineage, dict) else {}
    if isinstance(after, dict) and isinstance(after.get("sha256"), str):
        h5_hashes.add(after["sha256"])
    records = data.get("wfx", [])
    if isinstance(records, list):
        for row in records:
            if isinstance(row, dict) and isinstance(row.get("sha256"), str):
                wfx_hashes.add(row["sha256"])
    # Numbered captures have a compact, typed receipt rather than the
    # configured-run result's output_artifacts_sha256 map.
    for name in ("native_scf_checkpoint", "native_wfx", "expanded_wfx",
                 "effective_input", "geometry", "native_output",
                 "pam_log", "dirac_source_executable", "pam_source_executable"):
        row = data.get(name)
        if isinstance(row, dict) and isinstance(row.get("sha256"), str):
            artifacts[name] = {"path": str(row.get("path", "")), "sha256": row["sha256"]}
            if name == "native_scf_checkpoint":
                h5_hashes.add(row["sha256"])
            if name in ("native_wfx", "expanded_wfx"):
                wfx_hashes.add(row["sha256"])
    if h5_hashes and checkpoint_hash not in h5_hashes:
        raise VerificationError("checkpoint digest does not match its capture result")
    if wfx_hashes and wfx_hash not in wfx_hashes:
        raise VerificationError("WFX digest does not match its capture result")
    return {"path": str(path.resolve()), "sha256": sha256_file(path),
            "checkpoint_digest_bound": checkpoint_hash in h5_hashes if h5_hashes else False,
            "wfx_digest_bound": wfx_hash in wfx_hashes if wfx_hashes else False,
            "artifacts": artifacts,
            "capture_status": data.get("status", data.get("returncode"))}


def verify(checkpoint: Path, wfx_path: Path, input_path: Path, molecule_path: Path, *,
           basis_helper_path: Path,
           capture_result_path: Path | None = None,
           expected_checkpoint_sha256: str | None = None,
           expected_wfx_sha256: str | None = None) -> dict[str, Any]:
    checkpoint, wfx_path = checkpoint.resolve(strict=True), wfx_path.resolve(strict=True)
    input_path, molecule_path = input_path.resolve(strict=True), molecule_path.resolve(strict=True)
    checkpoint_hash, wfx_hash = sha256_file(checkpoint), sha256_file(wfx_path)
    if expected_checkpoint_sha256 and checkpoint_hash != expected_checkpoint_sha256.lower():
        raise VerificationError("checkpoint digest differs from the requested exact source digest")
    if expected_wfx_sha256 and wfx_hash != expected_wfx_sha256.lower():
        raise VerificationError("WFX digest differs from the requested exact source digest")
    wfx = _parse_wfx(wfx_path)
    helper = _load_basis_helper(basis_helper_path)
    basis_helper_path = basis_helper_path.resolve(strict=True)

    with h5py.File(checkpoint, "r") as h5:
        group_path = "result/wavefunctions/scf/mobasis"
        if group_path not in h5:
            raise VerificationError("checkpoint lacks /result/wavefunctions/scf/mobasis")
        if "result/execution/status" not in h5 or int(h5["result/execution/status"][0]) != 2:
            raise VerificationError("checkpoint does not have successful DIRAC execution status")
        if "result/x2c_pct/active" in h5 and int(h5["result/x2c_pct/active"][0]) == 1:
            raise VerificationError("unsupported X2C picture-change data")
        if "result/wavefunctions/scf/x2c_mobasis" in h5:
            raise VerificationError("unsupported X2C picture-change MO basis")
        if "input/dirac_inp" not in h5 or "input/molecule_inp" not in h5:
            raise VerificationError("checkpoint lacks embedded DIRAC input and molecule")
        try:
            input_lines = input_path.read_text(encoding="utf-8").splitlines()
            molecule_lines = molecule_path.read_text(encoding="utf-8").splitlines()
        except (OSError, UnicodeError) as exc:
            raise VerificationError("cannot read input or molecule source") from exc
        if _h5_text_rows(h5["input/dirac_inp"]) != [line.rstrip() for line in input_lines]:
            raise VerificationError("supplied input does not match embedded checkpoint input")
        if _h5_text_rows(h5["input/molecule_inp"]) != [line.rstrip() for line in molecule_lines]:
            raise VerificationError("supplied molecule does not match embedded checkpoint molecule")

        mo = h5[group_path]
        required = ("n_mo", "n_po", "n_fsym", "orbitals_C1", "occupations_C1",
                    "eigenvalues_C1", "shell_id_C1", "mo_index_C1")
        for key in required:
            if key not in mo:
                raise VerificationError(f"native SCF mobasis lacks {key}")
        n_fsym = int(mo["n_fsym"][0])
        if n_fsym <= 0:
            raise VerificationError("native SCF symmetry count is invalid")
        n_mo = int(np.sum(np.asarray(mo["n_mo"][:n_fsym], dtype=np.int64)))
        n_po = int(np.sum(np.asarray(mo["n_po"][:n_fsym], dtype=np.int64)))
        maxopr = int(h5["result/symmetry/maxopr"][0]) if "result/symmetry/maxopr" in h5 else 0
        large_path, small_path = (f"input/aobasis/{3 if maxopr > 0 else 1}",
                                  f"input/aobasis/{4 if maxopr > 0 else 2}")
        if large_path not in h5 or small_path not in h5:
            raise VerificationError("unsupported large/small C1 basis group layout")
        large_group, small_group = h5[large_path], h5[small_path]
        n_ao_l, n_ao_s = int(large_group["n_ao"][0]), int(small_group["n_ao"][0])
        raw = np.asarray(mo["orbitals_C1"][...], dtype=np.float64)
        denom = (n_ao_l + n_ao_s) * n_mo
        if denom <= 0 or raw.size % denom or n_mo <= n_po:
            raise VerificationError("unsupported native SCF C1 coefficient dimensions")
        n_components = raw.size // denom
        if n_components != 4:
            raise VerificationError(f"unsupported native C1 component count {n_components}; expected quaternion 4")
        c_all = raw.reshape((n_ao_l + n_ao_s, n_mo, 4), order="F")
        occ = np.asarray(mo["occupations_C1"][...], dtype=np.float64)
        eig = np.asarray(mo["eigenvalues_C1"][...], dtype=np.float64)
        shell_id = np.asarray(mo["shell_id_C1"][...], dtype=np.int64)
        mo_map = np.asarray(mo["mo_index_C1"][...], dtype=np.int64)
        if any(x.shape != (n_mo,) for x in (occ, eig, shell_id, mo_map)):
            raise VerificationError("native C1 occupation/energy/map lengths disagree")
        if (not np.isfinite(occ).all() or not np.isfinite(eig).all()
                or np.any(occ < -1.0e-12) or np.any(occ > 1.0 + 1.0e-12)):
            raise VerificationError("native SCF occupations or eigenvalues are invalid")
        if np.any(mo_map < 1) or np.any(mo_map > n_mo) or np.unique(mo_map).size != n_mo:
            raise VerificationError("native mo_index_C1 is not a 1-based permutation")
        electron_mask = shell_id != -2
        if int(np.count_nonzero(~electron_mask)) != n_po:
            raise VerificationError("native shell_id_C1 positronic mask disagrees with n_po")
        if int(np.count_nonzero(electron_mask)) != len(wfx["pair_ids"]):
            raise VerificationError("native and WFX Kramers-pair counts differ")

        for label, group in (("large", large_group), ("small", small_group)):
            angular = np.asarray(group["orbmom"][...], dtype=np.int64)
            if np.any(angular < 1) or np.any(angular > 7):
                raise VerificationError(f"unsupported {label} basis angular momentum")
        geometry = np.asarray(h5["input/molecule/geometry"][...], dtype=np.float64).reshape(-1, 3) / BOHR_ANGSTROM
        charges = np.asarray(h5["input/molecule/nuc_charge"][...], dtype=np.float64)
        if geometry.shape != (charges.size, 3):
            raise VerificationError("checkpoint molecule geometry and charges disagree")
        aligned = helper.align_geometry_to_basis(geometry, np.asarray(large_group["center"][...]).reshape(-1, 3))
        if aligned is None:
            raise VerificationError("unsupported geometry/basis-center alignment")
        prim_l = helper.unfold_c1_basis_group(large_group, aligned)
        prim_s = helper.unfold_c1_basis_group(small_group, aligned)
        if prim_l["n_prim"] != len(wfx["prim_l"]["centers"]) or prim_s["n_prim"] != len(wfx["prim_s"]["centers"]):
            raise VerificationError("native and WFX primitive counts differ")
        native_l = {key: np.asarray(prim_l[key]) for key in ("centers", "types", "exponents", "lmn")}
        native_s = {key: np.asarray(prim_s[key]) for key in ("centers", "types", "exponents", "lmn")}
        _basis_match(wfx["prim_l"], native_l, "large")
        _basis_match(wfx["prim_s"], native_s, "small")
        if not np.array_equal(wfx["atomic_numbers"], np.rint(charges).astype(np.int64)):
            raise VerificationError("native and WFX atomic numbers differ")
        geometry_check = _relative_error(wfx["coords"], aligned, atol=1.0e-10, rtol=1.0e-12)
        if geometry_check["max_scaled_difference"] > 1.0:
            raise VerificationError("native and WFX nuclear coordinates differ")
        expected_electrons = float(np.sum(charges)) - wfx["net_charge"]
        if abs(expected_electrons - wfx["n_electrons"]) > 1.0e-8:
            raise VerificationError("WFX electron count does not match native nuclear charges/net charge")

        h5_energy = float(h5["result/wavefunctions/scf/energy"][0])
        if abs(wfx["ensemble_energy"] - h5_energy) > 1.0e-8:
            raise VerificationError("WFX ensemble energy differs from the native SCF energy")
        q_native_l = np.einsum("ka,apq->pkq", prim_l["prim_to_ao"], c_all[:n_ao_l, electron_mask, :], optimize=True)
        q_native_s = np.einsum("ka,apq->pkq", prim_s["prim_to_ao"],
                               c_all[n_ao_l:n_ao_l + n_ao_s, electron_mask, :], optimize=True)
        occ_native = 2.0 * occ[electron_mask]
        eig_native = eig[electron_mask]
        if abs(float(np.sum(occ_native)) - wfx["n_electrons"]) > 1.0e-8:
            raise VerificationError("native Kramers occupations do not sum to the WFX electron count")
        occ_check = _relative_error(wfx["pair_occupations"], occ_native, atol=1.0e-13, rtol=1.0e-13)
        eig_check = _relative_error(wfx["pair_energies"], eig_native, atol=1.0e-10, rtol=1.0e-12)
        if occ_check["max_scaled_difference"] > 1.0:
            raise VerificationError("WFX pair occupations differ from native SCF occupations")
        if eig_check["max_scaled_difference"] > 1.0:
            raise VerificationError("WFX pair eigenvalues differ from native SCF eigenvalues")

        # Density matrices on one common primitive basis remove arbitrary Kramers phases.
        d_l_native, d_s_native = density_matrix(q_native_l, occ_native), density_matrix(q_native_s, occ_native)
        d_l_wfx = density_matrix(wfx["q_l"], wfx["pair_occupations"])
        d_s_wfx = density_matrix(wfx["q_s"], wfx["pair_occupations"])
        d_l_check = _matrix_error(d_l_wfx, d_l_native)
        d_s_check = _matrix_error(d_s_wfx, d_s_native)
        if max(d_l_check["relative_frobenius_difference"],
               d_s_check["relative_frobenius_difference"]) > 1.0e-12:
            raise VerificationError("WFX large/small primitive 1-RDMs differ from the native checkpoint")

        # Regression: independent U(1) phases on each pair preserve both 1-RDM blocks.
        phases = np.random.default_rng(20261210).uniform(-math.pi, math.pi, size=len(occ_native))
        phase_l = density_matrix(phase_rotate_quaternion_pairs(wfx["q_l"], phases), wfx["pair_occupations"])
        phase_s = density_matrix(phase_rotate_quaternion_pairs(wfx["q_s"], phases), wfx["pair_occupations"])
        phase_l_check = _matrix_error(phase_l, d_l_wfx, rtol=1.0e-12)
        phase_s_check = _matrix_error(phase_s, d_s_wfx, rtol=1.0e-12)
        if max(phase_l_check["relative_frobenius_difference"],
               phase_s_check["relative_frobenius_difference"]) > 1.0e-12:
            raise VerificationError("Kramers phase-gauge regression changed the one-particle density")

        # Independent spatial field check from the shared primitive RDMs.
        offsets = np.asarray([[0, 0, 0], [0.07, 0, 0], [0, 0.11, 0], [0, 0, 0.19]], dtype=np.float64)
        probes = [aligned[i] + offset for i in range(len(aligned)) for offset in offsets]
        if len(aligned) > 1:
            midpoint = 0.5 * (aligned[0] + aligned[1])
            probes.extend(midpoint + np.asarray(v) for v in ([0, 0, 0], [0.13, 0.02, 0], [-0.08, 0.17, 0.05]))
        rng = np.random.default_rng(20261211)
        probes.extend(rng.uniform(np.min(aligned, axis=0) - 2.5, np.max(aligned, axis=0) + 2.5,
                                 size=(64, 3)))
        probes = np.asarray(probes)
        chi_l = _primitive_values(probes, native_l, aligned)
        chi_s = _primitive_values(probes, native_s, aligned)
        rho_native = (np.einsum("pi,ij,pj->p", chi_l, d_l_native, chi_l, optimize=True)
                      + np.einsum("pi,ij,pj->p", chi_s, d_s_native, chi_s, optimize=True))
        rho_wfx = (np.einsum("pi,ij,pj->p", chi_l, d_l_wfx, chi_l, optimize=True)
                   + np.einsum("pi,ij,pj->p", chi_s, d_s_wfx, chi_s, optimize=True))
        field_check = _relative_error(rho_wfx, rho_native, atol=2.0e-10, rtol=2.0e-11)
        if field_check["max_scaled_difference"] > 1.0:
            raise VerificationError("native and WFX total density differ at deterministic probes")

        fractional = occ_native[(occ_native > 1.0e-10) & (occ_native < 2.0 - 1.0e-10)]
        deck = "\n".join(_h5_text_rows(h5["input/dirac_inp"])).upper()
        # DIRAC compares the first seven characters of a keyword (src/dirac/dirrdn.F, the table with '.OPEN S'), so that
        # ".OPEN SHEL" is the open-shell directive as well
        aoc = bool(fractional.size and ".OPEN S" in deck)
        ref_kind = "SCF_AOC_REFERENCE" if aoc else "SCF_REFERENCE"
        occupation_mode = "average_of_configuration" if aoc else "closed_or_integer_occupation"
        datasets = {
            "orbitals_C1_sha256": hashlib.sha256(np.ascontiguousarray(raw, dtype="<f8").tobytes()).hexdigest(),
            "occupations_C1_sha256": hashlib.sha256(np.ascontiguousarray(occ, dtype="<f8").tobytes()).hexdigest(),
            "eigenvalues_C1_sha256": hashlib.sha256(np.ascontiguousarray(eig, dtype="<f8").tobytes()).hexdigest(),
            "mo_index_C1_sha256": hashlib.sha256(np.ascontiguousarray(mo_map, dtype="<i8").tobytes()).hexdigest(),
        }
        native = {
            "group": "/result/wavefunctions/scf",
            "energy_dataset": "/result/wavefunctions/scf/energy",
            "orbital_dataset": group_path + "/orbitals_C1",
            "occupation_dataset": group_path + "/occupations_C1",
            "eigenvalue_dataset": group_path + "/eigenvalues_C1",
            "c1_mo_map_dataset": group_path + "/mo_index_C1",
            "large_basis_group": "/" + large_path,
            "small_basis_group": "/" + small_path,
            "energy_hartree": h5_energy,
            "electron_count": int(wfx["n_electrons"]),
            "electron_kramers_pairs": int(len(occ_native)),
            "positronic_kramers_pairs_excluded": n_po,
            "occupation_mode": occupation_mode,
            "fractional_pair_occupations": fractional.tolist(),
            "native_c1_column_to_source_mo": mo_map.tolist(),
            "dataset_sha256": datasets,
        }

    input_info = {"path": str(input_path), "sha256": sha256_file(input_path)}
    molecule_info = {"path": str(molecule_path), "sha256": sha256_file(molecule_path)}
    capture_info = _check_capture(capture_result_path, checkpoint_hash, wfx_hash)
    return {
        "schema": SCHEMA, "verified": True,
        "verifier": verifier_record(),
        "claim_scope": "ordinary DIRAC SCF reference; no resolved COSCI root is asserted",
        "identity": {
            "reference_kind": ref_kind, "source_program": "DIRAC_SCF",
            "occupation_mode": occupation_mode, "root": None, "symmetry": None,
            "hamiltonian": wfx["hamiltonian"], "kramers_mode": wfx["kramers_mode"],
            "native_scf": native,
            "wfx": {"path": str(wfx_path), "sha256": wfx_hash,
                    "ordinal": wfx["container"]["ordinal"],
                    "container_density_kind": wfx["container"]["kind"],
                    "ensemble_row_raw": wfx["ensemble"],
                    "ensemble_label": " ".join(wfx["ensemble"][5:]),
                    "title": wfx["title"]},
        },
        "sources": {
            "checkpoint": {"path": str(checkpoint), "sha256": checkpoint_hash},
            "input": input_info, "molecule": molecule_info,
            "capture_result": capture_info,
            "basis_helper": {"path": str(basis_helper_path), "sha256": sha256_file(basis_helper_path)},
        },
        "checks": {
            "embedded_input_and_molecule_match": True,
            "hamiltonian_picture": "4C-DC without picture change",
            "container_tag_interpretation": "CI_UNRELAXED is the WFX container tag; native source is SCF, not a COSCI root",
            "native_wfx_energy_abs_difference_hartree": abs(wfx["ensemble_energy"] - native["energy_hartree"]),
            "native_to_wfx_pair_occupations": occ_check,
            "native_to_wfx_pair_eigenvalues": eig_check,
            "native_to_wfx_large_primitive_1rdm": d_l_check,
            "native_to_wfx_small_primitive_1rdm": d_s_check,
            "kramers_phase_rdm_invariance_large": phase_l_check,
            "kramers_phase_rdm_invariance_small": phase_s_check,
            "native_to_wfx_total_density_probes": field_check,
            "density_probe_count": int(len(probes)),
            "geometry_abs_difference_bohr": geometry_check["max_abs_difference"],
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--wfx", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--molecule", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--capture-result", type=Path)
    parser.add_argument("--basis-helper", type=Path, required=True,
                        help="explicit path to DIRAC's local C1 basis-unfolding helper")
    parser.add_argument("--expected-checkpoint-sha256")
    parser.add_argument("--expected-wfx-sha256")
    args = parser.parse_args()
    try:
        receipt = verify(args.checkpoint, args.wfx, args.input, args.molecule,
                         basis_helper_path=args.basis_helper,
                         capture_result_path=args.capture_result,
                         expected_checkpoint_sha256=args.expected_checkpoint_sha256,
                         expected_wfx_sha256=args.expected_wfx_sha256)
    except (VerificationError, OSError, ValueError, KeyError, TypeError) as exc:
        print(f"verification failed: {exc}", file=sys.stderr)
        return 2
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"verified {receipt['identity']['reference_kind']}: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
