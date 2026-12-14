#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Independently verify a selected DIRAC CCSDG Lambda WFX 1-RDM against HDF5.

Superseded by wolfram/verifiers/VerifyDiracCCSDGLambdaState.wls (package wolfram/AIMDirac.wl), which reads the same
checkpoint and WFX, calls the state check of libaim and writes a receipt. The "verdict_strict" of its receipt is this
script's verdict. Its default verdict also reads what this script refuses (the older checkpoint layout, the newer WFX
export, a model tag other than 4C-DHF, a density_basis text that differs only in white space) and gives PASS-LIMITED
when the matrices agree.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np


_KIND = "CCSDG_LAMBDA_UNRELAXED"
_DENSITY_BASIS = "DIRAC Kramers-spinor MO basis (quaternion-expanded)"
_ORBITAL_ORDER = (
    "DIRAC MO order: irrep-major Kramers pairs; unbarred then barred spinors per pair"
)
_WFX_BASIS_ORDER = (
    "DIRAC quaternion MO order: irrep-major Kramers pairs",
    "Spinor index 2p-1 is unbarred; 2p is barred",
    "Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded",
)
_TRACE_TOLERANCE = 1.0e-8
_PROVENANCE_REL_TOLERANCE = 1.0e-12
_PROVENANCE_ABS_TOLERANCE = 1.0e-25
_MAXIMUM_MATRIX_TOLERANCE = 1.0e-10


def _file_sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _dataset(native: h5py.File, group: h5py.Group, name: str) -> h5py.Dataset:
    if group.file.id != native.id:
        raise ValueError("native density and basis groups must reside in the checkpoint")
    try:
        item = group[name]
    except KeyError as exc:
        raise ValueError(f"native checkpoint lacks {group.name}/{name}") from exc
    if (not isinstance(item, h5py.Dataset) or item.file.id != native.id
            or item.external is not None or item.is_virtual):
        raise ValueError(f"native checkpoint data {group.name}/{name} must be local and concrete")
    return item


def _scalar(native: h5py.File, group: h5py.Group, name: str):
    values = np.asarray(_dataset(native, group, name)[()])
    if values.size != 1:
        raise ValueError(f"native checkpoint {group.name}/{name} is not scalar")
    value = values.reshape(-1)[0]
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="strict").strip()
    if isinstance(value, np.bytes_):
        return bytes(value).decode("utf-8", errors="strict").strip()
    return value.item()


def _integer(native: h5py.File, group: h5py.Group, name: str) -> int:
    value = _scalar(native, group, name)
    if type(value) is not int:
        raise ValueError(f"native checkpoint {group.name}/{name} is not an integer")
    return value


def _section(text: str, tag: str, path: Path) -> str:
    sections = re.findall(rf"<{re.escape(tag)}>(.*?)</{re.escape(tag)}>", text, re.S)
    if len(sections) != 1:
        raise ValueError(f"{path}: expected exactly one <{tag}> section")
    return sections[0]


def _wfx_integer(text: str, tag: str, path: Path) -> int:
    value = _section(text, tag, path).strip()
    if not re.fullmatch(r"\d+", value):
        raise ValueError(f"{path}: invalid integer in <{tag}>")
    return int(value)


def _numbers(text: str, path: Path, description: str) -> np.ndarray:
    try:
        values = np.asarray(
            [float(token.replace("D", "E").replace("d", "e")) for token in text.split()],
            dtype=np.float64,
        )
    except ValueError as exc:
        raise ValueError(f"{path}: invalid number in {description}") from exc
    if not np.isfinite(values).all():
        raise ValueError(f"{path}: {description} contains a non-finite value")
    return values


def _read_wfx(path: Path) -> tuple[int, int, np.ndarray, dict]:
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise ValueError(f"cannot read WFX {path}") from exc
    electrons = _wfx_integer(text, "Number of Electrons", path)
    model = _section(text, "Model", path).strip()
    if model != "4C-DHF":
        raise ValueError(f"{path}: expected the enlarged 4C-DHF WFX model")

    spinor_count = _wfx_integer(text, "Kramers Spinor Count", path)
    pair_count = _wfx_integer(text, "Kramers Pair Spinor Count", path)
    if spinor_count != 2 * pair_count or pair_count < 1:
        raise ValueError(f"{path}: invalid WFX Kramers spinor counts")

    basis_order = tuple(line.strip() for line in
                        _section(text, "CCSDG Density Basis Order", path).splitlines()
                        if line.strip())
    if basis_order != _WFX_BASIS_ORDER:
        raise ValueError(f"{path}: unsupported CCSDG density basis ordering")

    block_section = _section(text, "Kramers State Specific Spinor 1-RDMs", path)
    if (block_section.count("<KRDM Block>") != 1
            or block_section.count("</KRDM Block>") != 1
            or block_section.count("<Real Part>") != 1
            or block_section.count("<Imag Part>") != 1):
        raise ValueError(f"{path}: malformed or duplicate selected CCSDG Lambda matrix block")
    blocks = re.findall(
        r"<KRDM Block>\s*(\d+)\s+(\S+)\s+(\d+)\s*"
        r"<Real Part>(.*?)</Real Part>\s*<Imag Part>(.*?)</Imag Part>\s*"
        r"</KRDM Block>",
        block_section,
        re.S,
    )
    if len(blocks) != 1:
        raise ValueError(f"{path}: expected exactly one selected CCSDG Lambda 1-RDM block")
    ordinal, kind, dimension_text, real_text, imag_text = blocks[0]
    dimension = int(dimension_text)
    if int(ordinal) != 1 or kind != _KIND or dimension != spinor_count:
        raise ValueError(f"{path}: expected root 1 CCSDG_LAMBDA_UNRELAXED in the 4C basis")
    real = _numbers(real_text, path, "selected CCSDG Lambda real matrix")
    imag = _numbers(imag_text, path, "selected CCSDG Lambda imaginary matrix")
    if real.size != dimension * dimension or imag.size != dimension * dimension:
        raise ValueError(f"{path}: selected CCSDG Lambda matrix dimensions do not match its data")
    # The DIRAC WFX extension and native checkpoint are both row-major for this expanded matrix.
    matrix = (real + 1j * imag).reshape((dimension, dimension), order="C")

    provenance_lines = [line.strip() for line in
                        _section(text, "CCSDG Density Provenance", path).splitlines()
                        if line.strip()]
    if len(provenance_lines) != 2 or provenance_lines[0] != _KIND:
        raise ValueError(f"{path}: malformed or method-mismatched CCSDG density provenance")
    values = _numbers(provenance_lines[1], path, "CCSDG density provenance")
    if values.size != 9 or not np.equal(values[[0, 1, 7, 8]],
                                        np.floor(values[[0, 1, 7, 8]])).all():
        raise ValueError(f"{path}: invalid CCSDG density provenance fields")
    provenance = {
        "reference_electrons": int(values[0]),
        "open_shells": int(values[1]),
        "density_trace": float(values[2]),
        "amplitude_rms": float(values[3]),
        "amplitude_tolerance": float(values[4]),
        "lambda_rms": float(values[5]),
        "lambda_tolerance": float(values[6]),
        "amplitude_iterations": int(values[7]),
        "lambda_iterations": int(values[8]),
    }
    if (provenance["reference_electrons"] != electrons
            or provenance["amplitude_tolerance"] <= 0.0
            or provenance["lambda_tolerance"] <= 0.0
            or provenance["amplitude_iterations"] < 1
            or provenance["lambda_iterations"] < 1):
        raise ValueError(f"{path}: inconsistent CCSDG density provenance")
    return electrons, pair_count, matrix, provenance


def _native_density(path: Path, wfx_pair_count: int) -> tuple[np.ndarray, dict]:
    try:
        native = h5py.File(path, "r")
    except OSError as exc:
        raise ValueError(f"cannot open native checkpoint {path}") from exc
    with native:
        try:
            density = native["result/wavefunctions/ccsdg"]
            basis = native["result/wavefunctions/scf/mobasis"]
        except KeyError as exc:
            raise ValueError(f"{path}: missing native CCSDG density or reference MO basis") from exc
        if density.file.id != native.id or basis.file.id != native.id:
            raise ValueError(f"{path}: native CCSDG density and basis must be local")

        n_mo = _integer(native, density, "n_mo")
        n_spinors = _integer(native, density, "n_spinors")
        n_positronic = _integer(native, density, "n_positronic")
        n_fsym = _integer(native, density, "n_fsym")
        n_open_shells = _integer(native, density, "n_open_shells")
        n_reference = _integer(native, density, "n_electrons_reference")
        if (n_mo < 1 or n_spinors != 2 * n_mo or not 0 <= n_positronic < n_mo
                or n_fsym < 1 or n_open_shells != 0 or n_reference < 1
                or 2 * (n_mo - n_positronic) != wfx_pair_count * 2):
            raise ValueError(f"{path}: unsupported native CCSDG basis dimensions or reference")
        if (_integer(native, density, "active") != 1
                or _scalar(native, density, "density_kind") != _KIND
                or _scalar(native, density, "density_basis") != _DENSITY_BASIS
                or _scalar(native, density, "orbital_order") != _ORBITAL_ORDER):
            raise ValueError(f"{path}: native density is not the supported CCSDG Lambda 1-RDM")
        irrep_sizes = np.asarray(_dataset(native, density, "n_mo_per_irrep")[...]).reshape(-1)
        if (irrep_sizes.size != n_fsym or irrep_sizes.dtype.kind not in "iu"
                or np.any(irrep_sizes < 0) or int(np.sum(irrep_sizes)) != n_mo):
            raise ValueError(f"{path}: native CCSDG irrep dimensions are inconsistent")

        for flag in ("amplitude_converged", "lambda_converged",
                     "lambda_export_requested", "lambda_export_attempted",
                     "lambda_export_refined"):
            if _integer(native, density, flag) != 1:
                raise ValueError(f"{path}: native CCSDG {flag} flag is not set")
        amplitude_rms = float(_scalar(native, density, "amplitude_rms"))
        amplitude_tolerance = float(_scalar(native, density, "amplitude_tolerance"))
        lambda_rms = float(_scalar(native, density, "lambda_rms"))
        lambda_tolerance = float(_scalar(native, density, "lambda_tolerance"))
        amplitude_iterations = _integer(native, density, "amplitude_iterations")
        lambda_iterations = _integer(native, density, "lambda_iterations")
        if (not np.isfinite([amplitude_rms, amplitude_tolerance,
                             lambda_rms, lambda_tolerance]).all()
                or amplitude_tolerance <= 0.0 or lambda_tolerance <= 0.0
                or amplitude_rms > amplitude_tolerance or lambda_rms > lambda_tolerance
                or amplitude_iterations < 1 or lambda_iterations < 1):
            raise ValueError(f"{path}: native CCSDG amplitude or Lambda state did not converge")

        flat_re = np.asarray(_dataset(native, density, "rdm_re")[...], dtype=np.float64).reshape(-1)
        flat_im = np.asarray(_dataset(native, density, "rdm_im")[...], dtype=np.float64).reshape(-1)
        if (flat_re.size != n_spinors * n_spinors or flat_im.size != flat_re.size
                or not np.isfinite(flat_re).all() or not np.isfinite(flat_im).all()):
            raise ValueError(f"{path}: native CCSDG matrix has an invalid shape or value")
        # STORE_CCSDG_RDM writes RDM_RE((I-1)*2NORBT+J), i.e. a full row-major matrix.
        matrix = (flat_re + 1j * flat_im).reshape((n_spinors, n_spinors), order="C")

        map_dataset = _dataset(native, basis, "mo_index_C1")
        map_raw = np.asarray(map_dataset[...]).reshape(-1)
        if (map_raw.shape != (n_mo,) or map_raw.dtype.kind not in "iu"
                or np.any(map_raw < 1) or np.any(map_raw > n_mo)
                or np.unique(map_raw).size != n_mo):
            raise ValueError(f"{path}: native C1 pair-to-MO map is not a permutation")
        c1_map = map_raw.astype(np.int64)
        shell_raw = np.asarray(_dataset(native, basis, "shell_id_C1")[...]).reshape(-1)
        if shell_raw.shape != (n_mo,) or shell_raw.dtype.kind not in "iu":
            raise ValueError(f"{path}: native C1 pair type map has an invalid shape or type")
        if int(np.count_nonzero(shell_raw == -2)) != n_positronic:
            raise ValueError(f"{path}: native positronic pair count disagrees with the C1 map")
        electron_c1_pairs = np.flatnonzero(shell_raw != -2)
        if electron_c1_pairs.size != wfx_pair_count:
            raise ValueError(f"{path}: electron pair count does not match the WFX basis")
        source_pairs_0 = c1_map[electron_c1_pairs] - 1
        source_spinors = np.column_stack((2 * source_pairs_0, 2 * source_pairs_0 + 1)).reshape(-1)
        electron_matrix = matrix[np.ix_(source_spinors, source_spinors)]
        electron_hermiticity = float(
            np.max(np.abs(electron_matrix - electron_matrix.conj().T))
        )

        occupations = np.asarray(
            _dataset(native, basis, "occupations_C1")[...], dtype=np.float64
        ).reshape(-1)
        if occupations.shape != (n_mo,) or not np.isfinite(occupations).all():
            raise ValueError(f"{path}: native reference occupations have an invalid shape or value")
        reference_occupations = occupations[electron_c1_pairs]
        reference_electrons = float(_scalar(native, density, "n_electrons_reference"))
        reported_electron_count = float(_scalar(native, density, "electron_count"))
        reported_count_error = float(_scalar(native, density, "electron_count_error"))
        computed_trace = float(np.real(np.trace(matrix)))
        selected_trace = float(np.real(np.trace(electron_matrix)))
        occupation_trace = 2.0 * float(np.sum(reference_occupations))
        if (not np.isfinite([reference_electrons, reported_electron_count,
                             reported_count_error, computed_trace, selected_trace,
                             occupation_trace]).all()
                or abs(reference_electrons - n_reference) > _TRACE_TOLERANCE
                or abs(reported_electron_count - n_reference) > _TRACE_TOLERANCE
                or abs(computed_trace - n_reference) > _TRACE_TOLERANCE
                or abs(selected_trace - n_reference) > _TRACE_TOLERANCE
                or abs(occupation_trace - n_reference) > _TRACE_TOLERANCE
                or abs(reported_count_error - (reported_electron_count - n_reference))
                > _TRACE_TOLERANCE):
            raise ValueError(f"{path}: native CCSDG matrix and reference electron counts disagree")

        reported_hermiticity = float(_scalar(native, density, "hermiticity_residual"))
        measured_hermiticity = float(np.max(np.abs(matrix - matrix.conj().T)))
        if (not np.isfinite(reported_hermiticity)
                or measured_hermiticity > _MAXIMUM_MATRIX_TOLERANCE
                or electron_hermiticity > _MAXIMUM_MATRIX_TOLERANCE
                or reported_hermiticity > _MAXIMUM_MATRIX_TOLERANCE):
            raise ValueError(f"{path}: native CCSDG matrix is not Hermitian")

        return electron_matrix, {
            "native_pair_count": n_mo,
            "native_spinor_count": n_spinors,
            "native_positronic_pair_count": n_positronic,
            "native_electron_pair_count": int(electron_c1_pairs.size),
            "native_irrep_count": n_fsym,
            "native_irrep_pair_counts": irrep_sizes.astype(int).tolist(),
            "c1_pair_to_native_pair": c1_map.tolist(),
            "electron_c1_pair_indices_zero_based": electron_c1_pairs.astype(int).tolist(),
            "selected_native_spinor_indices_zero_based": source_spinors.astype(int).tolist(),
            "reference_electrons": reference_electrons,
            "native_full_trace": computed_trace,
            "native_electron_sector_trace": selected_trace,
            "reference_occupation_trace": occupation_trace,
            "amplitude_rms": amplitude_rms,
            "amplitude_tolerance": amplitude_tolerance,
            "amplitude_iterations": amplitude_iterations,
            "lambda_rms": lambda_rms,
            "lambda_tolerance": lambda_tolerance,
            "lambda_iterations": lambda_iterations,
            "lambda_export_refined": True,
            "native_hermiticity_error": measured_hermiticity,
            "native_electron_sector_hermiticity_error": electron_hermiticity,
            "native_reported_hermiticity_error": reported_hermiticity,
            "scf_reference_matrix": np.diag(np.repeat(reference_occupations, 2)),
        }


def verify_ccsdg_lambda_state(
    checkpoint: Path, wfx: Path, tolerance: float = 1.0e-12
) -> dict:
    """Compare the root-1 unrelaxed CCSDG Lambda WFX matrix with its native HDF5 matrix."""
    if not 0.0 < tolerance <= _MAXIMUM_MATRIX_TOLERANCE:
        raise ValueError(
            "matrix tolerance must be positive and at most "
            f"{_MAXIMUM_MATRIX_TOLERANCE:g}"
        )
    checkpoint = Path(checkpoint).resolve(strict=True)
    wfx = Path(wfx).resolve(strict=True)
    checkpoint_sha256 = _file_sha256(checkpoint)
    wfx_sha256 = _file_sha256(wfx)
    electrons, _wfx_pairs, wfx_matrix, provenance = _read_wfx(wfx)
    native_matrix, native = _native_density(checkpoint, _wfx_pairs)
    delta = float(np.max(np.abs(wfx_matrix - native_matrix)))
    wfx_hermiticity = float(np.max(np.abs(wfx_matrix - wfx_matrix.conj().T)))
    native_hermiticity = native["native_hermiticity_error"]
    trace = float(np.real(np.trace(wfx_matrix)))
    provenance_fields = (
        ("reference_electrons", native["reference_electrons"]),
        ("open_shells", 0),
        ("amplitude_iterations", native["amplitude_iterations"]),
        ("lambda_iterations", native["lambda_iterations"]),
    )
    provenance_residuals = {
        "density_trace": (provenance["density_trace"], native["native_electron_sector_trace"]),
        "amplitude_rms": (provenance["amplitude_rms"], native["amplitude_rms"]),
        "amplitude_tolerance": (provenance["amplitude_tolerance"], native["amplitude_tolerance"]),
        "lambda_rms": (provenance["lambda_rms"], native["lambda_rms"]),
        "lambda_tolerance": (provenance["lambda_tolerance"], native["lambda_tolerance"]),
    }
    provenance_matches = all(
        type(provenance.get(key)) is int and provenance[key] == value
        for key, value in provenance_fields
    )
    provenance_matches = provenance_matches and abs(
        provenance_residuals["density_trace"][0] - provenance_residuals["density_trace"][1]
    ) <= _TRACE_TOLERANCE
    provenance_matches = provenance_matches and all(
        np.isclose(left, right, rtol=_PROVENANCE_REL_TOLERANCE,
                   atol=_PROVENANCE_ABS_TOLERANCE)
        for key, (left, right) in provenance_residuals.items()
        if key != "density_trace"
    )
    if (wfx_matrix.shape != native_matrix.shape or not np.isfinite(delta)
            or delta > tolerance or wfx_hermiticity > tolerance
            or abs(float(np.imag(np.trace(wfx_matrix)))) > tolerance
            or abs(electrons - native["reference_electrons"]) > _TRACE_TOLERANCE
            or abs(trace - native["reference_electrons"]) > _TRACE_TOLERANCE
            or not provenance_matches):
        raise ValueError(
            f"{wfx}: selected CCSDG Lambda matrix does not match the native matrix "
            f"(maximum absolute difference {delta:.6g})"
        )

    if _file_sha256(checkpoint) != checkpoint_sha256 or _file_sha256(wfx) != wfx_sha256:
        raise ValueError("native checkpoint or WFX changed during verification")
    scf_matrix = native.pop("scf_reference_matrix")
    return {
        "schema": "dirac.ccsdg-lambda-native-wfx-verification.v1",
        "status": "verified",
        "checkpoint": str(checkpoint),
        "checkpoint_sha256": checkpoint_sha256,
        "wfx": str(wfx),
        "wfx_sha256": wfx_sha256,
        "method": "CCSDG",
        "density_kind": _KIND,
        "wfx_state": 1,
        "normalization": "reference-restored total 1-RDM; direct electron-sector submatrix; no scaling",
        "electron_count": electrons,
        "native": native,
        "matrix": {
            "dimension": int(wfx_matrix.shape[0]),
            "max_abs_difference": delta,
            "absolute_tolerance": tolerance,
            "wfx_hermiticity_error": wfx_hermiticity,
            "native_electron_sector_hermiticity_error": native_hermiticity,
            "wfx_trace": trace,
            "native_electron_sector_trace": native["native_electron_sector_trace"],
            "scf_reference_trace": float(np.real(np.trace(scf_matrix))),
            "scf_reference_same_trace_max_abs_difference": float(
                np.max(np.abs(wfx_matrix - scf_matrix))
            ),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("wfx", type=Path)
    parser.add_argument("--tolerance", type=float, default=1.0e-12)
    args = parser.parse_args()
    try:
        result = verify_ccsdg_lambda_state(args.checkpoint, args.wfx, args.tolerance)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"dirac_ccsdg_lambda_state: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
