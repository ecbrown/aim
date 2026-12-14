#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Independently compare a selected DIRAC MP2 WFX 1-RDM with native HDF5.

Superseded by wolfram/verifiers/VerifyDiracMP2State.wls (package wolfram/AIMDirac.wl), which reads the same
checkpoint and WFX, calls the state check of libaim and writes a receipt. The "verdict_strict" of its receipt is this
script's verdict. Its default verdict differs for a WFX whose provenance lists no c1_column_to_native_mo (an older
export): this script refuses it, and the Wolfram script gives PASS-LIMITED when the matrices agree.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np


_KIND = "MP2_UNRELAXED"
_DENSITY_KIND = "MP2 unrelaxed total spinor 1-RDM"
_LAYOUT = "Fortran DMO(i,j,k); scalar k=IPQTOQ(1,0); full size"
_TRACE_TOLERANCE = 1.0e-8
_MAXIMUM_MATRIX_TOLERANCE = 1.0e-12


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
        return value.decode("utf-8", errors="strict")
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


def _numbers(text: str, path: Path) -> np.ndarray:
    try:
        values = np.asarray([float(token.replace("D", "E").replace("d", "e"))
                             for token in text.split()], dtype=np.float64)
    except ValueError as exc:
        raise ValueError(f"{path}: invalid number in selected MP2 density") from exc
    if not np.isfinite(values).all():
        raise ValueError(f"{path}: selected MP2 density contains a non-finite value")
    return values


def _read_wfx(path: Path) -> tuple[int, np.ndarray, dict]:
    text = path.read_text(encoding="utf-8")
    electron_text = _section(text, "Number of Electrons", path).strip()
    if not re.fullmatch(r"\d+", electron_text):
        raise ValueError(f"{path}: invalid electron count")
    electrons = int(electron_text)
    block = _section(text, "Kramers State Specific Spinor 1-RDMs", path)
    record = re.fullmatch(
        r"\s*<KRDM Block>\s*(\d+)\s+(\S+)\s+(\d+)\s*"
        r"<Real Part>(.*?)</Real Part>\s*<Imag Part>(.*?)</Imag Part>\s*"
        r"</KRDM Block>\s*", block, re.S,
    )
    if record is None:
        raise ValueError(f"{path}: malformed selected spinor 1-RDM block")
    ordinal, kind, dimension = int(record.group(1)), record.group(2), int(record.group(3))
    if ordinal != 1 or kind != _KIND or dimension < 2 or dimension % 2:
        raise ValueError(f"{path}: expected MP2_UNRELAXED state ordinal 1")
    real = _numbers(record.group(4), path)
    imag = _numbers(record.group(5), path)
    if real.size != dimension * dimension or imag.size != dimension * dimension:
        raise ValueError(f"{path}: selected spinor 1-RDM dimensions do not match its data")
    matrix = (real + 1j * imag).reshape((dimension, dimension), order="C")
    try:
        provenance = json.loads(_section(text, "MP2 Unrelaxed Density Provenance", path))
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path}: malformed MP2 density provenance") from exc
    if not isinstance(provenance, dict) or provenance.get("kind") != _KIND:
        raise ValueError(f"{path}: missing MP2_UNRELAXED density provenance")
    return electrons, matrix, provenance


def _native_density(path: Path, spinor_dimension: int) -> tuple[np.ndarray, dict]:
    try:
        native = h5py.File(path, "r")
    except OSError as exc:
        raise ValueError(f"cannot open native checkpoint {path}") from exc
    with native:
        try:
            mbpt = native["result/wavefunctions/mbpt"]
            density = mbpt["mp2_density"]
        except KeyError as exc:
            raise ValueError(f"{path}: native checkpoint has no MP2 density") from exc
        if mbpt.file.id != native.id or density.file.id != native.id:
            raise ValueError(f"{path}: native MP2 density groups must be local")
        if _scalar(native, mbpt, "method") != "MP2":
            raise ValueError(f"{path}: native wavefunction method is not MP2")
        n_mo = _integer(native, density, "n_mo")
        n_fsym = _integer(native, density, "n_fsym")
        nz = _integer(native, density, "nz")
        if (n_mo < 1 or n_fsym < 1 or 2 * n_mo != spinor_dimension or nz != 1
                or _integer(native, density, "reference_density_added") != 1
                or _scalar(native, density, "density_kind") != _DENSITY_KIND
                or _scalar(native, density, "matrix_layout") != _LAYOUT):
            raise ValueError(f"{path}: unsupported native MP2 density layout or state")

        basis_path = _scalar(native, density, "basis_group")
        if not isinstance(basis_path, str) or not basis_path.strip("/"):
            raise ValueError(f"{path}: invalid linked native basis path")
        try:
            basis = native[basis_path.lstrip("/")]
        except KeyError as exc:
            raise ValueError(f"{path}: native linked basis group is absent") from exc
        if not isinstance(basis, h5py.Group) or basis.file.id != native.id:
            raise ValueError(f"{path}: native linked basis group must be local")
        basis_id = _integer(native, density, "basis_mobasis_id")
        if _integer(native, basis, "mobasis_id") != basis_id:
            raise ValueError(f"{path}: linked basis identity does not match the MP2 density")

        flat = np.asarray(_dataset(native, density, "density_mo")[...], dtype=np.float64)
        if flat.size != n_mo * n_mo * nz or not np.isfinite(flat).all():
            raise ValueError(f"{path}: native MP2 DMO has an invalid shape or value")
        dmo = flat.reshape((n_mo, n_mo, nz), order="F")[:, :, 0]
        if "mo_index_C1" in basis:
            c1_map = np.asarray(_dataset(native, basis, "mo_index_C1")[...]).reshape(-1)
            if c1_map.shape != (n_mo,) or c1_map.dtype.kind not in "iu":
                raise ValueError(f"{path}: native C1 MO map has an invalid shape or type")
            if (np.any(c1_map < 1) or np.any(c1_map > n_mo)
                    or np.unique(c1_map).size != n_mo):
                raise ValueError(f"{path}: native C1 MO map is not a permutation")
            map_source = "native mo_index_C1"
        elif n_fsym == 1:
            c1_map = np.arange(1, n_mo + 1, dtype=np.int64)
            map_source = "single-irrep identity"
        else:
            raise ValueError(f"{path}: multi-irrep basis lacks native mo_index_C1")
        c1_map = c1_map.astype(np.int64)
        pair_density = dmo[np.ix_(c1_map - 1, c1_map - 1)]
        expected = np.zeros((spinor_dimension, spinor_dimension), dtype=np.complex128)
        expected[0::2, 0::2] = pair_density / 2.0
        expected[1::2, 1::2] = pair_density / 2.0

        occupations = np.asarray(_dataset(native, basis, "occupations_C1")[...], dtype=np.float64).reshape(-1)
        reference = float(_scalar(native, density, "reference_electrons"))
        reported_trace = float(_scalar(native, density, "density_trace"))
        calculated_trace = float(np.trace(pair_density))
        if (occupations.size != n_mo or not np.isfinite(occupations).all()
                or not np.isfinite(reference) or not np.isfinite(reported_trace)
                or abs(calculated_trace - reported_trace) > _TRACE_TOLERANCE
                or abs(2.0 * float(np.sum(occupations)) - reference) > _TRACE_TOLERANCE):
            raise ValueError(f"{path}: native MP2 density and reference counts disagree")
        return expected, {
            "native_mo_count": n_mo,
            "native_irrep_count": n_fsym,
            "native_c1_map_source": map_source,
            "native_c1_map": c1_map.tolist(),
            "basis_mobasis_id": basis_id,
            "reference_electrons": reference,
            "density_trace": reported_trace,
            "scf_reference_kramers_pairs": float(np.sum(occupations)),
        }


def verify_mp2_state(checkpoint: Path, wfx: Path, tolerance: float = 1.0e-15) -> dict:
    """Check the selected MP2 WFX matrix against native ``mp2_density/density_mo``."""
    if not 0.0 < tolerance <= _MAXIMUM_MATRIX_TOLERANCE:
        raise ValueError(f"matrix tolerance must be positive and at most {_MAXIMUM_MATRIX_TOLERANCE:g}")
    electrons, wfx_matrix, provenance = _read_wfx(Path(wfx))
    expected, native = _native_density(Path(checkpoint), wfx_matrix.shape[0])
    delta = float(np.max(np.abs(wfx_matrix - expected)))
    wfx_hermiticity = float(np.max(np.abs(wfx_matrix - wfx_matrix.conj().T)))
    native_hermiticity = float(np.max(np.abs(expected - expected.conj().T)))
    trace = float(np.real(np.trace(wfx_matrix)))
    mapping = native["native_c1_map"]
    reported_trace = provenance.get("density_trace")
    provenance_map = provenance.get("c1_column_to_native_mo")
    if (not np.isfinite(delta) or delta > tolerance
            or wfx_hermiticity > tolerance or native_hermiticity > tolerance
            or abs(float(np.imag(np.trace(wfx_matrix)))) > tolerance
            or abs(electrons - native["reference_electrons"]) > _TRACE_TOLERANCE
            or abs(trace - native["reference_electrons"]) > _TRACE_TOLERANCE
            or any(type(provenance.get(key)) is not int or provenance[key] != value
                   for key, value in (("wfx_state", 1), ("electron_count", electrons),
                                      ("basis_mobasis_id", native["basis_mobasis_id"])))
            or type(provenance.get("reference_electrons")) not in (int, float)
            or provenance["reference_electrons"] != electrons
            or not isinstance(provenance_map, list) or any(type(i) is not int for i in provenance_map)
            or provenance_map != mapping
            or type(reported_trace) not in (int, float) or not np.isfinite(reported_trace)
            or abs(reported_trace - native["density_trace"]) > _TRACE_TOLERANCE):
        raise ValueError(f"{wfx}: selected MP2 density does not match the native MP2 matrix "
                         f"(maximum absolute difference {delta:.6g})")
    return {
        "status": "verified",
        "checkpoint": str(Path(checkpoint)),
        "wfx": str(Path(wfx)),
        "density_kind": _KIND,
        "wfx_state": 1,
        "electron_count": electrons,
        "native": native,
        "matrix": {
            "dimension": int(wfx_matrix.shape[0]),
            "max_abs_difference": delta,
            "absolute_tolerance": tolerance,
            "wfx_hermiticity_error": wfx_hermiticity,
            "native_hermiticity_error": native_hermiticity,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("wfx", type=Path)
    parser.add_argument("--tolerance", type=float, default=1.0e-15)
    args = parser.parse_args()
    try:
        result = verify_mp2_state(args.checkpoint, args.wfx, args.tolerance)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"dirac_mp2_state: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
