#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Physical and structural invariant auditor for libaim deliverables (.h5/.wfx/.json)."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import h5py
import numpy as np


def _as_float(val: Any) -> float | None:
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return float(val)
    return None


def _read_scalar_float(dset: h5py.Dataset) -> float | None:
    arr = np.asarray(dset[()])
    if arr.size == 0:
        return None
    return float(arr.reshape(-1)[0])


def _read_scalar_int(dset: h5py.Dataset) -> int | None:
    arr = np.asarray(dset[()])
    if arr.size == 0:
        return None
    return int(arr.reshape(-1)[0])


def _is_3d_periodic(mol: h5py.Group) -> bool:
    if "periodic" not in mol or not isinstance(mol["periodic"], h5py.Group):
        return False
    pgrp = mol["periodic"]
    for key in ("ndim", "n_dim", "dim", "dimensionality"):
        if key in pgrp and isinstance(pgrp[key], h5py.Dataset):
            val = _read_scalar_int(pgrp[key])
            if val == 3:
                return True
    for key, val in pgrp.attrs.items():
        if key in ("ndim", "n_dim", "dim", "dimensionality"):
            try:
                if int(np.asarray(val).reshape(-1)[0]) == 3:
                    return True
            except Exception:
                pass
    return False


def _find_mol_group(root: h5py.File) -> h5py.Group | None:
    if "aim" in root and isinstance(root["aim"], h5py.Group):
        return root
    if "molecules" in root and isinstance(root["molecules"], h5py.Group):
        mols = root["molecules"]
        for name in mols:
            item = mols[name]
            if isinstance(item, h5py.Group):
                return item
    return None


def _check_finite_recursive(grp: h5py.Group, prefix: str, issues: list[str]) -> None:
    def _visitor(name: str, obj: Any) -> None:
        if not isinstance(obj, h5py.Dataset):
            return
        try:
            arr = np.asarray(obj[()])
        except Exception as exc:
            issues.append(f"{prefix}/{name}: unreadable dataset ({exc})")
            return
        if arr.dtype.kind in ("f", "c", "i", "u"):
            if not np.all(np.isfinite(arr)):
                issues.append(f"{prefix}/{name}: contains non-finite values")

    grp.visititems(_visitor)


def audit_aim_deliverables(
    in_wfx: Path,
    in_h5: Path | None,
    out_h5: Path,
    out_wfx: Path,
    aim_json: Path,
) -> list[str]:
    """Audit libaim deliverables for file completeness and physical/topological invariants."""
    issues: list[str] = []

    req: list[tuple[str, Path]] = [
        ("in_wfx", in_wfx),
        ("out_h5", out_h5),
        ("out_wfx", out_wfx),
        ("aim_json", aim_json),
    ]
    if in_h5 is not None:
        req.append(("in_h5", in_h5))
    for label, path in req:
        if not path.is_file():
            issues.append(f"missing {label}: {path.name}")
        elif path.stat().st_size <= 0:
            issues.append(f"empty {label}: {path.name}")
    if issues:
        return issues

    try:
        data = json.loads(aim_json.read_text(encoding="utf-8"))
    except Exception as exc:
        return [f"invalid aim_json ({aim_json.name}): {exc}"]

    if data.get("run_rc") != 0:
        issues.append(f"run_rc={data.get('run_rc')} (expected 0)")
    if data.get("status") != "completed":
        issues.append(f"status={data.get('status')!r} (expected 'completed')")
    if data.get("n_unconverged_basins", -1) != 0:
        issues.append(f"n_unconverged_basins={data.get('n_unconverged_basins')} (expected 0)")
    if data.get("libver") != [2, 2]:
        issues.append(f"libver={data.get('libver')!r} (expected [2, 2])")

    scalar_vals: dict[str, float] = {}
    for key in ("sum_N", "sum_G", "sum_K", "sum_L"):
        val = _as_float(data.get(key))
        if val is None or not math.isfinite(val):
            issues.append(f"{key}={data.get(key)!r} is missing or non-finite")
        else:
            scalar_vals[key] = val

    has_iqa = data.get("has_iqa") == 1
    if has_iqa:
        val_iqa = _as_float(data.get("sum_E_IQA"))
        if val_iqa is None or not math.isfinite(val_iqa):
            issues.append(f"sum_E_IQA={data.get('sum_E_IQA')!r} is missing or non-finite with has_iqa=1")

    euler_raw = data.get("euler")
    if euler_raw is None:
        euler_raw = data.get("euler_characteristic")
    euler = int(euler_raw) if isinstance(euler_raw, (int, float)) and not isinstance(euler_raw, bool) else None

    try:
        with h5py.File(out_h5, "r") as h5f:
            mol = _find_mol_group(h5f)
            if mol is None:
                issues.append(f"out_h5 missing molecule group (/aim or /molecules/*): {out_h5.name}")
                return issues

            is_3d_per = _is_3d_periodic(mol)
            sum_N = scalar_vals.get("sum_N")
            if sum_N is not None and "system" in mol and isinstance(mol["system"], h5py.Group):
                sys_grp = mol["system"]
                if "n_electrons" in sys_grp and isinstance(sys_grp["n_electrons"], h5py.Dataset):
                    n_elec = _read_scalar_float(sys_grp["n_electrons"])
                    if n_elec is not None and math.isfinite(n_elec):
                        tol_n = max(5e-3, 2e-4 * max(1.0, abs(n_elec)))
                        diff_n = abs(sum_N - n_elec)
                        if diff_n > tol_n:
                            issues.append(
                                f"population mismatch: sum_N={sum_N:.8g} vs n_electrons={n_elec:.8g} (|diff|={diff_n:.3e} > {tol_n:.3e})"
                            )

            if "aim" not in mol or not isinstance(mol["aim"], h5py.Group):
                issues.append("out_h5 missing /aim group")
                return issues
            g_aim = mol["aim"]

            topo_flags: int | None = None
            if "topology" in g_aim and isinstance(g_aim["topology"], h5py.Group):
                g_topo = g_aim["topology"]
                if "status_flags" in g_topo and isinstance(g_topo["status_flags"], h5py.Dataset):
                    tf_f = _read_scalar_float(g_topo["status_flags"])
                    if tf_f is not None and math.isfinite(tf_f):
                        topo_flags = int(round(tf_f))

            if (not is_3d_per and not (sum_N is not None and sum_N <= 1e-12) and
                    topo_flags is not None and (topo_flags & 256) != 0 and (topo_flags & 1) == 0):
                if euler is None or euler < 2:
                    issues.append(f"euler={euler_raw!r} (expected >= 2 for verified separate regions)")
            else:
                expected_euler = 0 if (is_3d_per or (sum_N is not None and sum_N <= 1e-12)) else 1
                if euler is None or euler != expected_euler:
                    issues.append(f"euler={euler_raw!r} (expected {expected_euler})")

            pop_n: np.ndarray | None = None
            if "basins" not in g_aim or not isinstance(g_aim["basins"], h5py.Group):
                issues.append("out_h5 missing /aim/basins group")
            else:
                g_bas = g_aim["basins"]
                lengths: list[int] = []
                for ds_name in ("nuclear_charge", "N", "q"):
                    if ds_name not in g_bas or not isinstance(g_bas[ds_name], h5py.Dataset):
                        issues.append(f"out_h5 missing /aim/basins/{ds_name}")
                        continue
                    arr = np.asarray(g_bas[ds_name][()], dtype=float).reshape(-1)
                    lengths.append(int(arr.size))
                    if arr.size == 0 or not np.all(np.isfinite(arr)):
                        issues.append(f"out_h5 /aim/basins/{ds_name} empty or non-finite")
                    if ds_name == "N":
                        pop_n = arr
                if lengths and (min(lengths) < 1 or len(set(lengths)) != 1):
                    issues.append(f"out_h5 /aim/basins length mismatch: {lengths}")

            if has_iqa:
                if "iqa" not in g_aim or not isinstance(g_aim["iqa"], h5py.Group):
                    issues.append("out_h5 missing /aim/iqa group with has_iqa=1")
                else:
                    g_iqa = g_aim["iqa"]
                    e_arr: np.ndarray | None = None
                    e_key = ""
                    for cand in ("e_intra", "E_dcb", "E_coulomb", "e_iqa", "intra_energy"):
                        if cand in g_iqa and isinstance(g_iqa[cand], h5py.Dataset):
                            e_arr = np.asarray(g_iqa[cand][()], dtype=float).reshape(-1)
                            e_key = cand
                            break
                    if e_arr is None or e_arr.size == 0:
                        issues.append("out_h5 /aim/iqa missing intra-atomic energy array")
                    elif pop_n is not None and e_arr.size == pop_n.size:
                        mask = pop_n > 1e-12
                        if np.any(mask) and not np.all(np.isfinite(e_arr[mask])):
                            issues.append(f"out_h5 /aim/iqa/{e_key} non-finite on populated basin")
                    elif not np.all(np.isfinite(e_arr)):
                        issues.append(f"out_h5 /aim/iqa/{e_key} non-finite")

            if "multicomponent" in mol and isinstance(mol["multicomponent"], h5py.Group):
                _check_finite_recursive(mol["multicomponent"], "multicomponent", issues)
    except Exception as exc:
        issues.append(f"failed reading out_h5 ({out_h5.name}): {exc}")

    return issues


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit libaim deliverable files for invariants.")
    parser.add_argument("--in-wfx", type=Path, required=True)
    parser.add_argument("--in-h5", type=Path, default=None)
    parser.add_argument("--out-h5", type=Path, required=True)
    parser.add_argument("--out-wfx", type=Path, required=True)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()

    issues = audit_aim_deliverables(args.in_wfx, args.in_h5, args.out_h5, args.out_wfx, args.json)
    if issues:
        for item in issues:
            print(f"AUDIT ISSUE: {item}")
        return 1
    print("AUDIT OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
