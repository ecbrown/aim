#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Build bounded zero-flux IAS mesh patches for the DIRAC Zoo.

The generator consumes frozen WFX objects and existing topology sidecars. It
does not run DIRAC or critical-point searches. The first supported patch is a
finite disk on a diatomic reflection plane, accepted only after checking the
WFX density and its normal derivative. A projected-descent local chart is
available for selected heteronuclear BCPs; its side ownership and mesh flux
are checked on bounded samples before the patch is emitted.

All numerical checks are sampled diagnostics, not interval certificates. A
missing patch is reported as pending unless the clean topology has only one
attractor, in which case the WFX has no distinct pair of electron basins.
"""

from __future__ import annotations

import argparse
import ctypes as ct
import hashlib
import importlib.util
import json
import math
import re
import sys
import zipfile
from pathlib import Path

import numpy as np


DOUBLE_PTR = ct.POINTER(ct.c_double)
INT32 = ct.c_int32
INT64 = ct.c_int64
VOID = ct.c_void_p


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _ptr(array: np.ndarray | None):
    if array is None:
        return DOUBLE_PTR()
    return array.ctypes.data_as(DOUBLE_PTR)


def load_replay_module(path: Path):
    spec = importlib.util.spec_from_file_location("aim_dirac_replay_wfx", path.resolve())
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load DIRAC replay helper: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class Density:
    """Single-threaded WFX density using the reviewed RFwB 4C reconstruction."""

    def __init__(self, library: Path, wfx: Path, replay_driver: Path, dirac_source: Path):
        self.library_sha256 = sha256(library)
        self.replay = load_replay_module(replay_driver)
        self.lib = self.replay.load_library(library.resolve())
        self.lib.aim_ctx_create.restype = VOID
        self.lib.aim_ctx_create.argtypes = [INT32, INT32]
        self.lib.aim_ctx_destroy.restype = None
        self.lib.aim_ctx_destroy.argtypes = [VOID]
        self.lib.aim_wfn_destroy.restype = None
        self.lib.aim_wfn_destroy.argtypes = [VOID]
        self.lib.aim_eval_density_batch.restype = INT32
        self.lib.aim_eval_density_batch.argtypes = [
            VOID, VOID, INT64, DOUBLE_PTR, INT32, INT32,
            DOUBLE_PTR, DOUBLE_PTR, DOUBLE_PTR, DOUBLE_PTR, DOUBLE_PTR, DOUBLE_PTR,
        ]
        self.ctx = self.lib.aim_ctx_create(1, 1)
        if not self.ctx:
            raise RuntimeError("aim_ctx_create failed")
        self.wfn = None
        try:
            reader = self.replay.load_reader(dirac_source)
            data = reader.parse_expanded_wfx_relativistic(str(wfx.resolve()))
            self.reader = reader
            self.wfx_data = data
            self.wfn, self.xyz, self.charges, self.n_primitives = self.replay.reconstruct(
                wfx.resolve(), data, self.lib, reader.WFX_TYPE_TO_LMN,
            )
        except Exception:
            self.lib.aim_ctx_destroy(self.ctx)
            self.ctx = None
            raise
        if not self.wfn:
            self.lib.aim_ctx_destroy(self.ctx)
            self.ctx = None
            raise RuntimeError("DIRAC WFX reconstruction returned no wavefunction")

    def evaluate(self, points: np.ndarray, deriv_order: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        points = np.ascontiguousarray(points, dtype=np.float64).reshape(-1, 3)
        n = points.shape[0]
        rho = np.empty(n, dtype=np.float64)
        grad = np.empty((n, 3), dtype=np.float64) if deriv_order >= 1 else None
        hess = np.empty((n, 9), dtype=np.float64) if deriv_order >= 2 else None
        status = self.lib.aim_eval_density_batch(
            self.ctx, self.wfn, n, _ptr(points), deriv_order, 0,
            _ptr(rho), _ptr(grad), _ptr(hess), DOUBLE_PTR(), DOUBLE_PTR(), DOUBLE_PTR(),
        )
        if status != 0:
            raise RuntimeError(f"aim_eval_density_batch returned status {status}")
        return rho, grad, hess

    def reference_density(self, points: np.ndarray) -> np.ndarray:
        """Evaluate directly from the parsed WFX using RFwB's Python reader."""
        fields = self.reader.evaluate_wfx_relativistic_fields(self.wfx_data, points)
        return np.asarray(fields["psi_dag_psi"], dtype=np.float64)

    def close(self):
        if self.wfn:
            self.lib.aim_wfn_destroy(self.wfn)
            self.wfn = None
        if self.ctx:
            self.lib.aim_ctx_destroy(self.ctx)
            self.ctx = None

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()


def wfx_geometry(path: Path) -> tuple[np.ndarray, np.ndarray]:
    # These three blocks precede the primitive/orbital coefficient data in
    # DIRAC WFX. Read just a bounded prefix so large exports stay cheap.
    with path.open("rb") as stream:
        prefix = stream.read(1 << 20).decode("ascii", errors="ignore")

    def block(name: str) -> str:
        match = re.search(rf"<{re.escape(name)}>(.*?)</{re.escape(name)}>", prefix, flags=re.S)
        if not match:
            raise ValueError(f"missing WFX block <{name}>")
        return match.group(1)

    n_nuclei = int(block("Number of Nuclei").strip())
    charges = np.fromstring(block("Nuclear Charges"), sep=" ", dtype=np.float64)
    xyz = np.fromstring(block("Nuclear Cartesian Coordinates"), sep=" ", dtype=np.float64)
    if charges.size != n_nuclei or xyz.size != 3 * n_nuclei:
        raise ValueError("WFX nuclear block lengths are inconsistent")
    return charges, xyz.reshape(n_nuclei, 3)


def load_topologies(root: Path | None) -> dict[str, list[tuple[Path, dict]]]:
    out: dict[str, list[tuple[Path, dict]]] = {}
    if root is None or not root.is_dir():
        return out
    for path in sorted(root.rglob("topology.json")):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        digest = record.get("wfx_sha256")
        if isinstance(digest, str) and len(digest) == 64:
            out.setdefault(digest, []).append((path, record))
    for records in out.values():
        records.sort(key=lambda item: (
            item[1].get("topology", {}).get("status") != 0,
            item[1].get("topology", {}).get("search_flags", 0) != 0,
            item[1].get("topology", {}).get("failed_local_tests", 0) != 0,
            item[1].get("topology", {}).get("density_floor", math.inf),
            str(item[0]),
        ))
    return out


def resolve_wfx(case: dict, root: Path | None, archive: zipfile.ZipFile | None,
                cache_dir: Path | None) -> Path | None:
    wfx = case.get("wfx") or {}
    digest = wfx.get("sha256")
    case_id = str(case.get("case", "")).zfill(3)
    if not isinstance(digest, str) or len(digest) != 64:
        return None
    if root is not None:
        candidates = [
            root / f"{digest}.wfx",
            root / "objects" / f"{digest}.wfx",
            root / "wfx" / f"{digest}.wfx",
            root / "wfx" / case_id / "DIRAC.wfx",
            root / case_id / "DIRAC.wfx",
        ]
        for candidate in candidates:
            if candidate.is_file():
                return candidate
        matches = list(root.rglob(f"{digest}.wfx"))
        if matches:
            return matches[0]
    if archive is not None and cache_dir is not None:
        member = f"wfx/{digest}.wfx"
        try:
            info = archive.getinfo(member)
        except KeyError:
            return None
        cache_dir.mkdir(parents=True, exist_ok=True)
        cached = cache_dir / f"{digest}.wfx"
        if not cached.is_file() or cached.stat().st_size != info.file_size:
            temp = cached.with_suffix(".tmp")
            temp.write_bytes(archive.read(member))
            temp.replace(cached)
        return cached
    return None


def _mesh_triangles(rings: int, directions: int) -> list[list[int]]:
    triangles: list[list[int]] = []
    first = 1
    for i in range(directions):
        triangles.append([0, first + i, first + (i + 1) % directions])
    for ring in range(1, rings):
        inner = 1 + (ring - 1) * directions
        outer = 1 + ring * directions
        for i in range(directions):
            j = (i + 1) % directions
            a, b = inner + i, outer + i
            c, d = outer + j, inner + j
            triangles.append([a, b, c])
            triangles.append([a, c, d])
    return triangles


def _plane_basis(normal: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    normal = normal / np.linalg.norm(normal)
    reference = np.eye(3)[int(np.argmin(np.abs(normal)))]
    e1 = np.cross(normal, reference)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    e2 /= np.linalg.norm(e2)
    return e1, e2


def reflection_diagnostics(density: Density, charges: np.ndarray, xyz: np.ndarray,
                           radius: float) -> dict | None:
    if len(charges) != 2 or not math.isclose(float(charges[0]), float(charges[1]), abs_tol=1e-12):
        return None
    center = xyz.mean(axis=0)
    bond = xyz[0] - xyz[1]
    distance = float(np.linalg.norm(bond))
    if distance <= 1e-8:
        return None
    normal = bond / distance
    if np.max(np.abs((xyz - center) @ normal)) < distance * 0.49:
        return None
    e1, e2 = _plane_basis(normal)

    # Deterministic cylindrical samples test both invariance off the plane and
    # zero normal derivative on it. Tail points are included, but the relative
    # density comparison is normalized by the largest sampled density.
    radii = np.array([0.0, 0.25, 0.65, 1.35, 2.35, min(radius * 0.95, 3.2)])
    theta = 2.0 * math.pi * np.arange(16, dtype=np.float64) / 16
    heights = np.array([0.12, 0.36, 0.82], dtype=np.float64)
    reflected_a = []
    reflected_b = []
    plane_points = []
    for r in radii:
        circle = center + r * (np.cos(theta)[:, None] * e1 + np.sin(theta)[:, None] * e2)
        plane_points.extend(circle)
        for h in heights:
            reflected_a.extend(circle + h * normal)
            reflected_b.extend(circle - h * normal)
    a = np.asarray(reflected_a, dtype=np.float64)
    b = np.asarray(reflected_b, dtype=np.float64)
    rho_a = density.reference_density(a)
    rho_b = density.reference_density(b)
    scale = max(float(np.max(rho_a)), float(np.max(rho_b)), np.finfo(float).tiny)
    max_abs_reflection_delta = float(np.max(np.abs(rho_a - rho_b)))
    max_scaled_reflection_delta = max_abs_reflection_delta / scale

    _rho, plane_grad, _ = density.evaluate(np.asarray(plane_points), 1)
    normal_grad = np.abs(plane_grad @ normal)
    grad_norm = np.linalg.norm(plane_grad, axis=1)
    valid = grad_norm > max(1e-10, float(np.max(grad_norm)) * 1e-10)
    max_normal_gradient_relative = float(np.max(normal_grad[valid] / grad_norm[valid])) if np.any(valid) else math.inf
    max_abs_normal_gradient = float(np.max(normal_grad))

    difference_step = 1e-4
    plane_array = np.asarray(plane_points, dtype=np.float64)
    rho_plus = density.reference_density(plane_array + difference_step * normal)
    rho_minus = density.reference_density(plane_array - difference_step * normal)
    fd_normal_derivative = np.abs((rho_plus - rho_minus) / (2.0 * difference_step))
    fd_ratio = fd_normal_derivative[valid] / grad_norm[valid] if np.any(valid) else np.asarray([math.inf])

    return {
        "sample_count_reflection_pairs": int(len(a)),
        "sample_count_plane_gradients": int(len(plane_points)),
        "independent_reader_max_abs_reflection_density_delta_e_bohr3": max_abs_reflection_delta,
        "independent_reader_reflection_density_delta_over_sampled_max": max_scaled_reflection_delta,
        "max_abs_plane_normal_gradient_e_bohr4": max_abs_normal_gradient,
        "aim_analytic_max_relative_plane_normal_gradient": max_normal_gradient_relative,
        "independent_reader_max_relative_plane_normal_gradient_fd": float(np.max(fd_ratio)),
        "independent_reader_normal_gradient_fd_step_bohr": difference_step,
        "validation_scope": "direct WFX-reader density samples plus AIM analytic gradient samples; not an interval certificate",
    }


def reflection_plane_patch(density: Density, digest: str, charges: np.ndarray, xyz: np.ndarray,
                           topology: dict, radius: float = 3.5, rings: int = 14,
                           directions: int = 48) -> dict | None:
    if topology.get("status") != 0 or topology.get("search_flags", 0) != 0 or topology.get("failed_local_tests", 0) != 0:
        return None
    diags = reflection_diagnostics(density, charges, xyz, radius)
    if diags is None:
        return None
    if diags["independent_reader_reflection_density_delta_over_sampled_max"] > 2e-10:
        return None
    if diags["aim_analytic_max_relative_plane_normal_gradient"] > 2e-8:
        return None
    if diags["independent_reader_max_relative_plane_normal_gradient_fd"] > 2e-6:
        return None

    center = xyz.mean(axis=0)
    normal = (xyz[0] - xyz[1]) / np.linalg.norm(xyz[0] - xyz[1])
    e1, e2 = _plane_basis(normal)
    vertices = [center.tolist()]
    for ring in range(1, rings + 1):
        r = radius * ring / rings
        for i in range(directions):
            theta = 2.0 * math.pi * i / directions
            point = center + r * (math.cos(theta) * e1 + math.sin(theta) * e2)
            vertices.append(point.tolist())
    vertices_array = np.asarray(vertices, dtype=np.float64)
    rho, _grad, _ = density.evaluate(vertices_array, 0)
    diagnostics = {
        **diags,
        "construction": "finite disk on equal-charge diatomic reflection plane; WFX symmetry checked on samples",
        "wfx_sha256": digest,
        "density_evaluator_library_sha256": density.library_sha256,
        "plane_point_bohr": center.tolist(),
        "plane_normal_unit": normal.tolist(),
        "radius_bohr": radius,
        "rings": rings,
        "directions_per_ring": directions,
        "vertex_count": len(vertices),
        "triangle_count": rings * directions * 2 - directions,
        "density_range_e_bohr3": [float(np.min(rho)), float(np.max(rho))],
        "topology_status": topology.get("status"),
        "topology_search_flags": topology.get("search_flags", 0),
    }
    return {
        "label": f"WFX-sample-checked diatomic midplane disk (R={radius:g} bohr)",
        "vertices_bohr": vertices,
        "triangles": _mesh_triangles(rings, directions),
        "diagnostics": diagnostics,
    }


def periodic_lagrange(angles: np.ndarray, values: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """Four-point periodic Lagrange remesh, matching the RFwB chart pilot."""
    n = len(angles)
    result = np.empty(len(targets), dtype=np.float64)
    start = float(angles[0])
    for k, original_target in enumerate(targets):
        target = float(original_target)
        while target < start:
            target += 2.0 * math.pi
        while target >= start + 2.0 * math.pi:
            target -= 2.0 * math.pi
        bracket = int(np.searchsorted(angles, target, side="right") - 1)
        if bracket < 0:
            bracket = n - 1
        idxs = [bracket - 1, bracket, bracket + 1, bracket + 2]
        x4 = []
        y4 = []
        for raw_i in idxs:
            wrapped = raw_i % n
            turns = math.floor(raw_i / n)
            x4.append(float(angles[wrapped] + turns * 2.0 * math.pi))
            y4.append(float(values[wrapped]))
        if not (x4[1] <= target <= x4[2]):
            raise ValueError("periodic remesh target left its interpolation bracket")
        val = 0.0
        for j in range(4):
            term = y4[j]
            for l in range(4):
                if l != j:
                    term *= (target - x4[l]) / (x4[j] - x4[l])
            val += term
        result[k] = val
    return result


def _chart_rhs(density: Density, saddle: np.ndarray, axis: int, first: int, second: int,
               log_radius: float, x: np.ndarray, theta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    radius = math.exp(log_radius)
    points = np.empty((len(theta), 3), dtype=np.float64)
    points[:, axis] = x
    points[:, first] = saddle[first] + radius * np.cos(theta)
    points[:, second] = saddle[second] + radius * np.sin(theta)
    _rho, grad, _ = density.evaluate(points, 1)
    cosine, sine = np.cos(theta), np.sin(theta)
    radial = cosine * grad[:, first] + sine * grad[:, second]
    if np.any(~np.isfinite(radial)) or np.any(radial >= 0.0):
        raise ValueError("projected density descent is not outward on every chart ray")
    dx = radius * grad[:, axis] / radial
    dtheta = (-sine * grad[:, first] + cosine * grad[:, second]) / radial
    if np.any(~np.isfinite(dx)) or np.any(~np.isfinite(dtheta)):
        raise ValueError("non-finite projected-descent chart derivative")
    return dx, dtheta


def _advance_chart(density: Density, saddle: np.ndarray, axis: int, first: int, second: int,
                   log_radius: float, step: float, x: np.ndarray,
                   theta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    k1x, k1t = _chart_rhs(density, saddle, axis, first, second, log_radius, x, theta)
    k2x, k2t = _chart_rhs(density, saddle, axis, first, second, log_radius + 0.5 * step,
                          x + 0.5 * step * k1x, theta + 0.5 * step * k1t)
    k3x, k3t = _chart_rhs(density, saddle, axis, first, second, log_radius + 0.5 * step,
                          x + 0.5 * step * k2x, theta + 0.5 * step * k2t)
    k4x, k4t = _chart_rhs(density, saddle, axis, first, second, log_radius + step,
                          x + step * k3x, theta + step * k3t)
    next_x = x + step * (k1x + 2.0 * k2x + 2.0 * k3x + k4x) / 6.0
    next_theta = theta + step * (k1t + 2.0 * k2t + 2.0 * k3t + k4t) / 6.0
    return next_x, next_theta


def _chart_vertices(density: Density, saddle: np.ndarray, normal: np.ndarray, axis: int,
                    radius_min: float, radius_max: float, directions: int,
                    radial_nodes: int) -> tuple[np.ndarray, list[list[int]], np.ndarray]:
    first, second = (axis + 1) % 3, (axis + 2) % 3
    if abs(normal[axis]) < 0.5:
        raise ValueError("selected dependent coordinate is poorly conditioned")
    theta = 2.0 * math.pi * np.arange(directions, dtype=np.float64) / directions
    x = saddle[axis] - radius_min * (normal[first] * np.cos(theta) + normal[second] * np.sin(theta)) / normal[axis]
    radii = np.geomspace(radius_min, radius_max, radial_nodes)
    rings_x = [x.copy()]
    log_start, log_stop = math.log(radius_min), math.log(radius_max)
    step = (log_stop - log_start) / (radial_nodes - 1)
    for ring in range(1, radial_nodes):
        x, angle = _advance_chart(density, saddle, axis, first, second,
                                  log_start + (ring - 1) * step, step, x, theta)
        unwrapped = np.unwrap(angle)
        increments = np.diff(np.r_[unwrapped, unwrapped[0] + 2.0 * math.pi])
        if np.any(increments <= 0.0) or abs(float(np.sum(increments)) - 2.0 * math.pi) > 2e-6:
            raise ValueError("projected chart rays folded or changed azimuthal order")
        x = periodic_lagrange(unwrapped, x, theta)
        rings_x.append(x.copy())

    vertices = [saddle.copy()]
    for ring, r in enumerate(radii):
        row = np.empty((directions, 3), dtype=np.float64)
        row[:, axis] = rings_x[ring]
        row[:, first] = saddle[first] + r * np.cos(theta)
        row[:, second] = saddle[second] + r * np.sin(theta)
        vertices.extend(row)
    return np.asarray(vertices), _mesh_triangles(radial_nodes, directions), radii


def _mesh_vertex_normals(vertices: np.ndarray, directions: int, rings: int) -> np.ndarray:
    v = vertices.reshape(-1, 3)
    result = np.zeros_like(v)
    for ring in range(1, rings + 1):
        for i in range(directions):
            idx = 1 + (ring - 1) * directions + i
            if ring == 1:
                dr = v[1 + ring * directions + i] - v[idx]
            elif ring < rings:
                dr = v[1 + ring * directions + i] - v[1 + (ring - 2) * directions + i]
            else:
                dr = v[idx] - v[1 + (ring - 2) * directions + i]
            dt = v[1 + (ring - 1) * directions + (i + 1) % directions] - v[
                1 + (ring - 1) * directions + (i - 1) % directions
            ]
            n = np.cross(dr, dt)
            mag = float(np.linalg.norm(n))
            if mag > 1e-14:
                result[idx] = n / mag
    return result


def _owner_samples(density: Density, starts: np.ndarray, atoms: np.ndarray,
                   max_steps: int = 12000, step_size: float = 0.002) -> tuple[list[int | None], int]:
    points = np.asarray(starts, dtype=np.float64).copy()
    owners: list[int | None] = [None] * len(points)
    active = np.ones(len(points), dtype=bool)
    steps_taken = 0
    for step in range(max_steps):
        steps_taken = step + 1
        indexes = np.flatnonzero(active)
        if len(indexes) == 0:
            break
        d = np.linalg.norm(points[indexes, None, :] - atoms[None, :, :], axis=2)
        near = np.min(d, axis=1) < 0.012
        for local in np.flatnonzero(near):
            owners[int(indexes[local])] = int(np.argmin(d[local]))
            active[int(indexes[local])] = False
        indexes = np.flatnonzero(active)
        if len(indexes) == 0:
            break
        rho, grad, _ = density.evaluate(points[indexes], 1)
        grad_norm = np.linalg.norm(grad, axis=1)
        dead = (grad_norm < 1e-10) | ~np.isfinite(grad_norm) | ~np.isfinite(rho)
        active[indexes[dead]] = False
        indexes = indexes[~dead]
        if len(indexes) == 0:
            break
        direction = grad[~dead] / grad_norm[~dead, None]
        midpoint = points[indexes] + 0.5 * step_size * direction
        _rho_mid, grad_mid, _ = density.evaluate(midpoint, 1)
        norm_mid = np.linalg.norm(grad_mid, axis=1)
        invalid = (norm_mid < 1e-12) | ~np.isfinite(norm_mid)
        active[indexes[invalid]] = False
        good = ~invalid
        points[indexes[good]] += step_size * grad_mid[good] / norm_mid[good, None]
    return owners, steps_taken


def local_chart_patch(density: Density, digest: str, topology: dict, path_record: dict,
                      charges: np.ndarray, xyz: np.ndarray, radius_max: float = 2.0,
                      directions: int = 32, radial_nodes: int = 28,
                      ownership_offset: float = 1e-2) -> dict:
    halves = path_record.get("halves", [])
    endpoints = [int(half["endpoint_atom_index"]) for half in halves if "endpoint_atom_index" in half]
    if len(endpoints) != 2 or endpoints[0] == endpoints[1] or max(endpoints) >= len(xyz):
        raise ValueError("bond path does not identify two distinct nuclear endpoint basins")
    saddle = np.asarray(path_record["saddle_xyz_bohr"], dtype=np.float64)
    cp_rows = topology.get("critical_points_flat14", [])
    bcp_rows = [row for row in cp_rows if len(row) >= 13 and int(round(row[11])) == -1]
    if not bcp_rows:
        raise ValueError("topology has no rank-three BCP Hessian record")
    cp = min(bcp_rows, key=lambda row: float(np.linalg.norm(np.asarray(row[:3]) - saddle)))
    if float(np.linalg.norm(np.asarray(cp[:3]) - saddle)) > 2e-5:
        raise ValueError("bond path saddle does not match a listed BCP")
    _rho, _grad, hess = density.evaluate(saddle.reshape(1, 3), 2)
    hessian = hess.reshape(3, 3)
    hessian = 0.5 * (hessian + hessian.T)
    eigenvalues, eigenvectors = np.linalg.eigh(hessian)
    if not (eigenvalues[0] < 0.0 and eigenvalues[1] < 0.0 and eigenvalues[2] > 0.0):
        raise ValueError(f"BCP Hessian has no (−,−,+) signature: {eigenvalues.tolist()}")
    normal = eigenvectors[:, 2]
    axis = int(np.argmax(np.abs(normal)))
    vertices, triangles, radii = _chart_vertices(
        density, saddle, normal, axis, min(0.025, radius_max / 30.0),
        radius_max, directions, radial_nodes,
    )

    # Evaluate flux through the polygonal patch. This is a sampled mesh
    # residual; it also includes discretization error from the triangulation.
    tri = np.asarray(triangles, dtype=np.int64)
    p0, p1, p2 = vertices[tri[:, 0]], vertices[tri[:, 1]], vertices[tri[:, 2]]
    face_normal = np.cross(p1 - p0, p2 - p0)
    face_norm = np.linalg.norm(face_normal, axis=1)
    valid_face = face_norm > 1e-14
    face_normal[valid_face] /= face_norm[valid_face, None]
    centroids = (p0 + p1 + p2) / 3.0
    _rho_face, grad_face, _ = density.evaluate(centroids[valid_face], 1)
    grad_norm = np.linalg.norm(grad_face, axis=1)
    useful = grad_norm > max(1e-9, float(np.max(grad_norm)) * 1e-9)
    flux = np.abs(np.einsum("ij,ij->i", grad_face[useful], face_normal[valid_face][useful])) / grad_norm[useful]
    if flux.size == 0:
        raise ValueError("mesh has no nonzero-gradient flux samples")

    # Test the two sides of the chart on eight independent azimuths. Surface
    # normals come from the remeshed graph, not from the density gradient.
    vn = _mesh_vertex_normals(vertices, directions, radial_nodes)
    sample_ring = int(np.argmin(np.abs(radii - min(0.75, radius_max * 0.6))))
    ring_indices = 1 + sample_ring * directions + np.arange(0, directions, max(1, directions // 8))[:8]
    starts = []
    for index in ring_indices:
        point = vertices[index]
        n = vn[index]
        if np.linalg.norm(n) <= 1e-14:
            raise ValueError("cannot form a local surface normal at an ownership sample")
        starts.extend([point + ownership_offset * n, point - ownership_offset * n])
    owners, ascent_steps = _owner_samples(density, np.asarray(starts), xyz)
    expected = [endpoints[0], endpoints[1]]
    matched = 0
    for pair in range(len(ring_indices)):
        if owners[2 * pair] == expected[0] and owners[2 * pair + 1] == expected[1]:
            matched += 1
        elif owners[2 * pair] == expected[1] and owners[2 * pair + 1] == expected[0]:
            matched += 1
        else:
            break
    max_flux = float(np.max(flux))
    rms_flux = float(np.sqrt(np.mean(flux * flux)))
    if matched != len(ring_indices):
        raise ValueError(
            f"side ownership mismatch or unresolved sample ({matched}/{len(ring_indices)} pairs matched; "
            f"observed={owners}, expected={expected}, max_flux={float(np.max(flux)):.3g})"
        )
    if max_flux > 5e-2:
        raise ValueError(f"mesh normalized zero-flux residual is too large ({max_flux:.3g})")

    rho, _grad_v, _ = density.evaluate(vertices, 0)
    return {
        "label": f"local BCP chart between atoms {endpoints[0] + 1} and {endpoints[1] + 1} (R={radius_max:g} bohr)",
        "vertices_bohr": vertices.tolist(),
        "triangles": triangles,
        "diagnostics": {
            "construction": "log-radius projected descent with periodic angular remeshing",
            "scope": "bounded local patch; no claim that the remaining IAS is covered",
            "wfx_sha256": digest,
            "density_evaluator_library_sha256": density.library_sha256,
            "bcp_bohr": saddle.tolist(),
            "hessian_eigenvalues_e_bohr5": eigenvalues.tolist(),
            "positive_hessian_normal_unit": normal.tolist(),
            "dependent_coordinate_axis": axis,
            "endpoint_atom_indices_zero_based": endpoints,
            "radius_max_bohr": radius_max,
            "directions": directions,
            "radial_nodes": radial_nodes,
            "vertex_count": len(vertices),
            "triangle_count": len(triangles),
            "density_range_e_bohr3": [float(np.min(rho)), float(np.max(rho))],
            "max_sampled_mesh_abs_normalized_flux": max_flux,
            "rms_sampled_mesh_abs_normalized_flux": rms_flux,
            "flux_samples": int(flux.size),
            "side_ownership_pairs_matched": matched,
            "side_ownership_pairs_tested": int(len(ring_indices)),
            "side_ownership_offset_bohr": ownership_offset,
            "side_ownership_max_ascent_steps": ascent_steps,
            "side_ownership_endpoint_atom_indices_zero_based": expected,
            "topology_status": topology.get("status"),
            "topology_search_flags": topology.get("search_flags", 0),
            "topology_failed_local_tests": topology.get("failed_local_tests", 0),
            "diagnostics_are_sampled": True,
        },
    }


def _topology_from_case(case: dict) -> dict | None:
    analysis = case.get("analysis") or {}
    topology = analysis.get("topology")
    return topology if isinstance(topology, dict) else None


def _clean_topology(topology: dict | None) -> bool:
    return bool(
        topology
        and topology.get("status") == 0
        and topology.get("search_flags", 0) == 0
        and topology.get("failed_local_tests", 0) == 0
    )


def _attractor_count(topology: dict) -> int:
    if isinstance(topology.get("critical_points_flat14"), list):
        return sum(1 for row in topology["critical_points_flat14"] if len(row) >= 13 and int(round(row[11])) == -3)
    points = topology.get("critical_points", [])
    return sum(1 for row in points if row.get("type") == "attractor" or row.get("signature") == -3)


def _bond_paths(topology: dict) -> list[dict]:
    paths = topology.get("bond_paths", [])
    return paths if isinstance(paths, list) else []


def _case_topology(case: dict, topologies: dict[str, list[tuple[Path, dict]]]) -> tuple[dict | None, Path | None, dict | None]:
    digest = (case.get("wfx") or {}).get("sha256")
    records = topologies.get(digest, []) if digest else []
    if records:
        path, record = records[0]
        top = record.get("topology")
        if isinstance(top, dict):
            return top, path, record
    analysis = case.get("analysis") or {}
    return _topology_from_case(case), None, analysis


def _topology_source_name(path: Path | None) -> str:
    return "cached WFX-matched topology sidecar" if path is not None else "case analysis summary"


def _case_result(case: dict, wfx_path: Path | None, topologies: dict[str, list[tuple[Path, dict]]],
                 library: Path, replay_driver: Path, dirac_source: Path,
                 archive_digest: str | None, plane_cases: set[str],
                 chart_cases: set[str], plane_radius: float, plane_rings: int,
                 plane_directions: int, chart_radius: float, chart_directions: int,
                 chart_nodes: int) -> dict:
    case_id = str(case.get("case", "")).zfill(3)
    digest = (case.get("wfx") or {}).get("sha256")
    base = {"status": "missing_input", "detail": "The frozen case has no exported WFX input.", "patches": []}
    if isinstance(digest, str):
        base["wfx_sha256"] = digest
    if wfx_path is None:
        if isinstance(digest, str) and (case.get("wfx") or {}).get("status") == "exported":
            return {
                "status": "pending_chart",
                "detail": "The frozen catalogue has this WFX digest, but the WFX object was not materialized for this run.",
                "wfx_sha256": digest,
                "patches": [],
            }
        return base
    actual_digest = sha256(wfx_path)
    if actual_digest != digest:
        base["detail"] = f"WFX digest mismatch: frozen {digest}, found {actual_digest}."
        return base
    if archive_digest and archive_digest != actual_digest:
        base["detail"] = f"WFX digest does not match the selected topology record ({archive_digest})."
        return base

    topology, topology_path, topology_metadata = _case_topology(case, topologies)
    if topology is None:
        return {
            "status": "pending_chart",
            "detail": "WFX is present, but no matching topology sidecar supplies a checked BCP target.",
            "wfx_sha256": digest,
            "patches": [],
        }
    if not _clean_topology(topology):
        return {
            "status": "pending_chart",
            "detail": (
                "A topology sidecar exists but its search status, flags, or local tests are not clean; "
                "no IAS absence or mesh is inferred."
            ),
            "wfx_sha256": digest,
            "patches": [],
            "topology_status": topology.get("status"),
            "topology_search_flags": topology.get("search_flags", 0),
            "topology_failed_local_tests": topology.get("failed_local_tests", 0),
            "topology_source": _topology_source_name(topology_path),
            "topology_library_sha256": (topology_metadata or {}).get("library_sha256"),
        }
    paths = _bond_paths(topology)
    if not paths:
        count = _attractor_count(topology)
        if count == 1:
            return {
                "status": "no_ias",
                "detail": "Clean WFX topology has one attractor and no distinct pair of electron basins.",
                "wfx_sha256": digest,
                "patches": [],
                "attractor_count": 1,
                "topology_source": _topology_source_name(topology_path),
                "topology_library_sha256": (topology_metadata or {}).get("library_sha256"),
            }
        return {
            "status": "pending_chart",
            "detail": (
                "Clean topology has multiple attractors but no reported BCP bond path; a non-bonded basin "
                "interface is not ruled out and is not labeled absent."
            ),
            "wfx_sha256": digest,
            "patches": [],
            "attractor_count": count,
            "topology_source": _topology_source_name(topology_path),
            "topology_library_sha256": (topology_metadata or {}).get("library_sha256"),
        }

    needs_plane = case_id in plane_cases or "all" in plane_cases
    needs_chart = case_id in chart_cases or "all" in chart_cases
    if not needs_plane and not needs_chart:
        return {
            "status": "pending_chart",
            "detail": "Clean BCP topology is present; no mesh construction was requested for this case.",
            "wfx_sha256": digest,
            "patches": [],
            "topology_source": _topology_source_name(topology_path),
            "topology_library_sha256": (topology_metadata or {}).get("library_sha256"),
        }

    try:
        charges, xyz = wfx_geometry(wfx_path)
        if isinstance((topology_metadata or {}).get("nuclear_charges"), list) and topology_metadata.get("nuclear_charges"):
            if not np.allclose(charges, np.asarray(topology_metadata["nuclear_charges"], dtype=float), atol=1e-9, rtol=0.0):
                raise ValueError("WFX nuclear charges do not match the topology sidecar")
        if isinstance((topology_metadata or {}).get("coordinates_bohr"), list) and topology_metadata.get("coordinates_bohr"):
            if not np.allclose(xyz, np.asarray(topology_metadata["coordinates_bohr"], dtype=float), atol=2e-7, rtol=0.0):
                raise ValueError("WFX nuclear coordinates do not match the topology sidecar")
        case_analysis = case.get("analysis") or {}
        if isinstance(case_analysis.get("coordinates_bohr"), list) and case_analysis["coordinates_bohr"]:
            if not np.allclose(xyz, np.asarray(case_analysis["coordinates_bohr"], dtype=float), atol=2e-7, rtol=0.0):
                raise ValueError("WFX nuclear coordinates do not match the frozen case geometry")
    except (OSError, ValueError) as error:
        return {
            "status": "pending_chart",
            "detail": f"WFX/topology geometry validation failed: {error}",
            "wfx_sha256": digest,
            "patches": [],
        }

    patches = []
    patch_errors = []
    try:
        density_context = Density(library, wfx_path, replay_driver, dirac_source)
    except Exception as error:
        patch_errors.append(f"WFX density reconstruction failed: {error}")
    else:
        with density_context as density:
            if needs_plane:
                plane = reflection_plane_patch(
                    density, digest, charges, xyz, topology,
                    radius=plane_radius, rings=plane_rings, directions=plane_directions,
                )
                if plane is None:
                    patch_errors.append("The equal-charge diatomic reflection-plane WFX checks did not pass.")
                else:
                    if topology_metadata:
                        plane["diagnostics"]["topology_library_sha256"] = topology_metadata.get("library_sha256")
                        if topology_metadata.get("probe_max_abs_delta") is not None:
                            plane["diagnostics"]["source_reconstruction_probe_max_abs_delta"] = topology_metadata[
                                "probe_max_abs_delta"
                            ]
                    patches.append(plane)
            if needs_chart:
                for path_record in paths:
                    try:
                        patch = local_chart_patch(
                            density, digest, topology, path_record, charges, xyz,
                            radius_max=chart_radius, directions=chart_directions,
                            radial_nodes=chart_nodes,
                        )
                        if topology_metadata:
                            patch["diagnostics"]["topology_library_sha256"] = topology_metadata.get("library_sha256")
                            if topology_metadata.get("probe_max_abs_delta") is not None:
                                patch["diagnostics"]["source_reconstruction_probe_max_abs_delta"] = topology_metadata[
                                    "probe_max_abs_delta"
                                ]
                        patches.append(patch)
                    except (ValueError, RuntimeError, FloatingPointError) as error:
                        patch_errors.append(f"Local chart not emitted: {error}")
                        break

    if patches:
        detail = "One or more bounded IAS patches passed the declared WFX and mesh diagnostics; coverage is local and finite."
        if patch_errors:
            detail += " Some eligible surfaces remain pending: " + " ".join(patch_errors)
        return {
            "status": "patch_available" if not patch_errors else "partial",
            "detail": detail,
            "wfx_sha256": digest,
            "patches": patches,
            "topology_source": _topology_source_name(topology_path),
            "topology_library_sha256": (topology_metadata or {}).get("library_sha256"),
        }
    detail = "A clean BCP topology is present, but no bounded IAS patch has been validated for this case."
    if patch_errors:
        detail += " " + " ".join(patch_errors)
    return {
        "status": "pending_chart",
        "detail": detail,
        "wfx_sha256": digest,
        "patches": [],
            "topology_source": _topology_source_name(topology_path),
        "topology_library_sha256": (topology_metadata or {}).get("library_sha256"),
    }


def _parse_ids(values: list[str] | None, default: list[str]) -> set[str]:
    if not values:
        return {str(value).zfill(3) for value in default}
    if any(value.lower() == "all" for value in values):
        return {"all"}
    return {str(value).zfill(3) for value in values}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True, help="frozen DIRAC Zoo cases.json")
    parser.add_argument("--wfx-root", type=Path, help="directory containing hash-named WFX objects or campaign WFXs")
    parser.add_argument("--wfx-archive", type=Path, help="optional dirac-zoo-data.zip containing wfx/<sha256>.wfx")
    parser.add_argument("--topology-root", type=Path, help="cached topology sidecar root (recursively scans topology.json)")
    parser.add_argument("--library", type=Path, required=True, help="libaim containing the public WFX density API")
    default_rfwb = Path(__file__).resolve().parents[2] / "rfwb-dirac-examples"
    parser.add_argument("--replay-driver", type=Path,
                        default=default_rfwb / "tools/research/dirac_examples/replay_wfx.py",
                        help="RFwB replay_wfx.py used for the full 4C DIRAC WFX reconstruction")
    parser.add_argument("--dirac-source", type=Path, default=Path(__file__).resolve().parents[2] / "dirac",
                        help="DIRAC checkout providing utils/dirac_to_expanded_wfx.py")
    parser.add_argument("--output", type=Path, required=True, help="IAS index JSON path (use ignored build/ scratch)")
    parser.add_argument("--plane-case", action="append", help="case ID for WFX-checked diatomic reflection disk; default 001")
    parser.add_argument("--chart-case", action="append", help="case ID for bounded local BCP charts; `all` opts into every clean BCP topology")
    parser.add_argument("--quiet", action="store_true", help="print only the final status counts")
    parser.add_argument("--plane-radius", type=float, default=3.5)
    parser.add_argument("--plane-rings", type=int, default=14)
    parser.add_argument("--plane-directions", type=int, default=48)
    parser.add_argument("--chart-radius", type=float, default=2.0)
    parser.add_argument("--chart-directions", type=int, default=32)
    parser.add_argument("--chart-nodes", type=int, default=28)
    args = parser.parse_args()

    cases_data = json.loads(args.cases.read_text(encoding="utf-8"))
    cases = cases_data.get("cases", [])
    if not isinstance(cases, list):
        parser.error("--cases must contain a top-level cases array")
    if args.plane_radius <= 0.0 or args.plane_rings < 2 or args.plane_directions < 8:
        parser.error("reflection disk dimensions must be positive and bounded")
    if args.chart_radius <= 0.0 or args.chart_directions < 8 or args.chart_nodes < 3:
        parser.error("local chart dimensions must be positive and bounded")
    if not args.library.is_file():
        parser.error(f"libaim does not exist: {args.library}")
    if not args.replay_driver.is_file():
        parser.error(f"RFwB replay helper does not exist: {args.replay_driver}")
    if not args.dirac_source.is_dir():
        parser.error(f"DIRAC source checkout does not exist: {args.dirac_source}")

    plane_cases = _parse_ids(args.plane_case, ["001"])
    chart_cases = _parse_ids(args.chart_case, [])
    topology_map = load_topologies(args.topology_root)
    cache_dir = args.output.resolve().parent / ".ias-wfx-cache"
    archive = zipfile.ZipFile(args.wfx_archive) if args.wfx_archive else None
    rows = []
    try:
        for case in cases:
            case_id = str(case.get("case", "")).zfill(3)
            needs_archive_object = (
                case_id in plane_cases or "all" in plane_cases
                or case_id in chart_cases or "all" in chart_cases
            )
            wfx_path = resolve_wfx(
                case, args.wfx_root, archive if needs_archive_object else None, cache_dir,
            )
            digest = (case.get("wfx") or {}).get("sha256")
            topology_records = topology_map.get(digest, []) if digest else []
            topology_digest = topology_records[0][1].get("wfx_sha256") if topology_records else None
            ias = _case_result(
                case, wfx_path, topology_map, args.library, args.replay_driver,
                args.dirac_source, topology_digest,
                plane_cases, chart_cases,
                args.plane_radius, args.plane_rings, args.plane_directions,
                args.chart_radius, args.chart_directions, args.chart_nodes,
            )
            rows.append({"case": str(case.get("case", "")).zfill(3), "ias": ias})
            if not args.quiet:
                print(f"{case.get('case')} {ias['status']}: {ias['detail']}", flush=True)
    finally:
        if archive is not None:
            archive.close()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps({"cases": rows}, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                         encoding="utf-8")
    temporary.replace(args.output)
    counts: dict[str, int] = {}
    for row in rows:
        status = row["ias"]["status"]
        counts[status] = counts.get(status, 0) + 1
    print(json.dumps({"cases": len(rows), "status_counts": counts, "output": str(args.output)}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
