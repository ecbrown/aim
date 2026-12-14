#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Sample reproducible analytic density planes from archived DIRAC Zoo WFX files.

This is a data adapter for the optional Zoo 3D viewer.  Values are evaluated
directly from the WFX primitive-spinor expansion; the plane grid is not an AIM
integration grid and values are not interpolated from another calculation.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import platform
import re
import sys
import tempfile
from pathlib import Path
from typing import Any
from zipfile import ZipFile


DEFAULT_CATALOGUE = Path("site/data/zoo/dirac/cases.json")
DEFAULT_ARCHIVE = Path("upload/zoo/dirac/dirac-zoo-data.zip")
DEFAULT_WFX_PARSER = Path("../dirac/utils/dirac_to_expanded_wfx.py")
FIELD_UNIT = "electron bohr^-3"
DENSITY_SELECTOR = "psi_dag_psi"
MAX_GRID_POINTS_PER_SIDE = 257
WFX_PREFIX_LIMIT = 32 * 1024 * 1024


class UnsupportedDensity(ValueError):
    """The archived WFX does not identify one safe, reproducible density."""


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_parser(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"WFX parser not found: {path}")
    name = "aim_dirac_zoo_expanded_wfx_parser"
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load WFX parser from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    for attr in ("parse_expanded_wfx_relativistic", "evaluate_wfx_relativistic_fields"):
        if not callable(getattr(module, attr, None)):
            raise ImportError(f"WFX parser lacks {attr}(): {path}")
    extend_wfx_h_shell_type_map(module)
    return module


def extend_wfx_h_shell_type_map(parser, max_type: int = 84) -> None:
    """Add WFX-standard H-and-higher Cartesian type codes to the reader map.

    The official WFX specification lists types 36–56 for H functions and
    specifies the order for H and higher as IX=0..L, IY=0..L-IX,
    IZ=L-IX-IY. This is the published WFX convention, not an extrapolation
    from DIRAC AO ordering: https://www.aim.tkgristmill.com/wfxformat.html
    (Primitive Types section).
    """
    mapping = dict(parser.WFX_TYPE_TO_LMN)
    if type(max_type) is not int or max_type < 1 or max_type > 2000:
        raise ValueError("WFX primitive type exceeds the bounded H-and-higher mapping range")
    generated = {}
    type_id = 36
    shell_l = 5
    while type_id <= max_type:
        shell_start = type_id
        for lx in range(shell_l + 1):
            for ly in range(shell_l - lx + 1):
                lz = shell_l - lx - ly
                generated[type_id] = (lx, ly, lz)
                type_id += 1
        if shell_l == 5 and type_id != 57:
            raise AssertionError("H-shell WFX type count does not match the published type range")
        if shell_start >= max_type:
            break
        shell_l += 1
    mapping.update(generated)
    parser.WFX_TYPE_TO_LMN = mapping


def field_semantics(hamiltonian: str, small_component_primitive_count: int) -> dict[str, str]:
    """Describe the actual represented scalar according to the WFX Hamiltonian."""
    ham = hamiltonian.strip().upper()
    if ham.startswith("4C-"):
        if small_component_primitive_count > 0:
            return {
                "field": f"{ham} four-component density J_e^0 = ψ†ψ = ρ_L + ρ_S",
                "field_class": "four_component_dirac_density",
                "field_source": "archived large- and small-component spinor primitive coefficients",
                "field_scope": "four-component spinor density evaluated from the stored WFX expansion",
                "picture_change_plane_reconstruction": "not_applicable_to_stored_four_component_spinors",
            }
        return {
            "field": f"{ham} stored large-component density ρ_L (WFX has no small-component primitive expansion)",
            "field_class": "large_component_density_only",
            "field_source": "archived large-component spinor primitive coefficients; small component unavailable",
            "field_scope": "large-component density only; no four-component J_e^0 claim",
            "picture_change_plane_reconstruction": "not_applicable_to_stored_large_component_only_data",
        }
    if ham == "SF-DYALL":
        if small_component_primitive_count > 0:
            return {
                "field": "SF-DYALL spin-free represented density from stored RKB large + small components (not 4C-DC/SOC J_e^0)",
                "field_class": "spin_free_dyall_rkb_represented_density",
                "field_source": "stored spin-free Dyall coefficients in DIRAC's default four-component restricted kinetic balance representation",
                "field_scope": "spin-free Dyall represented density from L+S; no equivalence to the 4C-DC spinor density or spin-orbit density is claimed",
                "picture_change_plane_reconstruction": "not_applicable_to_stored_SF-DYALL_RKB_components",
            }
        return {
            "field": "SF-DYALL spin-free large-component represented density (WFX small-component expansion absent)",
            "field_class": "spin_free_dyall_large_component_only",
            "field_source": "stored spin-free Dyall large-component coefficients; small-component expansion unavailable",
            "field_scope": "spin-free Dyall large-component density only; not 4C-DC/SOC J_e^0",
            "picture_change_plane_reconstruction": "not_performed",
        }
    if ham in {"2C-X2C", "SF-X2C"}:
        scheme = "spin-free X2C decoupled/effective-space" if ham == "SF-X2C" else "X2C decoupled/effective-space"
        return {
            "field": f"{ham} {scheme} represented density (stored WFX coefficients; no picture-change plane reconstruction)",
            "field_class": "reduced_space_represented_density",
            "field_source": f"stored {ham} WFX primitive coefficients evaluated in the decoupled effective representation",
            "field_scope": "decoupled/effective-space represented density; no four-component picture-change plane reconstruction is applied",
            "picture_change_plane_reconstruction": "not_performed; sparse X2C picture-change probes are not interpolated into planes",
        }
    return {
        "field": f"{ham or 'WFX'} represented density (stored coefficients; physical field interpretation limited to the WFX representation)",
        "field_class": "wfx_represented_density_unclassified_hamiltonian",
        "field_source": "stored WFX primitive coefficients; Hamiltonian-specific field interpretation not classified",
        "field_scope": "represented WFX scalar only; no four-component identity or slope is claimed",
        "picture_change_plane_reconstruction": "not_performed",
    }


def topology_field_comparison(
    case: dict[str, Any], field_info: dict[str, str], wfx_sha256: str, scene_root: Path
) -> dict[str, Any]:
    """Compare the plane label with any same-WFX topology field description."""
    scene_path = scene_root / f"{case['case']}.json"
    record = None
    source = None
    if scene_path.is_file():
        scene = json.loads(scene_path.read_text(encoding="utf-8"))
        topology_only = scene.get("topology_only") or {}
        if topology_only.get("density_field"):
            record = topology_only
            source = "scene_sidecar.topology_only"
    if record is None and (case.get("analysis") or {}).get("density"):
        record = {
            "density_field": case["analysis"]["density"],
            "wfx_sha256": wfx_sha256,
        }
        source = "catalogue.analysis"
    if record is None:
        return {
            "status": "topology_field_not_recorded",
            "detail": "No topology density-field label is available for this case.",
        }
    topology_sha = record.get("wfx_sha256")
    if topology_sha and topology_sha != wfx_sha256:
        return {
            "status": "wfx_hash_mismatch",
            "source": source,
            "density_field": record.get("density_field"),
            "topology_wfx_sha256": topology_sha,
            "sampled_wfx_sha256": wfx_sha256,
            "detail": "The topology field label is tied to a different WFX digest.",
        }
    label = str(record.get("density_field", ""))
    normalized = label.casefold().replace("ρ", "rho").replace("ψ", "psi")
    compact = re.sub(r"[^a-z0-9]", "", normalized)
    field_class = field_info.get("field_class")
    if field_class == "four_component_dirac_density":
        status = "compatible_component_sum" if "rhol" in compact and "rhos" in compact else "topology_label_mismatch"
        detail = "Topology metadata records the same large-plus-small density." if status == "compatible_component_sum" else "Topology metadata does not name the sampled four-component large-plus-small density."
    elif field_class == "spin_free_dyall_rkb_represented_density":
        status = "component_sum_matches_spin_free_scope_unspecified" if "rhol" in compact and "rhos" in compact else "topology_label_mismatch"
        detail = "Topology metadata records L+S but does not disclose the SF-DYALL spin-free Hamiltonian scope." if status == "component_sum_matches_spin_free_scope_unspecified" else "Topology metadata does not name the stored SF-DYALL L+S represented density."
    elif field_class == "reduced_space_represented_density":
        status = "compatible_generic_two_component_label" if "2component" in compact or "twocomponent" in compact else "topology_label_mismatch"
        detail = "Topology metadata uses a generic two-component WFX density label; the plane record adds X2C effective-space and no-picture-change scope." if status == "compatible_generic_two_component_label" else "Topology metadata does not identify the sampled reduced-space density."
    else:
        status = "topology_label_scope_unresolved"
        detail = "Topology and sampled field labels require a separate Hamiltonian-specific review."
    return {
        "status": status,
        "source": source,
        "density_field": label,
        "topology_wfx_sha256": topology_sha,
        "detail": detail,
    }


def state_selection_metadata(density_source: str, wfx_data: dict[str, Any], wfx_bytes: bytes) -> dict[str, Any]:
    if density_source == "occupied_kramers_spinors":
        return {
            "selection": "occupied Kramers quaternion spinors weighted by archived WFX occupations; no state-specific spinor 1-RDM blocks were present",
            "state_ensemble": [],
            "rdm_kind": None,
        }
    records = ensemble_records(wfx_bytes) or []
    return {
        "selection": "CI_UNRELAXED spinor 1-RDMs combined using the explicitly recorded normalized State Ensemble Metadata weights; root IDs were matched in order; no implicit SCF or root fallback",
        "state_ensemble": [{"state_id": int(state), "weight": float(weight)} for state, weight in records],
        "rdm_kind": "CI_UNRELAXED",
        "ignored_rdm_kinds": sorted({str(block["kind"]) for block in wfx_data.get("krdm_blocks", []) if block.get("kind") != "CI_UNRELAXED"}),
    }


def ensemble_records(wfx_bytes: bytes) -> list[tuple[int, float]] | None:
    """Read state IDs and weights without relying on the parser's zipped list."""
    match = re.search(
        rb"<State Ensemble Metadata>\s*(.*?)\s*</State Ensemble Metadata>",
        wfx_bytes,
        flags=re.DOTALL,
    )
    if match is None:
        return None
    lines = [line.split() for line in match.group(1).decode("ascii").splitlines() if line.split()]
    if not lines:
        raise UnsupportedDensity("empty State Ensemble Metadata block")
    try:
        count = int(lines[0][0])
        if len(lines) != count + 1:
            raise UnsupportedDensity("State Ensemble Metadata row count is inconsistent")
        records = [(int(row[0]), float(row[3].replace("D", "E"))) for row in lines[1:]]
    except (IndexError, ValueError) as exc:
        raise UnsupportedDensity("malformed State Ensemble Metadata block") from exc
    if any(not math.isfinite(weight) for _, weight in records):
        raise UnsupportedDensity("non-finite correlated-state ensemble weight")
    return records


def validate_density_choice(wfx_data: dict[str, Any], wfx_bytes: bytes) -> str:
    """Reject cases where the parser would otherwise silently fall back to SCF."""
    krdm_blocks = wfx_data.get("krdm_blocks") or []
    if not krdm_blocks:
        if not (wfx_data.get("kp_occs") is not None and wfx_data.get("q_l") is not None):
            raise UnsupportedDensity("WFX has no occupied Kramers spinor expansion")
        if not any(float(occ) > 1.0e-14 for occ in wfx_data["kp_occs"]):
            raise UnsupportedDensity("WFX has no positively occupied Kramers spinors")
        return "occupied_kramers_spinors"

    unrelaxed = [block for block in krdm_blocks if block.get("kind") == "CI_UNRELAXED"]
    if not unrelaxed:
        raise UnsupportedDensity(
            "state-specific spinor 1-RDM blocks exist without CI_UNRELAXED densities; refusing orbital-occupation fallback"
        )
    if wfx_data.get("sp_basis_l") is None:
        raise UnsupportedDensity(
            "correlated spinor 1-RDM exists without the explicit spinor basis needed to evaluate it"
        )

    records = ensemble_records(wfx_bytes)
    if records is None:
        raise UnsupportedDensity(
            "correlated spinor 1-RDM exists without explicit ensemble metadata; refusing root fallback"
        )
    state_ids = [int(block["state"]) for block in unrelaxed]
    record_ids = [state for state, _ in records]
    weights = [weight for _, weight in records]
    parsed_weights = list(map(float, wfx_data.get("state_weights", [])))
    if record_ids != state_ids:
        raise UnsupportedDensity(
            "correlated root IDs do not match the ensemble-weighted CI_UNRELAXED blocks in order"
        )
    if len(parsed_weights) != len(weights) or any(
        abs(a - b) > 1.0e-12 for a, b in zip(parsed_weights, weights)
    ):
        raise UnsupportedDensity("parser and source WFX disagree on correlated-state weights")
    if any(weight < 0.0 for weight in weights) or abs(sum(weights) - 1.0) > 1.0e-8:
        raise UnsupportedDensity("correlated-state ensemble weights are not a normalized nonnegative ensemble")
    return "weighted_ci_unrelaxed_spinor_1rdms"


def canonical_direction(vector):
    """Normalize and choose a deterministic sign from the first nonzero entry."""
    import numpy as np

    result = np.asarray(vector, dtype=np.float64)
    norm = float(np.linalg.norm(result))
    if not math.isfinite(norm) or norm <= 1.0e-14:
        raise ValueError("cannot form an axis from coincident nuclear coordinates")
    result = result / norm
    for component in result:
        if abs(float(component)) > 1.0e-12:
            if component < 0.0:
                result = -result
            break
    return result


def plane_frame(nuc_coords):
    """Return a deterministic right-handed frame derived from WFX nuclei."""
    import numpy as np

    coords = np.asarray(nuc_coords, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[1] != 3 or coords.shape[0] < 1:
        raise ValueError("WFX nuclear coordinates must have shape (nucleus_count, 3)")
    if not np.all(np.isfinite(coords)):
        raise ValueError("WFX contains non-finite nuclear coordinates")
    center = np.mean(coords, axis=0)

    best_distance2 = -1.0
    best_pair = None
    for i in range(coords.shape[0]):
        for j in range(i + 1, coords.shape[0]):
            displacement = coords[j] - coords[i]
            distance2 = float(np.dot(displacement, displacement))
            if distance2 > best_distance2:
                best_distance2 = distance2
                best_pair = displacement
    if best_pair is None or best_distance2 <= 1.0e-28:
        e1 = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    else:
        e1 = canonical_direction(best_pair)

    centered = coords - center
    residuals = centered - np.outer(centered @ e1, e1)
    residual_norms = np.linalg.norm(residuals, axis=1)
    if residual_norms.size and float(np.max(residual_norms)) > 1.0e-12:
        e2 = canonical_direction(residuals[int(np.argmax(residual_norms))])
    else:
        # Linear and one-center geometries have no preferred transverse axis.
        lab_axes = np.eye(3, dtype=np.float64)
        fallback = lab_axes[int(np.argmin(np.abs(lab_axes @ e1)))]
        e2 = canonical_direction(fallback - float(np.dot(fallback, e1)) * e1)
    e3 = np.cross(e1, e2)
    e3 = e3 / np.linalg.norm(e3)
    return center, (e1, e2, e3)


def sample_one_plane(parser, wfx_data, center, axis_u, axis_v, half_range, grid, chunk_points):
    import numpy as np

    us = np.linspace(-half_range, half_range, grid, dtype=np.float64)
    vs = np.linspace(-half_range, half_range, grid, dtype=np.float64)
    nu = int(us.size)
    nv = int(vs.size)
    sample_count = nu * nv
    values = np.empty(sample_count, dtype=np.float64)

    # Flattening is C/row-major: v is the row index and u the column index.
    for first in range(0, sample_count, chunk_points):
        stop = min(first + chunk_points, sample_count)
        flat_indices = np.arange(first, stop, dtype=np.int64)
        v_indices = flat_indices // nu
        u_indices = flat_indices % nu
        points = (
            center[None, :]
            + us[u_indices, None] * axis_u[None, :]
            + vs[v_indices, None] * axis_v[None, :]
        )
        fields = parser.evaluate_wfx_relativistic_fields(wfx_data, points)
        if DENSITY_SELECTOR not in fields:
            raise UnsupportedDensity(f"WFX evaluator did not return {DENSITY_SELECTOR}")
        chunk = np.asarray(fields[DENSITY_SELECTOR], dtype=np.float64).reshape(-1)
        if chunk.size != stop - first:
            raise ValueError("WFX evaluator returned a density vector with the wrong length")
        values[first:stop] = chunk

    if not np.all(np.isfinite(values)):
        raise ValueError("analytic density samples include non-finite values")
    if np.any(values < 0.0):
        minimum = float(np.min(values))
        raise ValueError(f"analytic J_e^0 samples include a negative value ({minimum:.6g})")
    return values.tolist()


def build_planes(parser, wfx_data, grid, margin, minimum_half_range, chunk_points, field_name):
    import numpy as np

    recorded_centers = np.asarray(wfx_data["nuc_coords"], dtype=np.float64)
    center, axes = plane_frame(recorded_centers)
    max_recorded_center_radius = float(np.max(np.linalg.norm(recorded_centers - center, axis=1)))
    half_range = max(float(minimum_half_range), max_recorded_center_radius + float(margin))
    axis_pairs = (
        ("u1-u2", axes[0], axes[1]),
        ("u1-u3", axes[0], axes[2]),
        ("u2-u3", axes[1], axes[2]),
    )
    planes = []
    for label, axis_u, axis_v in axis_pairs:
        planes.append({
            "label": label,
            "center_bohr": [float(x) for x in center],
            "axes": [[float(x) for x in axis_u], [float(x) for x in axis_v]],
            "u_range_bohr": [-half_range, half_range],
            "v_range_bohr": [-half_range, half_range],
            "shape": [grid, grid],
            "values": sample_one_plane(
                parser, wfx_data, center, axis_u, axis_v, half_range, grid, chunk_points
            ),
            "field": field_name,
            "unit": FIELD_UNIT,
            "density_selector": DENSITY_SELECTOR,
            "wfx_sha256": None,
        })
    return planes, center, half_range, max_recorded_center_radius


def unavailable_case(case: dict[str, Any], status: str, detail: str) -> dict[str, Any]:
    return {
        "case": case["case"],
        "planes": [],
        "planes_status": {"status": status, "detail": detail},
    }


def sample_catalogue(
    catalogue_path: Path,
    archive_path: Path,
    parser_path: Path,
    case_ids: set[str] | None,
    grid: int,
    margin: float,
    minimum_half_range: float,
    chunk_points: int,
    max_wfx_bytes: int,
    temp_dir: Path | None,
) -> dict[str, Any]:
    import numpy as np

    if grid < 3 or grid > MAX_GRID_POINTS_PER_SIDE:
        raise ValueError(f"--grid must be between 3 and {MAX_GRID_POINTS_PER_SIDE}")
    if not math.isfinite(margin) or margin < 0.0:
        raise ValueError("--margin must be finite and nonnegative")
    if not math.isfinite(minimum_half_range) or minimum_half_range <= 0.0:
        raise ValueError("--minimum-half-range must be finite and positive")
    if chunk_points < 1:
        raise ValueError("--chunk-points must be positive")
    if max_wfx_bytes < 1:
        raise ValueError("--max-wfx-bytes must be positive")

    catalogue_bytes = catalogue_path.read_bytes()
    catalogue = json.loads(catalogue_bytes)
    cases = catalogue.get("cases")
    if not isinstance(cases, list):
        raise ValueError("catalogue has no cases array")
    case_keys = [str(case.get("case")) for case in cases]
    if len(set(case_keys)) != len(case_keys):
        raise ValueError("catalogue contains duplicate case IDs")
    if case_ids is not None:
        unknown = case_ids - set(case_keys)
        if unknown:
            raise ValueError("unknown case ID(s): " + ", ".join(sorted(unknown)))
        cases = [case for case in cases if str(case["case"]) in case_ids]

    if not archive_path.is_file():
        raise FileNotFoundError(f"DIRAC Zoo archive not found: {archive_path}")
    archive_sha256 = sha256_file(archive_path)
    parser_sha256 = sha256_file(parser_path)
    parser = load_parser(parser_path)
    sampler_sha256 = sha256_file(Path(__file__).resolve())

    result_cases: list[dict[str, Any]] = []
    with ZipFile(archive_path) as archive:
        archive_names = set(archive.namelist())
        for case in cases:
            wfx_info = case.get("wfx") or {}
            if wfx_info.get("status") != "exported":
                result_cases.append(unavailable_case(
                    case,
                    "no_wavefunction",
                    "No archived WFX is recorded for this case; no density values were created.",
                ))
                continue

            member = wfx_info.get("archive_member")
            if not isinstance(member, str) or member not in archive_names:
                result_cases.append(unavailable_case(
                    case,
                    "missing_archive_member",
                    "The catalogue WFX member is absent from the supplied frozen archive.",
                ))
                continue
            info = archive.getinfo(member)
            if info.file_size > max_wfx_bytes:
                result_cases.append(unavailable_case(
                    case,
                    "size_limit",
                    f"Archived WFX is {info.file_size} bytes, above --max-wfx-bytes={max_wfx_bytes}.",
                ))
                continue

            wfx_bytes = archive.read(member)
            actual_sha256 = sha256_bytes(wfx_bytes)
            expected_sha256 = wfx_info.get("sha256")
            if not expected_sha256 or actual_sha256 != expected_sha256:
                result_cases.append(unavailable_case(
                    case,
                    "wfx_hash_mismatch",
                    "The archived WFX digest does not match the catalogue; no density values were created.",
                ))
                continue

            try:
                with tempfile.NamedTemporaryFile(
                    mode="wb", suffix=".wfx", dir=str(temp_dir) if temp_dir else None, delete=True
                ) as temporary:
                    temporary.write(wfx_bytes)
                    temporary.flush()
                    wfx_data = parser.parse_expanded_wfx_relativistic(temporary.name)
                primitive_types = [wfx_data["prim_l"][1], wfx_data["prim_s"][1]]
                largest_type = max((int(value) for array in primitive_types for value in array), default=35)
                extend_wfx_h_shell_type_map(parser, largest_type)
                density_source = validate_density_choice(wfx_data, wfx_bytes)
                field_info = field_semantics(
                    str(wfx_data["hamiltonian"]), int(wfx_data.get("n_prim_s", 0))
                )
                state_selection = state_selection_metadata(density_source, wfx_data, wfx_bytes)
                topology_comparison = topology_field_comparison(
                    case, field_info, actual_sha256, catalogue_path.parent / "scenes"
                )
                planes, center, half_range, recorded_center_radius = build_planes(
                    parser, wfx_data, grid, margin, minimum_half_range, chunk_points,
                    field_info["field"],
                )
                for plane in planes:
                    plane["wfx_sha256"] = actual_sha256
                    plane["unit"] = FIELD_UNIT
                    plane["density_selector"] = DENSITY_SELECTOR
                selector_detail = (
                    f"Direct evaluation using WFX evaluator key {DENSITY_SELECTOR}; "
                    f"{field_info['field_scope']}. Values are scalar samples; this plane record contains no slope or derivative samples."
                )
                result_cases.append({
                    "case": case["case"],
                    "planes_status": {"status": "available", "detail": selector_detail},
                    "planes": planes,
                    "sample_provenance": {
                        "archive_member": member,
                        "archive_sha256": archive_sha256,
                        "catalogue_sha256": sha256_bytes(catalogue_bytes),
                        "wfx_sha256": actual_sha256,
                        "wfx_bytes": len(wfx_bytes),
                        "density_selector": DENSITY_SELECTOR,
                        "density_source": density_source,
                        **field_info,
                        "unit": FIELD_UNIT,
                        "hamiltonian": str(wfx_data["hamiltonian"]),
                        "small_component_primitive_count": int(wfx_data.get("n_prim_s", 0)),
                        "maximum_wfx_primitive_type": largest_type,
                        "state_density_selection": state_selection,
                        "topology_field_comparison": topology_comparison,
                        "x2c_picture_change_probe_block_present": wfx_data.get("x2c_pc_block") is not None,
                        "grid_shape_nv_nu": [grid, grid],
                        "grid_layout": "row-major; values[j*nu+i] is v[j], u[i]",
                        "grid_method": "uniform inclusive linspace in bohr; direct analytic WFX evaluation; no interpolation",
                        "frame_method": "farthest recorded WFX center pair for u1; largest off-axis recorded-center displacement for u2; lab-axis fallback when collinear; u3 = u1 cross u2",
                        "frame_center_scope": "arithmetic centroid of all entries in the WFX Nuclear Cartesian Coordinates block; records may include ghost or embedding centers",
                        "recorded_center_centroid_bohr": [float(x) for x in center],
                        "max_recorded_center_radius_bohr": recorded_center_radius,
                        "half_range_bohr": half_range,
                        "margin_bohr": margin,
                        "chunk_points": chunk_points,
                        "sampler_sha256": sampler_sha256,
                        "wfx_parser_path": str(parser_path.resolve()),
                        "wfx_parser_sha256": parser_sha256,
                        "python_version": platform.python_version(),
                        "numpy_version": np.__version__,
                    },
                })
            except UnsupportedDensity as exc:
                result_cases.append(unavailable_case(case, "unsupported_density", str(exc)))
            except Exception as exc:
                result_cases.append(unavailable_case(
                    case, "sampling_failed", f"{type(exc).__name__}: {str(exc)[:500]}"
                ))
    return {
        "schema": "aim.dirac-zoo.density-planes.v1",
        "catalogue_sha256": sha256_bytes(catalogue_bytes),
        "archive_sha256": archive_sha256,
        "sampler_sha256": sampler_sha256,
        "density_selector": DENSITY_SELECTOR,
        "field_semantics_policy": "per case, determined from the archived Relativistic Hamiltonian and small-component WFX data",
        "sampled_values_scope": "scalar density values only; no gradient, slope, zero-flux, or plane-symmetry property is implied by an in-plane sample",
        "unit": FIELD_UNIT,
        "grid": {
            "shape_nv_nu": [grid, grid],
            "maximum_points_per_side": MAX_GRID_POINTS_PER_SIDE,
            "chunk_points": chunk_points,
            "layout": "row-major; values[j*nu+i] is v[j], u[i]",
        },
        "cases": result_cases,
    }


def read_wfx_field_header(archive: ZipFile, member: str) -> dict[str, Any]:
    """Read only the WFX Hamiltonian and small-component count, not coefficients."""
    prefix = bytearray()
    required = (b"</Relativistic Hamiltonian>", b"</Small Component Primitive Count>")
    with archive.open(member) as source:
        while len(prefix) < WFX_PREFIX_LIMIT:
            block = source.read(min(1024 * 1024, WFX_PREFIX_LIMIT - len(prefix)))
            if not block:
                break
            prefix.extend(block)
            if all(tag in prefix for tag in required):
                break
    ham_match = re.search(
        rb"<Relativistic Hamiltonian>\s*(.*?)\s*</Relativistic Hamiltonian>", prefix, re.DOTALL
    )
    small_match = re.search(
        rb"<Small Component Primitive Count>\s*(\d+)\s*</Small Component Primitive Count>",
        prefix,
        re.DOTALL,
    )
    if ham_match is None or small_match is None:
        raise ValueError(f"could not read field-semantics tags from {member} within {WFX_PREFIX_LIMIT} bytes")
    try:
        hamiltonian = ham_match.group(1).decode("ascii").split()[0]
        small_count = int(small_match.group(1))
    except (UnicodeDecodeError, IndexError, ValueError) as exc:
        raise ValueError(f"malformed WFX field-semantics tags in {member}") from exc
    return {"hamiltonian": hamiltonian, "small_component_primitive_count": small_count}


def plane_values_sha256(case_row: dict[str, Any]) -> str:
    values = [plane.get("values") for plane in case_row.get("planes", [])]
    serialized = json.dumps(values, allow_nan=False, separators=(",", ":")).encode("ascii")
    return sha256_bytes(serialized)


def reclassify_sample_row(
    row: dict[str, Any],
    case: dict[str, Any],
    archive: ZipFile,
    archive_names: set[str],
    scene_root: Path,
    sampler_sha: str,
) -> None:
    """Refresh field and frame provenance from the exact catalogue WFX."""
    planes = row.get("planes") or []
    if not planes:
        return
    case_id = str(row["case"])
    wfx = case.get("wfx") or {}
    member = wfx.get("archive_member")
    expected_sha = wfx.get("sha256")
    provenance = row.get("sample_provenance") or {}
    recorded_sha = provenance.get("wfx_sha256")
    if not expected_sha or recorded_sha != expected_sha or any(
        plane.get("wfx_sha256") != expected_sha for plane in planes
    ):
        raise ValueError(f"{case_id}: plane values are not tied to the catalogue WFX SHA-256")
    if not isinstance(member, str) or member not in archive_names:
        raise ValueError(f"{case_id}: archived WFX member is missing")
    header = read_wfx_field_header(archive, member)
    recorded_ham = provenance.get("hamiltonian")
    if recorded_ham and recorded_ham.upper() != header["hamiltonian"].upper():
        raise ValueError(f"{case_id}: stored Hamiltonian provenance disagrees with the WFX header")
    field_info = field_semantics(header["hamiltonian"], header["small_component_primitive_count"])
    topology_comparison = topology_field_comparison(case, field_info, expected_sha, scene_root)
    previous_fields = sorted({str(plane.get("field", "")) for plane in planes})
    for plane in planes:
        plane["field"] = field_info["field"]
        plane["unit"] = FIELD_UNIT
        plane["density_selector"] = DENSITY_SELECTOR
    source = provenance.get("density_source")
    if source == "occupied_kramers_spinors":
        selection = {
            "selection": "occupied Kramers quaternion spinors weighted by archived WFX occupations; no state-specific spinor 1-RDM blocks were present",
            "state_ensemble": [],
            "rdm_kind": None,
        }
    elif source == "weighted_ci_unrelaxed_spinor_1rdms":
        selection = provenance.get("state_density_selection") or {
            "selection": "CI_UNRELAXED spinor 1-RDMs combined with the explicit normalized WFX State Ensemble Metadata; no implicit root fallback",
            "state_ensemble": [],
            "rdm_kind": "CI_UNRELAXED",
        }
    else:
        raise ValueError(f"{case_id}: missing or unsupported density-source provenance")
    provenance.update({
        "hamiltonian": header["hamiltonian"],
        "small_component_primitive_count": header["small_component_primitive_count"],
        **field_info,
        "unit": FIELD_UNIT,
        "state_density_selection": selection,
        "topology_field_comparison": topology_comparison,
        "field_semantics_source": "archived WFX Relativistic Hamiltonian and Small Component Primitive Count tags",
        "field_reclassified_from": previous_fields,
        "field_reclassified_without_resampling": True,
        "field_reclassifier_sha256": sampler_sha,
        "slope_or_derivative_values_recorded": False,
        "frame_method": "farthest recorded WFX center pair for u1; largest off-axis recorded-center displacement for u2; lab-axis fallback when collinear; u3 = u1 cross u2",
        "frame_center_scope": "arithmetic centroid of all entries in the WFX Nuclear Cartesian Coordinates block; records may include ghost or embedding centers",
    })
    if "nuclear_center_bohr" in provenance:
        provenance["recorded_center_centroid_bohr"] = provenance.pop("nuclear_center_bohr")
    if "max_nuclear_radius_bohr" in provenance:
        provenance["max_recorded_center_radius_bohr"] = provenance.pop("max_nuclear_radius_bohr")
    row["sample_provenance"] = provenance
    row["planes_status"] = {
        "status": "available",
        "detail": (
            f"Direct WFX evaluation using key {DENSITY_SELECTOR}; {field_info['field_scope']}. "
            "Values are scalar samples only; no slope or derivative samples are included."
        ),
    }


def reclassify_existing_batch(
    input_path: Path,
    catalogue_path: Path,
    archive_path: Path,
    supplemental_path: Path | None = None,
) -> dict[str, Any]:
    """Update labels from archived WFX tags without recalculating plane values.

    A supplemental one-case sample may replace an unavailable row, for example
    after adding a source-backed primitive type. Existing numeric arrays are
    checked byte-for-byte through their canonical JSON representation.
    """
    batch = json.loads(input_path.read_text(encoding="utf-8"))
    catalogue_bytes = catalogue_path.read_bytes()
    catalogue = json.loads(catalogue_bytes)
    catalogue_sha = sha256_bytes(catalogue_bytes)
    archive_sha = sha256_file(archive_path)
    if batch.get("schema") != "aim.dirac-zoo.density-planes.v1":
        raise ValueError("unsupported density-plane batch schema")
    if batch.get("catalogue_sha256") != catalogue_sha:
        raise ValueError("density batch catalogue hash does not match the current catalogue")
    if batch.get("archive_sha256") != archive_sha:
        raise ValueError("density batch archive hash does not match the supplied frozen archive")

    catalogue_cases = {str(row["case"]): row for row in catalogue.get("cases", [])}
    result_rows = batch.get("cases")
    if not isinstance(result_rows, list):
        raise ValueError("density-plane batch has no cases array")
    row_by_id = {str(row["case"]): row for row in result_rows}
    if len(row_by_id) != len(result_rows):
        raise ValueError("density-plane batch contains duplicate case IDs")
    original_value_hashes = {
        case_id: plane_values_sha256(row)
        for case_id, row in row_by_id.items()
        if row.get("planes")
    }
    reclassified = 0
    supplemental_ids: list[str] = []
    sampler_sha = sha256_file(Path(__file__).resolve())
    scene_root = catalogue_path.parent / "scenes"

    with ZipFile(archive_path) as archive:
        archive_names = set(archive.namelist())
        for case_id, row in row_by_id.items():
            planes = row.get("planes") or []
            if not planes:
                continue
            case = catalogue_cases.get(case_id)
            if case is None:
                raise ValueError(f"batch contains case {case_id} outside the catalogue")
            reclassify_sample_row(row, case, archive, archive_names, scene_root, sampler_sha)
            if plane_values_sha256(row) != original_value_hashes[case_id]:
                raise AssertionError(f"{case_id}: relabeling changed sampled density values")
            reclassified += 1

        if supplemental_path is not None:
            supplemental = json.loads(supplemental_path.read_text(encoding="utf-8"))
            if (supplemental.get("schema") != batch.get("schema")
                    or supplemental.get("catalogue_sha256") != catalogue_sha
                    or supplemental.get("archive_sha256") != archive_sha):
                raise ValueError("supplemental sample does not match the same catalogue/archive")
            for fresh in supplemental.get("cases", []):
                case_id = str(fresh["case"])
                if case_id not in catalogue_cases:
                    raise ValueError(f"supplemental sample names unknown case {case_id}")
                if not fresh.get("planes"):
                    continue
                old = row_by_id.get(case_id)
                wfx = catalogue_cases[case_id].get("wfx") or {}
                expected_sha = wfx.get("sha256")
                if not expected_sha or any(p.get("wfx_sha256") != expected_sha for p in fresh["planes"]):
                    raise ValueError(f"supplemental case {case_id} has the wrong WFX hash")
                fresh_shapes = {tuple(p.get("shape", [])) for p in fresh["planes"]}
                if len(fresh_shapes) != 1 or len(next(iter(fresh_shapes))) != 2:
                    raise ValueError(f"supplemental case {case_id} has inconsistent or invalid plane shapes")
                fresh_shape = next(iter(fresh_shapes))
                if old is not None and old.get("planes"):
                    old_shapes = {tuple(p.get("shape", [])) for p in old["planes"]}
                    if len(old_shapes) != 1:
                        raise ValueError(f"existing case {case_id} has inconsistent plane shapes")
                    old_shape = next(iter(old_shapes))
                    if not all(new > previous for new, previous in zip(fresh_shape, old_shape)):
                        raise ValueError(
                            f"supplemental case {case_id} may replace existing values only with a strictly higher-resolution grid"
                        )
                reclassify_sample_row(
                    fresh, catalogue_cases[case_id], archive, archive_names, scene_root, sampler_sha
                )
                row_by_id[case_id] = fresh
                supplemental_ids.append(case_id)

    batch["cases"] = [row_by_id[str(row["case"])] for row in result_rows]
    batch["sampler_sha256"] = sampler_sha
    batch.pop("field", None)
    batch["field_semantics_policy"] = "per case, determined from archived Relativistic Hamiltonian and small-component WFX data"
    batch["sampled_values_scope"] = "scalar density values only; no gradient, slope, zero-flux, or plane-symmetry property is implied by an in-plane sample"
    shapes_by_case = {
        case_id: list(next(iter({tuple(p["shape"]) for p in row.get("planes", [])})))
        for case_id, row in row_by_id.items()
        if row.get("planes")
    }
    unique_shapes = {tuple(shape) for shape in shapes_by_case.values()}
    if len(unique_shapes) > 1:
        batch.setdefault("grid", {}).pop("shape_nv_nu", None)
        batch["grid"]["shape_nv_nu_by_case"] = shapes_by_case
        batch["grid"]["mixed_resolution"] = True
    batch["reclassification"] = {
        "source_batch_sha256": sha256_file(input_path),
        "method": "WFX header semantics only; existing numeric planes were not recomputed",
        "reclassified_case_count": reclassified,
        "supplemental_case_ids": supplemental_ids,
        "preserved_value_sha256_by_case": original_value_hashes,
    }
    return batch


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, default=DEFAULT_CATALOGUE)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--wfx-parser", type=Path, default=DEFAULT_WFX_PARSER)
    parser.add_argument(
        "--reclassify-existing", type=Path,
        help="relabel an existing plane batch from WFX Hamiltonian tags without resampling values",
    )
    parser.add_argument(
        "--merge-supplemental", type=Path,
        help="merge an additional case-only sample while reclassifying an existing batch",
    )
    parser.add_argument(
        "--case", action="append", dest="case_ids",
        help="sample only this catalogue case ID; repeat to select multiple (default: all cases)",
    )
    parser.add_argument(
        "--case-list", type=Path,
        help="UTF-8 text file with one case ID per line; blank lines and # comments are ignored",
    )
    parser.add_argument(
        "--out", type=Path, default=Path("preview/dirac-zoo-plane-values.json"),
        help="output JSON path (default is under ignored preview/)",
    )
    parser.add_argument("--grid", type=int, default=81, help="uniform samples per plane axis (default: 81; max: 257)")
    parser.add_argument("--margin", type=float, default=4.0, help="extra bohr beyond the furthest nucleus (default: 4)")
    parser.add_argument(
        "--minimum-half-range", type=float, default=4.5,
        help="minimum symmetric plane half-range in bohr (default: 4.5)",
    )
    parser.add_argument("--chunk-points", type=int, default=1024, help="evaluation chunk size (default: 1024)")
    parser.add_argument(
        "--max-wfx-bytes", type=int, default=250_000_000,
        help="skip an individual larger WFX with an explicit size_limit status",
    )
    parser.add_argument("--temp-dir", type=Path, help="directory for the one-at-a-time parser scratch WFX")
    args = parser.parse_args()

    if args.reclassify_existing and (args.case_ids or args.case_list):
        parser.error("--reclassify-existing cannot be combined with --case or --case-list")
    if args.merge_supplemental and not args.reclassify_existing:
        parser.error("--merge-supplemental requires --reclassify-existing")
    if args.case_ids and args.case_list:
        parser.error("use either --case or --case-list, not both")
    case_ids = set(args.case_ids) if args.case_ids else None
    if args.case_list:
        case_ids = {
            line.split("#", 1)[0].strip()
            for line in args.case_list.read_text(encoding="utf-8").splitlines()
            if line.split("#", 1)[0].strip()
        }

    if args.temp_dir is not None:
        args.temp_dir.mkdir(parents=True, exist_ok=True)
    if args.reclassify_existing:
        result = reclassify_existing_batch(
            args.reclassify_existing,
            args.catalogue,
            args.archive,
            args.merge_supplemental,
        )
    else:
        result = sample_catalogue(
            args.catalogue,
            args.archive,
            args.wfx_parser,
            case_ids,
            args.grid,
            args.margin,
            args.minimum_half_range,
            args.chunk_points,
            args.max_wfx_bytes,
            args.temp_dir,
        )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    temporary_out = args.out.with_name(args.out.name + ".tmp")
    try:
        with temporary_out.open("w", encoding="utf-8") as output:
            json.dump(result, output, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
            output.write("\n")
        temporary_out.replace(args.out)
    finally:
        temporary_out.unlink(missing_ok=True)

    cases = result["cases"]
    available = sum(row["planes_status"]["status"] == "available" for row in cases)
    if args.reclassify_existing:
        info = result["reclassification"]
        print(f"Wrote {args.out}: relabeled {info['reclassified_case_count']} existing cases without recalculating values.")
        if info["supplemental_case_ids"]:
            print("Merged supplemental cases: " + ", ".join(info["supplemental_case_ids"]))
    else:
        print(f"Wrote {args.out}: {available}/{len(cases)} cases have analytic density planes.")
    for row in cases:
        status = row["planes_status"]["status"]
        if status != "available":
            print(f"  {row['case']}: {status}: {row['planes_status']['detail']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
