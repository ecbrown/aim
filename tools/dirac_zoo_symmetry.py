#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Find evidence-backed reflection metadata for recovered DIRAC Zoo geometries.

This module does not infer a molecular point group from a formula, a fitted
plane, or a preferred Cartesian/PCA frame.  It enumerates normals supplied by
like-center pairs, reflects every recovered geometry center (including
embedding and ghost centers when present), and accepts a plane only when a
one-to-one, label/charge-preserving match exists within the declared
coordinate tolerance.  If the affine geometry itself leaves a continuous
family of planes undetermined (a line or a point), that family is reported
without choosing an arbitrary member.

Recovered-center geometry agreement is not evidence that the electronic density shares
the reflection.  ``sample_density_reflection`` is an optional, explicitly
sampled check of paired points using a caller-supplied evaluator.  Its result
is diagnostic evidence only, never an exact density-symmetry proof.
"""

from __future__ import annotations

from collections import defaultdict
import math
from typing import Any, Callable, Iterable, Mapping, Sequence


Vector = tuple[float, float, float]
GEOMETRY_MATCH_TOLERANCE_BOHR = 1.0e-7
_DIRECTION_EPS = 1.0e-14
_ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg "
    "Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
_ELEMENT_Z = {symbol: index for index, symbol in enumerate(_ELEMENTS, start=1)}


def _vector(value: Any, what: str) -> Vector:
    if not isinstance(value, (list, tuple)) or len(value) != 3:
        raise ValueError(f"{what} must have three coordinates")
    if any(type(component) not in (int, float) or not math.isfinite(component) for component in value):
        raise ValueError(f"{what} must contain finite numbers")
    return (float(value[0]), float(value[1]), float(value[2]))


def _add(a: Vector, b: Vector) -> Vector:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _sub(a: Vector, b: Vector) -> Vector:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _scale(s: float, a: Vector) -> Vector:
    return (s * a[0], s * a[1], s * a[2])


def _dot(a: Vector, b: Vector) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vector, b: Vector) -> Vector:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a: Vector) -> float:
    return math.sqrt(_dot(a, a))


def _unit(a: Vector, what: str) -> Vector:
    length = _norm(a)
    if not math.isfinite(length) or length <= _DIRECTION_EPS:
        raise ValueError(f"cannot normalize {what}")
    return _scale(1.0 / length, a)


def _canonical_normal(normal: Vector) -> Vector:
    result = _unit(normal, "plane normal")
    for component in result:
        if abs(component) > _DIRECTION_EPS:
            return _scale(-1.0 if component < 0.0 else 1.0, result)
    raise ValueError("zero plane normal")


def _atom_identity(atom: Mapping[str, Any]) -> tuple[str, float | None]:
    symbol = atom.get("symbol")
    if not isinstance(symbol, str) or not symbol.strip():
        raise ValueError("every geometry atom must have a nonempty symbol")
    charge = atom.get("nuclear_charge")
    if charge is None:
        normalized_charge = None
    elif type(charge) in (int, float) and math.isfinite(charge):
        normalized_charge = float(charge)
    else:
        raise ValueError(f"invalid recorded charge for geometry center {symbol!r}")
    # Preserve a ghost/dummy center's chemical label as well as its charge.
    return symbol.strip(), normalized_charge


def _is_physical_nucleus(atom: Mapping[str, Any]) -> bool:
    """Recognize ordinary nuclei only when symbol and recorded charge agree."""
    symbol = atom.get("symbol")
    if not isinstance(symbol, str):
        return False
    atomic_number = _ELEMENT_Z.get(symbol.strip())
    if atomic_number is None:
        return False
    charge = atom.get("nuclear_charge")
    return charge is None or (
        type(charge) in (int, float) and math.isfinite(charge)
        and abs(float(charge) - atomic_number) <= 1.0e-9
    )


def _geometry_atoms(atoms: Sequence[Mapping[str, Any]]) -> tuple[list[Vector], list[tuple[str, float | None]]]:
    if not isinstance(atoms, (list, tuple)) or not atoms:
        raise ValueError("geometry atoms must be a nonempty sequence")
    coordinates: list[Vector] = []
    identities: list[tuple[str, float | None]] = []
    for index, atom in enumerate(atoms, start=1):
        if not isinstance(atom, Mapping):
            raise ValueError(f"atom {index} must be a mapping")
        coordinates.append(_vector(atom.get("xyz_bohr"), f"atom {index} xyz_bohr"))
        identities.append(_atom_identity(atom))
    return coordinates, identities


def _reflection(point: Vector, normal: Vector, offset: float) -> Vector:
    signed_distance = _dot(normal, point) - offset
    return _sub(point, _scale(2.0 * signed_distance, normal))


class _CoordinateIndex:
    """Tolerance-cell index for reflected target lookup across many candidates."""

    def __init__(self, coordinates: Sequence[Vector], identities: Sequence[tuple[str, float | None]], tolerance: float):
        self.tolerance = tolerance
        self.buckets: dict[tuple[tuple[str, float | None], int, int, int], list[int]] = defaultdict(list)
        for index, (point, identity) in enumerate(zip(coordinates, identities)):
            self.buckets[(identity, *self._cell(point))].append(index)

    def _cell(self, point: Vector) -> tuple[int, int, int]:
        return tuple(math.floor(value / self.tolerance) for value in point)  # type: ignore[return-value]

    def nearby(self, point: Vector, identity: tuple[str, float | None], coordinates: Sequence[Vector]):
        cell = self._cell(point)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    key = (identity, cell[0] + dx, cell[1] + dy, cell[2] + dz)
                    for index in self.buckets.get(key, ()):
                        residual = _norm(_sub(point, coordinates[index]))
                        if residual <= self.tolerance:
                            yield index, residual


def _perfect_matching(
    coordinates: Sequence[Vector],
    identities: Sequence[tuple[str, float | None]],
    normal: Vector,
    offset: float,
    tolerance: float,
    coordinate_index: _CoordinateIndex,
) -> tuple[list[int], float] | None:
    """Return a one-to-one target mapping, with source/target indices zero-based."""
    reflected = [_reflection(point, normal, offset) for point in coordinates]
    candidates: list[list[tuple[int, float]]] = []
    for source_index, point in enumerate(reflected):
        row = list(coordinate_index.nearby(point, identities[source_index], coordinates))
        if not row:
            return None
        row.sort(key=lambda item: (item[1], item[0]))
        candidates.append(row)

    # Match the most constrained sources first.  The augmenting-path step is
    # needed for coincident duplicate centers where greedy matching can fail.
    source_order = sorted(range(len(coordinates)), key=lambda i: (len(candidates[i]), i))
    target_source: dict[int, int] = {}
    source_target: dict[int, int] = {}
    residual_by_pair: dict[tuple[int, int], float] = {}

    def augment(source_index: int, seen: set[int]) -> bool:
        for target_index, residual in candidates[source_index]:
            if target_index in seen:
                continue
            seen.add(target_index)
            previous_source = target_source.get(target_index)
            if previous_source is None or augment(previous_source, seen):
                target_source[target_index] = source_index
                source_target[source_index] = target_index
                residual_by_pair[(source_index, target_index)] = residual
                return True
        return False

    for source_index in source_order:
        if not augment(source_index, set()):
            return None
    if len(source_target) != len(coordinates):
        return None
    mapping = [source_target[index] for index in range(len(coordinates))]
    max_residual = max(residual_by_pair[(i, mapping[i])] for i in range(len(coordinates)))
    return mapping, max_residual


def _plane_point(center: Vector, normal: Vector, offset: float) -> Vector:
    """Project ``center`` onto n·r=offset."""
    return _add(center, _scale(offset - _dot(normal, center), normal))


def _same_plane(
    first: tuple[Vector, float], second: tuple[Vector, float],
    coordinates: Sequence[Vector], tolerance: float,
) -> bool:
    n1, d1 = first
    n2, d2 = second
    # Compare the plane equations over the actual molecular coordinate extent;
    # angular proximity alone is poorly scaled for large coordinate offsets.
    return all(
        abs((_dot(n1, point) - d1) - (_dot(n2, point) - d2)) <= tolerance
        for point in coordinates
    )


def _affine_geometry(coordinates: Sequence[Vector], tolerance: float):
    """Return affine rank and a source-derived axis/plane when underdetermined."""
    center = _scale(1.0 / len(coordinates), tuple(
        sum(point[axis] for point in coordinates) for axis in range(3)
    ))
    centered = [_sub(point, center) for point in coordinates]
    farthest = max(centered, key=_norm)
    max_radius = max((_norm(vector) for vector in centered), default=0.0)
    if max_radius <= 0.5 * tolerance:
        # For any plane through the centroid, reflecting a point moves it by
        # at most twice its radius.  Keep the bound within the declared match
        # tolerance rather than merely labeling a near-point as exact.
        return 0, center, None, None, max_radius

    # A farthest-point direction is used only to characterize the affine span,
    # never as a symmetry-plane normal.
    axis = _unit(farthest, "molecular axis")
    off_axis = [_sub(vector, _scale(_dot(vector, axis), axis)) for vector in centered]
    max_off_axis = max((_norm(vector) for vector in off_axis), default=0.0)
    if max_off_axis <= 0.5 * tolerance:
        # A plane containing the fitted line reflects a residual vector by at
        # most twice its distance from the line.  The half-tolerance cutoff
        # guarantees every member plane stays within the public tolerance.
        return 1, center, axis, None, max_off_axis

    normal = None
    best_area = 0.0
    for vector in centered:
        candidate = _cross(farthest, vector)
        area = _norm(candidate)
        if area > best_area:
            best_area, normal = area, candidate
    if normal is None or best_area <= tolerance * max(1.0, _norm(farthest)):
        return 3, center, None, None, max_off_axis
    normal = _canonical_normal(normal)
    max_plane_distance = max((abs(_dot(_sub(point, center), normal)) for point in coordinates), default=0.0)
    if max_plane_distance <= tolerance:
        return 2, center, None, normal, max_plane_distance
    return 3, center, None, None, max_plane_distance


def _source_summary(source: Mapping[str, Any] | None) -> dict[str, Any]:
    if source is None:
        return {"kind": "caller_supplied_geometry"}
    summary = {key: value for key, value in source.items() if isinstance(value, (str, int, float, bool))}
    return summary or {"kind": "recovered_geometry_source"}


def symmetry_metadata_for_geometry(
    atoms: Sequence[Mapping[str, Any]],
    source: Mapping[str, Any] | None = None,
    *,
    coordinate_tolerance_bohr: float = GEOMETRY_MATCH_TOLERANCE_BOHR,
) -> dict[str, Any]:
    """Find finite reflection planes supported by all recovered geometry centers.

    ``atoms`` uses the recovered-geometry shape: each item has ``symbol`` and
    ``xyz_bohr`` and may have ``nuclear_charge``.  It can include embedded
    point charges and ghost centers as well as physical nuclei.  A successful
    finite plane has been tested against every center by a symbol/charge-
    preserving one-to-one reflection match.  The tolerance is a maximum
    Euclidean center-coordinate residual, in bohr.  Returned planes are
    geometry-center evidence only; electronic-density invariance must be
    checked separately.  ``kind`` is ``nuclear_geometry`` only when every
    center's symbol and recorded charge identify a physical element nucleus;
    otherwise it is ``geometry_centers``.

    For each candidate with an exchanged like-center pair separated by more
    than the match tolerance, the pair enumeration is exhaustive: its normal
    is parallel to that pair's displacement.  Pairs at or below that distance
    are too poorly conditioned to choose a unique normal and are not used as
    seeds.  If every center is fixed by a plane, that plane is the affine
    hull plane of a planar geometry; line and point geometries instead have
    continuous families, returned in ``symmetry_plane_families`` without an
    arbitrary normal.
    """
    if type(coordinate_tolerance_bohr) not in (int, float) or not math.isfinite(coordinate_tolerance_bohr) or coordinate_tolerance_bohr <= 0:
        raise ValueError("coordinate_tolerance_bohr must be a finite positive number")
    tolerance = float(coordinate_tolerance_bohr)
    coordinates, identities = _geometry_atoms(atoms)
    centroid = _scale(1.0 / len(coordinates), tuple(
        sum(point[axis] for point in coordinates) for axis in range(3)
    ))
    source_record = _source_summary(source)
    physical_nucleus_count = sum(_is_physical_nucleus(atom) for atom in atoms)
    has_non_nuclear_centers = physical_nucleus_count != len(atoms)
    non_nuclear_center_count = len(coordinates) - physical_nucleus_count
    geometry_kind = "geometry_centers" if has_non_nuclear_centers else "nuclear_geometry"
    geometry_family_kind = "geometry_center_family" if has_non_nuclear_centers else "nuclear_geometry_family"
    geometry_label = "Recovered-geometry-center mirror plane" if has_non_nuclear_centers else "Nuclear-geometry mirror plane"
    geometry_family_label = (
        "Recovered geometry: continuous reflection-plane family"
        if has_non_nuclear_centers else "Nuclear geometry: continuous mirror-plane family"
    )
    center_scope = (
        "all recovered nuclei and non-nuclear/embedding centers"
        if has_non_nuclear_centers else "all recovered nuclei"
    )
    accepted: list[dict[str, Any]] = []
    families: list[dict[str, Any]] = []
    coordinate_index = _CoordinateIndex(coordinates, identities, tolerance)

    def add_candidate(normal: Vector, offset: float, *, seed_centers: list[int] | None, seed_method: str):
        canonical = _canonical_normal(normal)
        canonical_offset = _dot(canonical, _scale(0.5, _add(
            coordinates[seed_centers[0] - 1], coordinates[seed_centers[1] - 1]
        ))) if seed_centers else float(offset)
        # For the affine-hull plane, offset is recomputed from a point on that
        # plane after canonicalizing the normal.
        if not seed_centers:
            canonical_offset = float(offset)
        matched = _perfect_matching(coordinates, identities, canonical, canonical_offset, tolerance, coordinate_index)
        if matched is None:
            return
        mapping, residual = matched
        candidate_equation = (canonical, canonical_offset)
        if any(_same_plane(candidate_equation, (row["_normal"], row["_offset"]), coordinates, tolerance)
               for row in accepted):
            return
        point_on_plane = _plane_point(centroid, canonical, canonical_offset)
        accepted.append({
            "_normal": canonical,
            "_offset": canonical_offset,
            "_seed_centers": seed_centers,
            "_seed_method": seed_method,
            "_mapping": mapping,
            "_max_residual": residual,
            "center_bohr": point_on_plane,
        })

    # Any nontrivial reflection of a finite point set exchanges at least one
    # pair.  Candidate normals therefore come from observed like-center pairs
    # rather than a coordinate or PCA axis.
    by_identity: dict[tuple[str, float | None], list[int]] = defaultdict(list)
    for index, identity in enumerate(identities):
        by_identity[identity].append(index)
    for identity_indices in by_identity.values():
        for local_i, atom_i in enumerate(identity_indices):
            for atom_j in identity_indices[local_i + 1:]:
                displacement = _sub(coordinates[atom_j], coordinates[atom_i])
                if _norm(displacement) <= tolerance:
                    continue
                normal = _canonical_normal(displacement)
                midpoint = _scale(0.5, _add(coordinates[atom_i], coordinates[atom_j]))
                offset = _dot(normal, midpoint)
                add_candidate(normal, offset, seed_centers=[atom_i + 1, atom_j + 1], seed_method="like_center_pair")

    rank, affine_center, affine_axis, affine_normal, affine_residual = _affine_geometry(coordinates, tolerance)
    if rank == 2 and affine_normal is not None:
        # This is the one plane fixing every point of a non-collinear planar
        # geometry.  Its normal comes from the source-coordinate affine hull.
        offset = _dot(affine_normal, affine_center)
        add_candidate(affine_normal, offset, seed_centers=None, seed_method="planar_affine_hull")
    elif rank == 1 and affine_axis is not None:
        families.append({
            "id": "geometry-family-001",
            "label": geometry_family_label + " containing the recovered center axis",
            "kind": geometry_family_kind,
            "family": "all planes containing this line",
            "axis_point_bohr": affine_center,
            "axis_direction": affine_axis,
            "evidence": {
                "status": "affine_line_within_tolerance",
                "method": "all recovered geometry centers lie on a source-coordinate line within the geometry tolerance",
                "coordinate_tolerance_bohr": tolerance,
                "max_distance_to_axis_bohr": affine_residual,
                "maximum_self-reflection_residual_bound_bohr": 2.0 * affine_residual,
                "center_scope": center_scope,
                "geometry_center_count": len(coordinates),
                "physical_nucleus_count": physical_nucleus_count,
                "non_nuclear_center_count": non_nuclear_center_count,
                "source": source_record,
            },
        })
    elif rank == 0:
        families.append({
            "id": "geometry-family-001",
            "label": geometry_family_label + " through the coincident recovered center",
            "kind": geometry_family_kind,
            "family": "all planes containing this point",
            "point_bohr": affine_center,
            "evidence": {
                "status": "coincident_centers_within_tolerance",
                "method": "all recovered geometry centers coincide within the geometry tolerance",
                "coordinate_tolerance_bohr": tolerance,
                "max_distance_to_point_bohr": affine_residual,
                "maximum_self-reflection_residual_bound_bohr": 2.0 * affine_residual,
                "center_scope": center_scope,
                "geometry_center_count": len(coordinates),
                "physical_nucleus_count": physical_nucleus_count,
                "non_nuclear_center_count": non_nuclear_center_count,
                "source": source_record,
            },
        })

    accepted.sort(key=lambda row: (tuple(round(x, 12) for x in row["_normal"]), round(row["_offset"], 12)))
    planes = []
    for index, row in enumerate(accepted, start=1):
        planes.append({
            "id": f"geometry-mirror-{index:03d}",
            "label": f"{geometry_label} {index}",
            "center_bohr": [float(value) for value in row["center_bohr"]],
            "normal": [float(value) for value in row["_normal"]],
            "kind": geometry_kind,
            "evidence": {
                "status": "demonstrated_within_tolerance",
                "method": "enumerated like-center-pair plane candidates; reflected every recovered geometry center and found a one-to-one label- and charge-preserving match",
                "seed_method": row["_seed_method"],
                "seed_centers_1based": row["_seed_centers"],
                "center_mapping_1based": [index + 1 for index in row["_mapping"]],
                "geometry_center_count": len(coordinates),
                "physical_nucleus_count": physical_nucleus_count,
                "non_nuclear_center_count": non_nuclear_center_count,
                "center_scope": center_scope,
                "center_identity": "source symbol and recorded center charge are preserved by the one-to-one reflection mapping",
                "coordinate_tolerance_bohr": tolerance,
                "max_coordinate_residual_bohr": row["_max_residual"],
                "source": source_record,
            },
        })

    return {
        "symmetry_planes": planes,
        "symmetry_plane_families": families,
        "detection": {
            "status": "all_resolved_pair_candidates_checked",
            "method": "pair-derived candidate normals plus full one-to-one reflected-geometry-center matching; affine-hull handling for fixed-point planes",
            "coordinate_tolerance_bohr": tolerance,
            "minimum_seed_pair_separation_bohr": tolerance,
            "geometry_center_count": len(coordinates),
            "physical_nucleus_count": physical_nucleus_count,
            "non_nuclear_center_count": non_nuclear_center_count,
            "center_scope": center_scope,
            "source": source_record,
            "density_scope": "recovered geometry-center reflection only; no electronic-density symmetry is inferred",
        },
    }


def attach_sampled_density_evidence(plane: Mapping[str, Any], evidence: Mapping[str, Any]) -> dict[str, Any]:
    """Return a plane row carrying a bounded sampled-density result.

    A passing result changes ``kind`` to ``density_sampled`` while retaining
    its independent geometry evidence.  A failed or malformed result
    leaves the geometry kind intact.  No path in this module emits
    ``density_verified``; that status would require a coefficient/orbital
    invariance proof rather than sampled values.
    """
    result = dict(plane)
    new_evidence = dict(evidence)
    previous = result.get("density_evidence")
    if previous is None:
        result["density_evidence"] = new_evidence
    elif isinstance(previous, list):
        result["density_evidence"] = [*previous, new_evidence]
    else:
        result["density_evidence"] = [dict(previous), new_evidence]
    # A family has no single normal.  A sample on one chosen family member
    # must remain attached to that member's signature and cannot upgrade the
    # entire continuous family.
    if evidence.get("status") == "sampled_agreement_within_tolerance" and "normal" in plane:
        result["kind"] = "density_sampled"
    return result


def _plane_frame(normal: Vector) -> tuple[Vector, Vector]:
    # The least-parallel Cartesian axis is used only to lay out finite probe
    # coordinates after a plane has already been established from geometry.
    # It does not create or classify any symmetry candidate.
    pivots: tuple[Vector, ...] = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    pivot = min(pivots, key=lambda vector: abs(_dot(vector, normal)))
    first = _unit(_sub(pivot, _scale(_dot(pivot, normal), normal)), "in-plane probe axis")
    second = _unit(_cross(normal, first), "second in-plane probe axis")
    return first, second


def sample_density_reflection(
    evaluate_density: Callable[[Sequence[Sequence[float]]], Iterable[float]],
    plane: Mapping[str, Any],
    atoms: Sequence[Mapping[str, Any]],
    *,
    grid_side: int = 5,
    absolute_tolerance: float = 1.0e-12,
    relative_tolerance: float = 1.0e-9,
    density_selector: str = "psi_dag_psi",
    field: str = "J_e^0 = ψ†ψ",
    unit: str = "electron bohr^-3",
    wfx_sha256: str | None = None,
) -> dict[str, Any]:
    """Sample density at deterministic point pairs reflected across ``plane``.

    ``evaluate_density(points)`` must return one scalar density per point.  It
    may be a lightweight adapter around an archived WFX evaluator.  Probe
    locations cover a square based on the molecular size and several signed
    normal displacements; all comparisons use the stated mixed threshold
    ``|ρ(r)-ρ(Rr)| <= absolute_tolerance + relative_tolerance * max(|ρ|)``.
    Passing means agreement only at this finite sample, never exact invariance.
    """
    if type(grid_side) is not int or grid_side < 2:
        raise ValueError("grid_side must be an integer >= 2")
    for value, name in ((absolute_tolerance, "absolute_tolerance"), (relative_tolerance, "relative_tolerance")):
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be finite and nonnegative")
    center = _vector(plane.get("center_bohr"), "plane center_bohr")
    if plane.get("normal") is not None:
        normal = _unit(_vector(plane.get("normal"), "plane normal"), "plane normal")
    else:
        axes = plane.get("axes")
        if not isinstance(axes, (list, tuple)) or len(axes) != 2:
            raise ValueError("plane must provide a normal or two in-plane axes")
        normal = _unit(_cross(_vector(axes[0], "plane first axis"), _vector(axes[1], "plane second axis")), "plane normal")
    coordinates, _ = _geometry_atoms(atoms)
    tangent_u, tangent_v = _plane_frame(normal)
    extent = max(1.0, max((_norm(_sub(point, center)) for point in coordinates), default=0.0) + 1.0)
    # Offset probes away from the mirror plane to exercise the reflection.
    offsets = (0.17 * extent, 0.41 * extent, 0.83 * extent)
    if grid_side % 2 == 0:
        coordinates_1d = [(-extent + 2.0 * extent * i / (grid_side - 1)) for i in range(grid_side)]
    else:
        coordinates_1d = [(-extent + 2.0 * extent * i / (grid_side - 1)) for i in range(grid_side)]
    probes: list[Vector] = []
    for u in coordinates_1d:
        for v in coordinates_1d:
            for offset in offsets:
                probes.append(_add(center, _add(_scale(u, tangent_u), _add(_scale(v, tangent_v), _scale(offset, normal)))))
    pair_points: list[list[float]] = []
    for point in probes:
        reflected = _reflection(point, normal, _dot(center, normal))
        pair_points.append([float(value) for value in point])
        pair_points.append([float(value) for value in reflected])
    raw_values = evaluate_density(pair_points)
    if hasattr(raw_values, "tolist"):
        raw_values = raw_values.tolist()
    try:
        values = [float(value) for value in raw_values]
    except (TypeError, ValueError) as exc:
        raise ValueError("density evaluator must return a flat numeric sequence") from exc
    if len(values) != len(pair_points) or any(not math.isfinite(value) or value < 0.0 for value in values):
        raise ValueError("density evaluator returned the wrong number of finite nonnegative values")
    absolute_errors = []
    relative_errors = []
    failures = 0
    for index in range(0, len(values), 2):
        first, second = values[index], values[index + 1]
        error = abs(first - second)
        threshold = float(absolute_tolerance) + float(relative_tolerance) * max(abs(first), abs(second))
        absolute_errors.append(error)
        relative_errors.append(error / max(abs(first), abs(second), float(absolute_tolerance), 1.0e-300))
        if error > threshold:
            failures += 1
    return {
        "status": "sampled_agreement_within_tolerance" if failures == 0 else "sampled_disagreement",
        "scope": "finite paired-point density samples; not an exact invariance proof",
        "method": "direct evaluator comparison at deterministic off-plane points and their exact geometric reflections",
        "density_selector": density_selector,
        "field": field,
        "unit": unit,
        "wfx_sha256": wfx_sha256,
        "plane_signature": {
            "center_bohr": [float(value) for value in center],
            "normal": [float(value) for value in normal],
        },
        "probe_count": len(probes),
        "grid_side": grid_side,
        "normal_offsets_bohr": [float(value) for value in offsets],
        "absolute_tolerance": float(absolute_tolerance),
        "relative_tolerance": float(relative_tolerance),
        "max_absolute_error": max(absolute_errors, default=0.0),
        "max_relative_error": max(relative_errors, default=0.0),
        "disagreement_count": failures,
        "probe_extent_bohr": extent,
    }


def _sampled_plane_equation(sampled_plane: Mapping[str, Any]) -> tuple[Vector, float]:
    axes = sampled_plane.get("axes")
    if not isinstance(axes, (list, tuple)) or len(axes) != 2:
        raise ValueError("sampled plane must have two axes")
    first, second = _vector(axes[0], "sampled plane first axis"), _vector(axes[1], "sampled plane second axis")
    normal = _unit(_cross(first, second), "sampled plane normal")
    center = _vector(sampled_plane.get("center_bohr"), "sampled plane center_bohr")
    return _canonical_normal(normal), _dot(_canonical_normal(normal), center)


def _family_contains_plane(family: Mapping[str, Any], normal: Vector, offset: float, tolerance: float) -> bool:
    if family.get("family") == "all planes containing this line":
        point = _vector(family.get("axis_point_bohr"), "family axis_point_bohr")
        axis = _unit(_vector(family.get("axis_direction"), "family axis_direction"), "family axis_direction")
        # A plane contains the whole axis if it contains one axis point and its
        # normal is perpendicular to the axis direction.
        return abs(_dot(normal, axis)) <= 1.0e-8 and abs(_dot(normal, point) - offset) <= tolerance
    if family.get("family") == "all planes containing this point":
        point = _vector(family.get("point_bohr"), "family point_bohr")
        return abs(_dot(normal, point) - offset) <= tolerance
    return False


def _density_evidence_matches_plane(evidence: Mapping[str, Any], normal: Vector, offset: float, tolerance: float) -> bool:
    signature = evidence.get("plane_signature")
    if not isinstance(signature, Mapping):
        return False
    try:
        checked_normal = _unit(_vector(signature.get("normal"), "density evidence plane normal"), "density evidence plane normal")
        checked_center = _vector(signature.get("center_bohr"), "density evidence plane center")
    except ValueError:
        return False
    checked_offset = _dot(_canonical_normal(checked_normal), checked_center)
    return (abs(abs(_dot(normal, checked_normal)) - 1.0) <= 1.0e-8
            and abs(offset - checked_offset) <= tolerance)


def _density_evidence_records(record: Mapping[str, Any]) -> list[Mapping[str, Any]]:
    evidence = record.get("density_evidence")
    if isinstance(evidence, Mapping):
        return [evidence]
    if isinstance(evidence, list):
        return [item for item in evidence if isinstance(item, Mapping)]
    return []


def annotate_sample_planes(
    symmetry_planes: Sequence[Mapping[str, Any]],
    sampled_planes: Sequence[Mapping[str, Any]],
    symmetry_plane_families: Sequence[Mapping[str, Any]] = (),
    *,
    plane_tolerance_bohr: float = 1.0e-6,
) -> list[dict[str, Any]]:
    """Map geometry/density evidence onto sampled-view plane labels.

    A sampled view is associated only when its entire infinite plane agrees
    with a detected finite mirror plane (parallel normals and offset) or it is
    a member of an explicitly reported continuous geometry family.  The
    values sampled *on* a view plane do not themselves count as density
    reflection evidence; a passing ``density_evidence`` from
    ``sample_density_reflection`` is required.
    """
    if type(plane_tolerance_bohr) not in (int, float) or not math.isfinite(plane_tolerance_bohr) or plane_tolerance_bohr <= 0:
        raise ValueError("plane_tolerance_bohr must be finite and positive")
    output = []
    for view in sampled_planes:
        label = str(view.get("label", "unnamed sampled plane"))
        normal, offset = _sampled_plane_equation(view)
        match: Mapping[str, Any] | None = None
        for candidate in symmetry_planes:
            candidate_normal = _unit(_vector(candidate.get("normal"), "symmetry normal"), "symmetry normal")
            candidate_center = _vector(candidate.get("center_bohr"), "symmetry plane center")
            candidate_offset = _dot(candidate_normal, candidate_center)
            alignment = _dot(normal, candidate_normal)
            parallel = abs(abs(alignment) - 1.0) <= 1.0e-8
            signed_offset = candidate_offset if alignment >= 0 else -candidate_offset
            if parallel and abs(offset - signed_offset) <= float(plane_tolerance_bohr):
                match = candidate
                break
        family_match = None
        if match is None:
            family_match = next((family for family in symmetry_plane_families
                                 if _family_contains_plane(family, normal, offset, float(plane_tolerance_bohr))), None)
        if match is not None:
            geometry = {
                "status": "demonstrated_within_tolerance",
                "label": match.get("label", "recovered-geometry mirror plane"),
                "source": (match.get("evidence") or {}).get("source"),
                "symmetry_plane_id": match.get("id"),
                "detail": "sampled view plane matches a full reflected-center geometry test",
            }
            density_evidence_records = _density_evidence_records(match)
        elif family_match is not None:
            geometry = {
                "status": "member_of_demonstrated_family",
                "label": family_match.get("label", "recovered-geometry mirror-plane family"),
                "source": (family_match.get("evidence") or {}).get("source"),
                "symmetry_plane_id": family_match.get("id"),
                "detail": "sampled view plane belongs to an explicitly reported continuous geometry-center family",
            }
            density_evidence_records = _density_evidence_records(family_match)
        else:
            geometry = {
                "status": "no_geometry_mirror_match",
                "label": "No matching geometry-center reflection was found",
                "source": None,
                "detail": "the sampled view plane did not match a detected finite plane or continuous family",
            }
            density_evidence_records = []
        matched_density_evidence = next((item for item in density_evidence_records
                                         if _density_evidence_matches_plane(item, normal, offset, float(plane_tolerance_bohr))), None)
        density_status = matched_density_evidence.get("status") if matched_density_evidence else "not_sampled"
        density_passed = density_status == "sampled_agreement_within_tolerance"
        density = {
            "status": density_status,
            "label": (
                "Sampled density reflection" if density_passed else
                "Sampled density reflection disagreed" if density_status == "sampled_disagreement" else
                "No paired-point density reflection check is attached"
            ),
            "source": {
                "wfx_sha256": matched_density_evidence.get("wfx_sha256"),
                "density_selector": matched_density_evidence.get("density_selector"),
                "field": matched_density_evidence.get("field"),
            } if matched_density_evidence else None,
            "detail": matched_density_evidence.get("scope", "in-plane density samples alone do not establish reflection invariance") if matched_density_evidence else "in-plane density samples alone do not establish reflection invariance",
        }
        output.append({"plane": label, "geometry": geometry, "density": density})
    return output


if __name__ == "__main__":
    raise SystemExit("Import this module from the Zoo sidecar builder; it has no standalone data source.")
