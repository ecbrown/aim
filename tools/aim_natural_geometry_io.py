# Copyright (C) 2026 Eric Brown
"""Save and restore sampled natural atoms, IAS patches, and connecting paths."""

from __future__ import annotations

import copy
from collections.abc import Mapping
from pathlib import Path

import aim_result_io as rio


GEOMETRY_SCHEMA = "aim.natural_geometry.v1"
PATCH_ROLES = frozenset({
    "time", "positions", "parameters", "jacobian", "normal", "frame",
    "weights", "cells", "anchor", "launch_frame",
})


def _require(condition, message):
    if not condition:
        raise rio.ResultFormatError(message)


def _array(arrays, reference, name):
    _require(isinstance(reference, str) and reference in arrays, f"{name} must refer to an array")
    return arrays[reference]


def _identifier(value, existing, name):
    _require(isinstance(value, str) and value.strip(), f"{name} must have a nonempty id")
    _require(value not in existing, f"duplicate {name} {value!r}")
    existing.add(value)


def _validate_patch(patch, arrays, dimension, patch_dimension, name):
    refs = patch.get("arrays")
    _require(isinstance(refs, Mapping), f"{name}.arrays must map roles to array names")
    _require({"time", "positions", "parameters", "jacobian"}.issubset(refs),
             f"{name} needs time, positions, parameters, and jacobian")
    _require(PATCH_ROLES.issuperset(refs), f"{name} has an unknown geometry array role")
    desc = {role: _array(arrays, ref, f"{name}.{role}") for role, ref in refs.items()}
    shape = desc["positions"]["shape"]
    _require(len(shape) == 3 and shape[2] == dimension and shape[0] > 0 and shape[1] > 0,
             f"{name}.positions must have shape [time, sample, space_dimension]")
    nt, ns, d = shape
    required = {"time": [nt], "parameters": [ns, patch_dimension], "jacobian": [nt, ns]}
    optional = {"normal": shape, "frame": [nt, ns, d, d], "anchor": [nt, d], "launch_frame": [nt, d, d]}
    for role, expected in (required | optional).items():
        if role in desc:
            _require(desc[role]["shape"] == expected, f"{name}.{role} must have shape {expected}")
    units = patch.get("parameter_units")
    _require(isinstance(units, list) and len(units) == patch_dimension and
             all(isinstance(unit, str) and unit for unit in units),
             f"{name}.parameter_units must describe each chart coordinate")
    times = desc["time"].get("data")
    if times is not None:
        _require(all(a < b for a, b in zip(times, times[1:])), f"{name}.time must be strictly increasing")
    jacobian = desc["jacobian"].get("data")
    if jacobian is not None:
        _require(all(v >= 0.0 for v in jacobian), f"{name}.jacobian must be a nonnegative measure")
    if "weights" in desc:
        _require(desc["weights"]["shape"] in ([ns], [nt, ns]),
                 f"{name}.weights must have shape [sample] or [time, sample]")
    if "cells" in desc:
        cell_shape = desc["cells"]["shape"]
        _require(len(cell_shape) == 2 and cell_shape[1] >= 2, f"{name}.cells must list sample indices by cell")
        points = desc["cells"].get("data")
        if points is not None:
            _require(all(0 <= v < ns and int(v) == v for v in points),
                     f"{name}.cells sample indices must be integral and within the patch")
    fields = patch.get("fields", {})
    _require(isinstance(fields, Mapping), f"{name}.fields must map names to array references")
    for field, ref in fields.items():
        payload = _array(arrays, ref, f"{name}.fields.{field}")
        _require(payload["shape"][:2] == [nt, ns], f"{name}.fields.{field} must begin with [time, sample]")


def validate_natural_geometry(document):
    """Validate topology metadata and shape compatibility in a result envelope."""
    doc = rio.validate_document(document)
    metadata = doc.get("metadata", {})
    geometry = metadata.get("natural_geometry")
    _require(isinstance(geometry, Mapping) and geometry.get("schema") == GEOMETRY_SCHEMA,
             f"metadata.natural_geometry must use {GEOMETRY_SCHEMA}")
    objects = geometry.get("objects")
    _require(isinstance(objects, list) and bool(objects), "natural_geometry.objects must be a nonempty list")
    ids = set()
    arrays = doc["arrays"]
    for obj in objects:
        _require(isinstance(obj, Mapping), "each natural geometry object must be a mapping")
        obj_id = obj.get("id")
        _identifier(obj_id, ids, "geometry object")
        d = obj.get("space_dimension")
        _require(type(d) is int and d >= 2, f"{obj_id}.space_dimension must be an integer of at least 2")
        kind = obj.get("kind")
        dimensions = {"natural_atom": d, "natural_ias": d-1, "path": 1, "event": 0}
        _require(isinstance(kind, str) and kind in dimensions, f"{obj_id}.kind is unknown")
        patch_dimension = dimensions[kind]
        patches = obj.get("patches")
        _require(isinstance(patches, list) and bool(patches), f"{obj_id}.patches must be a nonempty list")
        patch_ids = set()
        for patch in patches:
            _require(isinstance(patch, Mapping), f"{obj_id} contains a patch that is not a mapping")
            patch_id = patch.get("id")
            _identifier(patch_id, patch_ids, f"{obj_id} patch")
            _validate_patch(patch, arrays, d, patch_dimension, f"{obj_id}.{patch_id}")
    return doc


def write_natural_geometry(document, path: str | Path, *, hdf5_name: str | None = None):
    """Write inline JSON or an optional sibling HDF5 array file with its manifest."""
    doc = validate_natural_geometry(copy.deepcopy(document))
    if hdf5_name:
        return rio.pack_hdf5(doc, path, hdf5_name)
    rio.write_json(doc, path)
    return doc


def read_natural_geometry(path: str | Path):
    """Load geometry, preserving its topology metadata and materializing all arrays."""
    doc = rio.read_json(path)
    if any("storage" in descriptor for descriptor in doc["arrays"].values()):
        doc = rio.unpack_hdf5(doc, path)
    return validate_natural_geometry(doc)
