# Copyright (C) 2026 Eric Brown
"""Regression cases for restoring the time axis, frame, and chart payload."""

from __future__ import annotations

import hashlib
from pathlib import Path
import tempfile
import unittest

import aim_natural_geometry_io as geo
import aim_result_io as rio


def fixture(dimension=3):
    """Unit-density atom and IAS translating by one bohr over two times."""
    arrays, quantities, objects = {}, {}, []
    for kind, width in (("natural_atom", dimension), ("natural_ias", dimension-1)):
        dims = dimension
        zero = [0.0]*dims
        normal = [1.0]+[0.0]*(dims-1)
        identity = [float(row == col) for row in range(dims) for col in range(dims)]
        x0 = [0.0]*(dims-1)+[0.5]
        x1 = [1.0]+x0[1:]
        refs = {}
        cases = {
            "time": ([0.0, 1.25], [2], "atomic_time"),
            "positions": (zero+x0+normal+x1, [2, 2, dims], "bohr"),
            "parameters": ([0.0]*width+[0.0]*(width-1)+[0.5], [2, width], "bohr"),
            "jacobian": ([1.0]*4, [2, 2], "dimensionless"),
            "frame": (identity*4, [2, 2, dims, dims], "dimensionless"),
            "anchor": (zero+normal, [2, dims], "bohr"),
            "launch_frame": (identity*2, [2, dims, dims], "dimensionless"),
            "cells": ([0.0, 1.0], [1, 2], "sample_index"),
            "weights": ([0.5, 0.5], [2], f"bohr^{width}"),
        }
        if kind == "natural_ias":
            cases["normal"] = (normal*4, [2, 2, dims], "dimensionless")
        for name, (data, shape, unit) in cases.items():
            ref = f"{kind}.{name}"
            arrays[ref] = rio.inline_array(data, shape, unit)
            refs[name] = ref
        field = f"{kind}.density"
        unit = f"electron/bohr^{dims}"
        arrays[field] = rio.inline_array([1.0]*4, [2, 2], unit)
        quantities[field] = {"status": "available", "unit": unit, "array": field}
        objects.append({"id": kind, "kind": kind, "space_dimension": dims, "patches": [{
            "id": "translation", "arrays": refs, "parameter_units": ["bohr"]*width,
            "fields": {"density": field}, "orientation": "columns are chart frame directions",
        }]})
    return {
        "schema": "aim.result.v1",
        "provenance": {
            "input_sha256": hashlib.sha256(f"unit-density translation {dimension}D".encode()).hexdigest(),
            "producer": {"name": "natural-geometry analytic fixture", "version": "1"},
        },
        "selection": {
            "field": "analytic unit-density translation", "selector": "all sampled patches",
            "frame": {"id": "cartesian_common_time"}, "units": {"coordinate": "bohr", "time": "atomic_time"},
        },
        "quantities": quantities,
        "arrays": arrays,
        "metadata": {"natural_geometry": {"schema": geo.GEOMETRY_SCHEMA, "objects": objects}},
    }


class GeometryIOTest(unittest.TestCase):
    def test_restore_json_and_hdf5(self):
        for dimension in (3, 9):
            with self.subTest(dimension=dimension), tempfile.TemporaryDirectory() as temp:
                root = Path(temp)
                document = fixture(dimension)
                geo.write_natural_geometry(document, root / "geometry.json")
                self.assertEqual(geo.read_natural_geometry(root / "geometry.json"), document)
                try:
                    import h5py  # noqa: F401
                except ImportError:
                    self.skipTest("optional h5py dependency unavailable")
                packed = geo.write_natural_geometry(document, root / "packed.json", hdf5_name="geometry.h5")
                self.assertEqual(geo.read_natural_geometry(root / "packed.json"), document)
                self.assertEqual(packed["arrays"]["natural_ias.frame"]["storage"]["dataset"],
                                 "/arrays/natural_ias.frame")

    def test_rejects_inconsistent_chart(self):
        doc = fixture()
        doc["arrays"]["natural_ias.time"] = rio.inline_array([2.0, 1.0], [2], "atomic_time")
        with self.assertRaisesRegex(rio.ResultFormatError, "strictly increasing"):
            geo.validate_natural_geometry(doc)
        doc = fixture()
        doc["arrays"]["natural_ias.cells"] = rio.inline_array([0.0, 2.0], [1, 2], "sample_index")
        with self.assertRaisesRegex(rio.ResultFormatError, "within the patch"):
            geo.validate_natural_geometry(doc)
        doc = fixture()
        doc["arrays"]["natural_ias.frame"] = rio.inline_array([1.0]*9, [1, 3, 3], "dimensionless")
        with self.assertRaisesRegex(rio.ResultFormatError, "frame must have shape"):
            geo.validate_natural_geometry(doc)
