#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Package molecular-stress and strong-divergence results for one worldtube."""

from datetime import datetime, timezone
from hashlib import sha256
import argparse
import json
import math
from pathlib import Path

from aim_result_io import SCHEMA_ID, inline_array, write_json


ENERGY_TERMS = ("bulk_initial_Ha", "bulk_final_Ha", "bulk_delta_Ha", "moving_top_Ha",
                "fixed_bottom_Ha", "fixed_cylinder_Ha", "external_lorentz_source_Ha",
                "raw_balance_residual_Ha")
REST_TERMS = ("initial", "final", "delta", "moving_top", "fixed_bottom", "fixed_cylinder",
              "external_lorentz_source", "raw_residual")
NUMBER_TERMS = tuple(term for term in REST_TERMS if term != "external_lorentz_source")
STRONG_TERMS = ("number_residual", "full_energy_residual", "rest_energy_subtracted_residual",
                "c_times_axial_momentum_residual", "c_times_axial_momentum_source")


def check_balance(delta, sides, source, raw):
    if abs(math.fsum((delta, *sides, -source, -raw))) > 5e-11:
        raise ValueError("stored boundary terms do not recover their reported residual")


def make_result(boundary_path, volume_path):
    boundary_bytes, volume_bytes = boundary_path.read_bytes(), volume_path.read_bytes()
    boundary, volume = json.loads(boundary_bytes), json.loads(volume_bytes)
    state = boundary["state"]
    geometry = {"basis_order": "basis", "gap_hartree": "gap_au", "bottom_z_bohr": "floor_z_bohr",
                "time_start_au": "time_start_au", "time_span_au": "time_span_au",
                "radius_bohr": "radius_bohr", "c_au": "c_au", "R_bohr": "R_bohr",
                "proton_rms_fm": "proton_rms_fm", "phase_sign": "phase_sign"}
    for name, volume_name in geometry.items():
        if not math.isclose(state[name], volume[volume_name], rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError(f"boundary and volume configurations differ in {name}")

    rows = boundary["results"]
    volume_panels = {row["radial_panels"]: row for row in volume["results"]}
    common = [
        (name, row) for name, row in rows.items()
        if row["radial_panels"] in volume_panels
        and row["space_gauss_order"] == volume["space_gauss_order"]
        and row["time_gauss_order"] == volume["time_gauss_order"]
        and math.isclose(row["panel_max_width_bohr"],
                         volume_panels[row["radial_panels"]]["panel_max_width_bohr"],
                         rel_tol=1e-12, abs_tol=0)
    ]
    if not common:
        raise ValueError("no matching boundary and volume quadrature specifications")
    side_name, side = max(common, key=lambda item: item[1]["radial_panels"])
    strong = volume_panels[side["radial_panels"]]

    result = {
        "schema": SCHEMA_ID,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": {
            "input_uri": str(boundary_path),
            "input_sha256": sha256(boundary_bytes).hexdigest(),
            "producer": {"name": "pack_worldtube_result", "version": "1",
                         "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest()},
        },
        "selection": {
            "field": "J_e^0",
            "selector": "spatial zero-flux surface of grad J_e^0, inside a bounded cylinder",
            "frame": {"id": "clamped_nuclear_frame",
                      "description": "Fixed internuclear axis z; physical time t; x^0=ct."},
            "units": {"coordinates": "bohr", "time": "atomic_time", "energy": "hartree"},
        },
        "quantities": {},
        "arrays": {},
        "metadata": {
            "scope": boundary["scope"], "state": state, "boundary_rule_order": list(rows),
            "boundary_energy_terms": list(ENERGY_TERMS), "boundary_number_terms": list(NUMBER_TERMS),
            "boundary_reduced_energy_terms": list(REST_TERMS), "strong_balance_columns": list(STRONG_TERMS),
            "matching_boundary_rule": side_name, "matching_radial_panels": side["radial_panels"],
            "matching_space_gauss_order": volume["space_gauss_order"],
            "matching_time_gauss_order": volume["time_gauss_order"],
            "volume_uri": str(volume_path), "volume_sha256": sha256(volume_bytes).hexdigest(),
        },
    }

    def save(name, values, width, unit):
        result["arrays"][name] = inline_array(values, [len(rows), width], unit)
        result["quantities"][name] = {"status": "available", "array": name, "unit": unit}

    for row in rows.values():
        for i in (0, 1):
            check_balance(row[ENERGY_TERMS[2]][i], [row[k][i] for k in ENERGY_TERMS[3:6]],
                          row[ENERGY_TERMS[6]][i], row[ENERGY_TERMS[7]][i])
        number, remainder = row["number_ledger"], row["rest_subtracted_energy_ledger"]
        check_balance(number["delta"], [number[k] for k in NUMBER_TERMS[3:6]], 0.0, number["raw_residual"])
        check_balance(remainder["delta"], [remainder[k] for k in REST_TERMS[3:6]],
                      remainder["external_lorentz_source"], remainder["raw_residual"])

    for i, name in enumerate(("energy_boundary", "c_times_axial_momentum_boundary")):
        save(name, [row[k][i] for row in rows.values() for k in ENERGY_TERMS], len(ENERGY_TERMS), "hartree")
    save("number_boundary", [row["number_ledger"][k] for row in rows.values() for k in NUMBER_TERMS],
         len(NUMBER_TERMS), "electron")
    save("rest_subtracted_boundary",
         [row["rest_subtracted_energy_ledger"][k] for row in rows.values() for k in REST_TERMS],
         len(REST_TERMS), "hartree")
    boundary_at_match = (side["number_ledger"]["raw_residual"], side["raw_balance_residual_Ha"][0],
                         side["rest_subtracted_energy_ledger"]["raw_residual"],
                         side["raw_balance_residual_Ha"][1], side["external_lorentz_source_Ha"][1])
    for name, side_value in zip(STRONG_TERMS, boundary_at_match, strict=True):
        value = strong[name]
        unit = "electron" if name == "number_residual" else "hartree"
        result["quantities"][f"volume_{name}"] = {"status": "available", "unit": unit, "value": value}
        result["quantities"][f"volume_minus_boundary_{name}"] = {
            "status": "available", "unit": unit, "value": value - side_value,
        }
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("boundary", type=Path)
    cli.add_argument("volume", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    write_json(make_result(args.boundary, args.volume), args.output)


if __name__ == "__main__":
    main()
