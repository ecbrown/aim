#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Serialize an audited cavity balance in the AIM result envelope."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

from aim_result_io import SCHEMA_ID, inline_array, write_json


CHANNELS = ("energy", "rest_subtracted_energy", "c_pz")
FACES = ("top_including_sweep", "floor", "cylinder")
SECTORS = ("matter", "field", "combined")


def make_result(path):
    contents = path.read_bytes()
    data = json.loads(contents)
    channels = data["channels"]
    if set(channels) != set(CHANNELS):
        raise ValueError("expected energy, rest-subtracted energy and c p_z ledgers")
    quantities = {}
    arrays = {}
    for sector in SECTORS:
        name = f"{sector}_face_flux"
        values = [channels[channel][f"{sector}_faces_Ha"][face]
                  for channel in CHANNELS for face in FACES]
        arrays[name] = inline_array(values, [len(CHANNELS), len(FACES)], "hartree")
        quantities[name] = {"status": "available", "array": name, "unit": "hartree"}
    for channel, row in channels.items():
        for name, value in row.items():
            if name.endswith("_Ha") and not name.endswith("_faces_Ha"):
                quantities[f"{channel}.{name[:-3]}"] = {
                    "status": "available", "unit": "hartree", "value": value,
                }
    if "actions_Ha_au" in data:
        actions = data["actions_Ha_au"]
        terms = {**{f"dirac.{key}": value for key, value in actions["dirac"].items()},
                 **{key: value for key, value in actions.items() if key != "dirac"}}
        for name, value in terms.items():
            quantities[f"action.{name}"] = {
                "status": "available", "unit": "hartree*atomic_time", "value": value,
            }
    return {
        "schema": SCHEMA_ID,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": {
            "input_uri": str(path), "input_sha256": sha256(contents).hexdigest(),
            "producer": {"name": "pack_cavity_balance", "version": "1",
                         "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest()},
        },
        "selection": {
            "field": "J_e^0",
            "selector": "Spatial zero flux of the electron density gradient within a finite cylinder",
            "frame": {"id": "clamped_nuclear_frame",
                      "description": "Fixed internuclear z-axis and physical time t with x^0=ct."},
            "units": {"coordinates": "bohr", "time": "atomic_time", "energy": "hartree"},
        },
        "quantities": quantities,
        "arrays": arrays,
        "metadata": {
            "scope": data["scope"], "external_electrostatic_source": data["external_electrostatic_source"],
            "retained_transverse_modes": data.get("retained_transverse_modes", 1),
            "boundary_sign": data["boundary_sign"], "channel_order": list(CHANNELS), "face_order": list(FACES),
            "time_start_au": data["time_start_au"], "time_end_au": data["time_end_au"],
            "matter": data["matter"], "field": data["field"],
            "orbital_trajectory_sha256": data["orbital_trajectory_sha256"],
            "matter_time_rule": data["matter_time_rule"], "field_time_rule": data["field_time_rule"],
            "relative_field_residual": {name: row["field_residual_relative_to_absolute_ledger_Ha_per_Ha"]
                                        for name, row in channels.items()},
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_json(make_result(args.input), args.output)


if __name__ == "__main__":
    main()
