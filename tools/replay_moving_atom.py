#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Replay the signed balances from a moving H2+ patch archive."""

import argparse
import csv
import hashlib
import json
from math import fsum, isclose
from pathlib import Path


FORMAT = "aim.moving_atom_archive.v1"
FACES = ("top_including_sweep", "floor", "cylinder")
HA_REMAINDER_TOLERANCE = 2e-12


def check_close(label, actual, expected, tolerance=HA_REMAINDER_TOLERANCE):
    if not isclose(actual, expected, rel_tol=0.0, abs_tol=tolerance):
        raise ValueError(f"{label} differs from the archive: {actual:.17g} vs {expected:.17g}")


def read_archive(manifest_path):
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema", manifest.get("format")) != FORMAT:
        raise ValueError(f"expected manifest schema {FORMAT}")
    root = manifest_path.resolve().parent
    paths = {}
    hashes = {}
    for role, item in manifest["files"].items():
        relative_path = Path(item["path"])
        path = (root / relative_path).resolve()
        if relative_path.is_absolute() or root not in path.parents:
            raise ValueError(f"{role} path leaves the archive")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != item["sha256"]:
            raise ValueError(f"{role} SHA-256 mismatch")
        paths[role] = path
        hashes[role] = item["sha256"]
    return paths, hashes


def check_common_patch(matter, transverse, grounded, conditional, reference, paths, hashes):
    trajectory = hashes["trajectory"]
    response = hashes["response"]
    bindings = (
        ("matter trajectory", matter["trajectory_sha256"], trajectory),
        ("matter response", matter["response_replay"]["coefficients_sha256"], response),
        ("matter scalar field", matter["static_scalar_projection"]["coefficients_sha256"], hashes["scalar"]),
        ("grounded trajectory", grounded["trajectory_sha256"], trajectory),
        ("grounded response", grounded["response_sha256"], response),
        ("grounded harmonics", grounded["harmonics_sha256"], hashes["harmonics"]),
        ("conditional trajectory", conditional["inputs"]["trajectory_sha256"], trajectory),
        ("conditional response", conditional["inputs"]["response_sha256"], response),
        ("conditional matter", conditional["inputs"]["ward_reference_sha256"], hashes["matter"]),
        ("reference trajectory", reference["trajectory_sha256"], trajectory),
        ("reference response", reference["response_sha256"], response),
    )
    for label, declared, archived in bindings:
        if declared != archived:
            raise ValueError(f"{label} SHA-256 does not bind to the archived input")
    for role in ("matter", "transverse", "grounded", "conditional", "image_origin"):
        if hashes[role] not in reference["files"].values():
            raise ValueError(f"{role} SHA-256 does not bind to the reference ledger")
    if "conditional_force" in hashes:
        if conditional["inputs"]["force_coefficients_sha256"] != hashes["conditional_force"]:
            raise ValueError("conditional force SHA-256 does not bind to the archived input")

    if "mode_metadata" in hashes and matter["mode_sha256"] != hashes["mode_metadata"]:
        raise ValueError("matter mode metadata SHA-256 does not bind to the archived input")

    with paths["trajectory"].open(encoding="utf-8", newline="") as stream:
        times = [float(row["time_au"]) for row in csv.DictReader(stream)]
    wall = json.loads(paths["wall"].read_text(encoding="utf-8"))
    grid = matter["GL4"]
    g_grid = grounded["moving_maxwell"]["quadrature"]
    c_grid = conditional["quadrature"]
    t_grid = transverse["input"]
    if not times or len(times) != len(wall["rows"]):
        raise ValueError("the saved surface trace and trajectory have different knot counts")
    if any(left >= right for left, right in zip(times, times[1:])):
        raise ValueError("trajectory knots must increase")
    for index, row in enumerate(wall["rows"]):
        check_close(f"surface sample knot {index}", row["time_au"], times[index])
    for label, values in (
        ("knots", [len(times), grid["knots"], grounded["knot_count"], c_grid["knots"], t_grid["knot_count"]]),
        ("radial panels", [grid["radial_panels"], g_grid["patch_radial_panels"], c_grid["radial_panels"],
                           t_grid["radial_panels"]]),
        ("spatial order", [grid["space_order"], g_grid["patch_GL"], c_grid["radial_GL"],
                           c_grid["vertical_GL"], t_grid["space_gauss_order"]]),
        ("time order", [grid["time_order_per_knot_interval"], g_grid["time_GL"],
                        c_grid["time_GL_per_segment"], 4]),
    ):
        if len(set(values)) != 1:
            raise ValueError(f"archived ledgers disagree on {label}: {values}")
    for geometry in (transverse["patch_geometry"], grounded["geometry"], conditional["geometry"]):
        for key in ("radius_bohr", "floor_z_bohr"):
            check_close(key, geometry[key], matter["patch_geometry"][key])
    for name, index in (("initial", 0), ("final", -1)):
        cap = matter["caps"][name]
        check_close(f"{name} cap time", cap["time_au"], times[index])
        samples = wall["rows"][index]["samples"]
        check_close(f"{name} surface axis radius", samples[0]["r"], 0.0)
        check_close(f"{name} surface edge radius", samples[-1]["r"], matter["patch_geometry"]["radius_bohr"])
        check_close(f"{name} surface axis z", samples[0]["z"], cap["axis_z_bohr"])
        check_close(f"{name} surface edge z", samples[-1]["z"], cap["edge_z_bohr"], 1e-9)
        for other in (transverse["caps"][name], conditional["time_samples"][index]):
            for key in ("time_au", "axis_z_bohr", "edge_z_bohr"):
                tolerance = 1e-9 if key == "edge_z_bohr" else HA_REMAINDER_TOLERANCE
                check_close(f"{name} cap {key}", other[key], cap[key], tolerance)
    patch = {
        "time_interval_au": [times[0], times[-1]],
        "knot_count": len(times),
        "radius_bohr": matter["patch_geometry"]["radius_bohr"],
        "floor_z_bohr": matter["patch_geometry"]["floor_z_bohr"],
        "radial_panels": grid["radial_panels"],
        "space_GL": grid["space_order"],
        "time_GL_per_knot_interval": grid["time_order_per_knot_interval"],
        "axis_z_change_bohr": matter["caps"]["final"]["axis_z_bohr"] - matter["caps"]["initial"]["axis_z_bohr"],
        "edge_z_change_bohr": matter["caps"]["final"]["edge_z_bohr"] - matter["caps"]["initial"]["edge_z_bohr"],
    }
    return patch, wall["number_balance"]


def balance(cap, faces, sources):
    return {
        "cap_change": cap,
        "outward_flux": faces,
        "signed_sources": sources,
        "raw_residual": fsum((cap, *faces.values(), *(-source for source in sources.values()))),
    }


def replay_channel(kind, matter, transverse, fields, transverse_caps, speed_of_light, expected):
    longitudinal = fields["longitudinal"]
    mixed = fields["mixed_longitudinal_transverse"]
    if kind == "c_pz":
        axis = "cPz"
        transverse_source = transverse["cPz_source_force"]["projected_8mode_lorentz"]
        long_cap = 0.0
        long_faces = [speed_of_light * longitudinal[f"{face}_cross_traction_Ha_per_bohr"]
                      for face in ("top", "bottom", "cylinder")]
        long_sources = {
            "electron_exchange": -speed_of_light * longitudinal["electron_force_z_Ha_per_bohr"],
            "nuclear_exchange": -speed_of_light * longitudinal["nuclear_force_z_Ha_per_bohr"],
        }
        independent_nuclear_exchange = -long_sources["electron_exchange"]
        mixed_cap = mixed["final_cPz_Ha"] - mixed["initial_cPz_Ha"]
        mixed_sources = {
            "charge_force": -mixed["charge_force_on_matter_cPz_Ha"],
            "longitudinal_current_cross_magnetic_force": -mixed["jL_cross_BT_force_on_matter_cPz_Ha"],
        }
    else:
        axis = "energy"
        transverse_source = transverse["energy_source_work"]["projected_8mode_j_E"]
        long_cap = longitudinal["final_cross_energy_Ha"] - longitudinal["initial_cross_energy_Ha"]
        long_faces = [longitudinal["top_energy_sweep_Ha"], 0.0, 0.0]
        long_sources = {"longitudinal_current_work": -longitudinal["jL_dot_EN_work_Ha"]}
        independent_nuclear_exchange = longitudinal["actual_orbital_current_work_Ha"]
        mixed_cap = mixed["final_cross_energy_Ha"] - mixed["initial_cross_energy_Ha"]
        mixed_sources = {
            "longitudinal_current_work": -mixed["jL_on_ET_work_Ha"],
            "projected_transverse_current_work": -mixed["projected_jT_on_EL_work_Ha"],
            "transverse_current_interpolant_defect_work": -mixed["Hermite_jT_defect_on_EL_work_Ha"],
        }
    exchange = {
        "nuclear_exchange": fsum((matter["Lorentz_source_Ha"], -matter["transverse_Lorentz_source_Ha"],
                                   -matter["conditional_image_source_Ha"])),
        "transverse_exchange": matter["transverse_Lorentz_source_Ha"],
        "conditional_image": matter["conditional_image_source_Ha"],
        "off_shell": matter["offshell_source_Ha"],
    }
    check_close(f"{kind} matter vs. independent nuclear exchange",
                exchange["nuclear_exchange"], independent_nuclear_exchange)
    transverse_cap = (transverse_caps["final"][f"{axis}_Ha"] -
                      transverse_caps["initial"][f"{axis}_Ha"])
    t_faces = transverse[f"{axis}_boundary"]
    sectors = {
        "matter": balance(matter["final_Ha"] - matter["initial_Ha"],
                          dict(zip(FACES, (matter["top_Ha"], matter["floor_Ha"], matter["cylinder_Ha"]))),
                          exchange),
        "transverse": balance(transverse_cap, dict(zip(FACES, (
            fsum((t_faces["top_normal"], t_faces["top_sweep"])), t_faces["bottom"], t_faces["cylinder"]))),
            {"projected_exchange": -transverse_source}),
        "longitudinal_cross": balance(long_cap, dict(zip(FACES, long_faces)), long_sources),
        "mixed_field": balance(mixed_cap, dict(zip(FACES, (
            fsum((mixed[f"top_{axis}_normal_Ha"], mixed[f"top_{axis}_sweep_Ha"])),
            mixed[f"bottom_{axis}_normal_Ha"], mixed[f"cylinder_{axis}_normal_Ha"]))), mixed_sources),
    }
    for name, row in sectors.items():
        check_close(f"{kind} {name} cap", row["cap_change"], expected["cap_changes_Ha"][name])
        check_close(f"{kind} {name} residual", row["raw_residual"], expected["raw_sector_residuals_Ha"][name])
    total = balance(
        fsum(row["cap_change"] for row in sectors.values()),
        {face: fsum(row["outward_flux"][face] for row in sectors.values()) for face in FACES},
        {f"{name}.{source}": value for name, row in sectors.items()
         for source, value in row["signed_sources"].items()},
    )
    for face in FACES:
        check_close(f"{kind} {face} flux", total["outward_flux"][face], expected["lateral_Ha"][face])
    check_close(f"{kind} combined residual", total["raw_residual"],
                expected["combined_residual_after_explicit_sources_Ha"])
    return {"units": "Ha", "sectors": sectors, "total": total}


def replay_contacts(matter, image_origin, speed_of_light, reference):
    components = matter["components"]
    number = {}
    for key in ("initial", "final", "top", "floor", "cylinder"):
        number[key] = (components["energy"][f"{key}_Ha"] -
                       components["rest_subtracted_energy"][f"{key}_Ha"]) / speed_of_light**2
    number_ledger = balance(
        number["final"] - number["initial"],
        dict(zip(FACES, (number["top"], number["floor"], number["cylinder"]))),
        {"continuity": matter["rest_energy_continuity_check"]["signed_number_source"]},
    )
    image = matter["localized_centered_image_energy"]
    centered = balance(
        image["final_Ha"] - image["initial_Ha"],
        dict(zip(FACES, (fsum((image["top_ordinary_Ha"], image["top_sweep_Ha"])),
                         image["floor_Ha"], image["cylinder_Ha"]))),
        {"continuity_times_image_potential": image["signed_probability_source_times_image_potential_Ha"],
         "current_dot_grad_image_potential": image["number_current_dot_grad_U_Ha"]},
    )
    # The center image energy carries one half of the self reaction.
    origin = -0.5 * image_origin["controls"]["axis_center_h_Ha_per_charge"]
    restored = balance(
        fsum((centered["cap_change"], origin * number_ledger["cap_change"])),
        {face: fsum((centered["outward_flux"][face], origin * number_ledger["outward_flux"][face]))
         for face in FACES},
        {**centered["signed_sources"], "continuity_times_origin": origin *
         number_ledger["signed_sources"]["continuity"]},
    )
    for label, row in (("centered", centered), ("uncentered", restored)):
        expected = reference[f"conditional_{label}_face_contact"]
        row["contact"] = -fsum(row["outward_flux"].values())
        check_close(f"{label} scalar contact", row["contact"], expected["total_contact_Ha"])
        check_close(f"{label} scalar contact residual", row["raw_residual"], expected["localized_raw_residual_Ha"],
                    2e-15)
    check_close("electron number residual", number_ledger["raw_residual"],
                reference["conditional_uncentered_face_contact"]["raw_number_residual"], 2e-15)
    return number_ledger, {"units": "Ha", "origin_image_energy": origin, "centered": centered,
                           "uncentered": restored}


def replay_angular(paths, hashes, transverse):
    roles = ("angular_matter", "angular_mixed", "angular_audit", "reference_angular")
    ward, mixed, audit, reference = (json.loads(paths[role].read_text(encoding="utf-8")) for role in roles)
    for label, role in (("matter_ward", "angular_matter"), ("transverse_field", "transverse"),
                        ("mixed_LT", "angular_mixed"), ("mixed_WL_audit", "angular_audit")):
        if reference["input_json_sha256"][label] != hashes[role]:
            raise ValueError(f"angular {role} SHA-256 does not bind to the archived input")
    for label, role in (("trajectory_sha256", "trajectory"), ("response_sha256", "response"),
                        ("harmonics_sha256", "harmonics")):
        if audit["matched_state"][label] != hashes[role]:
            raise ValueError(f"angular audit {label} does not bind to the archived input")
    if not audit["all_pass"]:
        raise ValueError("the archived independent angular audit failed")
    matter = ward["GL8"]["components"]["c_Lz"]
    field = transverse["GL8"]
    mixed_faces = mixed["faces"]
    mixed_sources = mixed["source"]
    sectors = {
        "matter": balance(
            matter["final_Ha_bohr"] - matter["initial_Ha_bohr"],
            dict(zip(FACES, (matter["top_Ha_bohr"], matter["floor_Ha_bohr"], matter["cylinder_Ha_bohr"]))),
            {"actual_transverse_torque": matter["Lorentz_source_Ha_bohr"],
             "off_shell_torque": matter["offshell_source_Ha_bohr"]},
        ),
        "transverse": balance(
            transverse["caps"]["final"]["cLz_Ha_bohr"] - transverse["caps"]["initial"]["cLz_Ha_bohr"],
            dict(zip(FACES, (fsum((field["cLz_boundary"]["top_normal"], field["cLz_boundary"]["top_sweep"])),
                             field["cLz_boundary"]["bottom"], field["cLz_boundary"]["cylinder"]))),
            {"projected_transverse_torque": -field["cLz_source_torque"]["projected_8mode_lorentz"]},
        ),
        "mixed_field": balance(
            mixed["cap"]["final_cLz_Ha_bohr"] - mixed["cap"]["initial_cLz_Ha_bohr"],
            dict(zip(FACES, (fsum((mixed_faces["top_normal_Ha_bohr"], mixed_faces["top_moving_sweep_Ha_bohr"])),
                             mixed_faces["fixed_floor_Ha_bohr"], mixed_faces["fixed_cylinder_Ha_bohr"]))),
            {key: mixed_sources[key] for key in ("electron_charge_term_Ha_bohr",
                                                "nuclear_charge_support_torque_Ha_bohr",
                                                "longitudinal_field_current_term_Ha_bohr")},
        ),
    }
    total = balance(
        fsum(row["cap_change"] for row in sectors.values()),
        {face: fsum(row["outward_flux"][face] for row in sectors.values()) for face in FACES},
        {f"{name}.{source}": value for name, row in sectors.items()
         for source, value in row["signed_sources"].items()},
    )
    cap_and_faces = fsum((total["cap_change"], *total["outward_flux"].values()))
    volume = fsum((matter["direct_volume_divergence_Ha_bohr"],
                   sectors["transverse"]["signed_sources"]["projected_transverse_torque"],
                   mixed["direct_differentiated_stress_volume_checks"][-1]["direct_differentiated_divergence_Ha_bohr"]))
    check_close("angular cap plus faces", cap_and_faces,
                reference["combined_outward_boundary"]["cap_plus_face_raw_Ha_bohr"])
    check_close("angular cap plus faces minus signed sources", total["raw_residual"],
                reference["current_projection_and_source_routes"]["combined_boundary_minus_decomposition_Ha_bohr"])
    check_close("angular cap plus faces minus sector volumes", cap_and_faces - volume,
                reference["raw_volume_and_boundary_checks"]["combined_boundary_minus_volume_Ha_bohr"])
    return {"units": "Ha bohr", "time_GL_per_knot_interval": 8, "sectors": sectors, "total": total,
            "cap_plus_faces": cap_and_faces, "volume_divergence": volume,
            "cap_plus_faces_minus_volume": cap_and_faces - volume}


def check_state_export(paths, hashes):
    export = json.loads(paths["state_export_provenance"].read_text(encoding="utf-8"))
    if export["format"] != "H2P_RELAXED_MOVING_PATCH_STATE_EXPORT_V1":
        raise ValueError("unexpected format for the state export")
    for label, role in (("response_mix_dat", "response"), ("trajectory", "trajectory"), ("saved_wall", "wall"),
                        ("matched_ward", "matter"), ("corrected_harmonics", "harmonics")):
        if export["input_sha256"][label]["sha256"] != hashes[role]:
            raise ValueError(f"state export {role} SHA-256 does not bind to the archived input")
    for label, role in (("mesh.json", "state_mesh"), ("state_coefficients.tsv", "state_coefficients"),
                        ("verification.json", "state_verification"), ("wall_samples.tsv", "state_wall_samples"),
                        ("wall_density_check.json", "state_wall_density_check")):
        if export["artifact_sha256"][label]["sha256"] != hashes[role]:
            raise ValueError(f"state export {role} SHA-256 does not bind to the archived payload")
    wall = json.loads(paths["wall"].read_text(encoding="utf-8"))
    sample_count = sum(len(row["samples"]) for row in wall["rows"])
    audit = json.loads(paths["state_wall_density_check"].read_text(encoding="utf-8"))
    if audit["samples"] != sample_count:
        raise ValueError("state archive audit does not cover all saved surface samples")
    check_close("archived state audit against saved-surface density", audit["max_abs_J0_error"], 0.0)
    return {"checked_wall_samples": sample_count, "recorded_max_abs_J0_roundtrip_error": audit["max_abs_J0_error"]}


def replay(manifest):
    paths, hashes = read_archive(manifest)
    roles = ("matter", "transverse", "grounded", "conditional", "image_origin", "reference_balance")
    matter, transverse, grounded, conditional, image_origin, reference = (
        json.loads(paths[role].read_text(encoding="utf-8")) for role in roles
    )
    patch, wall_number = check_common_patch(matter, transverse, grounded, conditional, reference, paths, hashes)
    for key, value in (("radius_bohr", matter["cavity_geometry"]["radius_bohr"]),
                       ("half_length_bohr", matter["cavity_geometry"]["z_max_bohr"]),
                       ("half_length_bohr", -matter["cavity_geometry"]["z_min_bohr"])):
        check_close(f"image cavity {key}", image_origin["cavity"][key], value)
    channels = {
        kind: replay_channel(kind, matter["GL4"]["components"][kind], transverse["GL4"],
                             grounded["moving_maxwell"], transverse["caps"], grounded["c_au"],
                             reference["channels"][kind])
        for kind in ("energy", "rest_subtracted_energy", "c_pz")
    }
    axial = channels["c_pz"]
    signed_sources = axial["total"]["signed_sources"].copy()
    image_exchange = signed_sources.pop("matter.conditional_image")
    image_flux = conditional["conditional_field_outward_cPz_flux_Ha"]
    axial["including_conditional_traction"] = balance(
        axial["total"]["cap_change"],
        {**axial["total"]["outward_flux"], "conditional_all_faces": image_flux},
        signed_sources,
    )
    expected_axial = reference["channels"]["c_pz"]["including_conditional_traction"]
    check_close("conditional flux plus electron image impulse", fsum((image_flux, image_exchange)),
                expected_axial["conditional_flux_plus_matter_image_force_Ha"], 2e-15)
    check_close("axial residual including conditional traction", axial["including_conditional_traction"]["raw_residual"],
                expected_axial["combined_residual_after_explicit_sources_Ha"])
    number, contacts = replay_contacts(matter["GL4"], image_origin, grounded["c_au"], reference)
    wall_number_ledger = balance(
        wall_number["final_e"] - wall_number["initial_e"],
        dict(zip(FACES, (fsum((wall_number["top_ordinary_outgoing_e"], wall_number["top_sweep_e"])),
                         wall_number["floor_outgoing_e"], wall_number["cylinder_outgoing_e"]))),
        {"continuity": wall_number["direct_integrated_continuity_source_e"]},
    )
    check_close("direct AIM-surface number balance", wall_number_ledger["raw_residual"],
                wall_number["cap_plus_lateral_minus_source_e"], 2e-15)
    if "reference_angular" in paths:
        channels["c_Lz"] = replay_angular(paths, hashes, transverse)
    result = {
        "archive_schema": FORMAT,
        "verified_file_count": len(hashes),
        "scope": "Replay of archived quadratures for the relaxed electron and retained Maxwell sectors, with prescribed nuclei.",
        "sign_convention": "final cap minus initial cap plus relative outward flux minus signed sources",
        "patch": patch,
        "channels": channels,
        "electron_number": {"units": "electrons", **number},
        "direct_wall_electron_number": {
            "units": "electrons",
            "radial_panels": wall_number["radial_panels"],
            "space_GL": wall_number["space_GL"],
            "time_GL_per_knot_interval": wall_number["time_GL"],
            "top_ordinary_outward_number": wall_number["top_ordinary_outgoing_e"],
            "top_sweep_outward_number": wall_number["top_sweep_e"],
            **wall_number_ledger,
        },
        "local_scalar_image_contact": contacts,
    }
    if "state_export_provenance" in paths:
        result["state_export_audit"] = check_state_export(paths, hashes)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(replay(args.manifest), indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"Replay failed: {error}\n")


if __name__ == "__main__":
    main()
