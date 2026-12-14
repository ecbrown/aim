#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Build the local, reviewable DIRAC Zoo index and its WFX/AIM data archive."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile


ELEMENTS = (
    "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta",
    "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh",
    "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
)


DIRAC_CITATION = "https://doi.org/10.1063/5.0004844"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git_revision(directory):
    """Return the committed revision of a checkout, when one is available."""
    if not directory:
        return None
    try:
        completed = subprocess.run(
            ["git", "-C", str(directory), "rev-parse", "--verify", "HEAD"],
            check=True, capture_output=True, text=True, timeout=5,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    revision = completed.stdout.strip()
    return revision or None


def resolve_dirac_license(directory):
    """Find the upstream license file without changing or copying the checkout."""
    if not directory:
        return None
    for name in ("LICENSE", "LICENSE.txt", "COPYING", "COPYING.txt"):
        candidate = directory / name
        if candidate.is_file():
            return candidate
    return None


def sanitize_replay_result(result, wfx_member):
    """Make a replay record usable after the workstation paths disappear."""
    sanitized = dict(result)
    sanitized["wfx"] = wfx_member
    sanitized["aim_library"] = "libaim"
    return sanitized


def molecule_label(row):
    ref = row.get("molecule_reference") or row.get("molecule") or row.get("input_reference") or "unresolved"
    stem = Path(ref).stem
    if stem.startswith("X2.1s1p1d.asd"):
        return "X₂ model, symmetry setting 1"
    if stem.startswith("X2.1s1p1d.D2h"):
        return "X₂ model, symmetry setting 2"
    if stem.casefold() == "o2":
        return "O₂"
    if stem.casefold() == "cuh":
        return "CuH"
    return stem.replace("_", " ")


def cp_records(topology):
    labels = {-3: "attractor", -1: "bond", 1: "ring", 3: "cage"}
    records = []
    for row in topology.get("critical_points_flat14", []):
        signature = int(round(row[11])) if len(row) > 11 else 0
        records.append({
            "xyz_bohr": [float(row[0]), float(row[1]), float(row[2])],
            "density": float(row[3]),
            "rank": int(round(row[10])) if len(row) > 10 else None,
            "signature": signature,
            "type": labels.get(signature, "other"),
        })
    return records


def basin_records(integration):
    records = []
    for i, basin in enumerate(integration.get("basins", []), start=1):
        records.append({
            "index": i,
            "center_bohr": basin.get("center_bohr"),
            "population_e": basin.get("population_e"),
            "charge_e": basin.get("charge_e"),
            "dipole_e_bohr": basin.get("dipole_e_bohr"),
            "G_hartree": basin.get("G_hartree"),
            "K_hartree": basin.get("K_hartree"),
            "L_hartree": basin.get("L_hartree"),
            "angular_error_e": basin.get("angular_error_e"),
            "radial_error_e": basin.get("radial_error_e"),
            "radial_error_L_hartree": basin.get("radial_error_L_hartree"),
            "rays": basin.get("rays"),
            "converged": basin.get("converged"),
        })
    return records


def topology_summary(result):
    topology = result.get("topology") or {}
    counts = topology.get("counts_nbrc") or []
    critical_points = cp_records(topology)
    return {
        "status": topology.get("status"),
        "search_flags": topology.get("search_flags"),
        "counts_nbrc": counts,
        "euler": topology.get("euler"),
        "failed_local_tests": topology.get("failed_local_tests"),
        "density_floor": topology.get("density_floor"),
        "requested_box_margin_bohr": topology.get("requested_box_margin_bohr"),
        "sampled_box_face_density_max": topology.get("sampled_box_face_density_max"),
        "critical_points": critical_points,
        "bond_cp_densities_e_bohr3": [
            point["density"] for point in critical_points if point["type"] == "bond"
        ],
        "bond_paths": topology.get("bond_paths", []),
    }


def replay_index(library_root):
    by_wfx = {}
    object_root = library_root / "objects"
    if not object_root.is_dir():
        return by_wfx
    for directory in sorted(path for path in object_root.iterdir() if path.is_dir()):
        main_path = directory / "result.json"
        if not main_path.is_file():
            continue
        main = read_json(main_path)
        wfx_hash = main.get("wfx_sha256")
        if not wfx_hash or main.get("library_sha256") != library_root.name:
            continue
        entry = by_wfx.setdefault(wfx_hash, {"main": None, "alternatives": []})
        if main.get("basin_integration") is not None:
            entry["main"] = (directory, main_path, main)
        for topology_path in sorted(directory.rglob("topology.json")):
            if topology_path.parent == directory:
                continue
            alternative = read_json(topology_path)
            if alternative.get("wfx_sha256") != wfx_hash:
                continue
            if topology_path.parent.name == "result.json" and topology_path.parent.is_dir():
                package_dir = topology_path.parent.parent
            else:
                package_dir = topology_path.parent
            entry["alternatives"].append((package_dir, topology_path, alternative))
    return by_wfx


def resolve_wfx(campaign, case_id, export):
    for source in (campaign / "wfx" / case_id / "DIRAC.wfx",
                   campaign / "native" / case_id / "DIRAC.wfx"):
        if source.is_file():
            return source
    if export:
        for name in export.get("files", []):
            if Path(name).name.casefold().endswith(".wfx"):
                for base in (campaign, campaign.parent):
                    source = base / name
                    if source.is_file():
                        return source
    return None


def write_bundle(campaign, dirac_source, library_hash, output, inventory, native_runs, exports, analyses):
    output = output.resolve()
    if output.exists():
        shutil.rmtree(output)
    output.mkdir(parents=True)
    archive_path = output.parent / "dirac-zoo-data.zip"
    if archive_path.exists():
        archive_path.unlink()

    cases = []
    archive_entries = []
    wfx_by_case = {}

    def stage_aim_manifest(member, source_path, wfx_member,
                           replay_result_sha256, replay_result_uri):
        record = read_json(source_path)
        provenance = record.get("provenance")
        if isinstance(provenance, dict):
            provenance["input_uri"] = wfx_member
        metadata = record.setdefault("metadata", {})
        if not isinstance(metadata, dict):
            metadata = {}
            record["metadata"] = metadata
        if "wfx" in metadata:
            metadata["wfx"] = wfx_member
        if "aim_library" in metadata:
            metadata["aim_library"] = "libaim"
        metadata["replay_result_sha256"] = replay_result_sha256
        metadata["replay_result_uri"] = replay_result_uri
        for array in record.get("arrays", {}).values():
            storage = array.get("storage", {})
            if storage.get("format") == "hdf5":
                storage["file"] = "aim.h5"
        staged = output / member
        staged.parent.mkdir(parents=True, exist_ok=True)
        staged.write_text(json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                          encoding="utf-8")
        archive_entries.append((member, staged))

    dirac_source_revision = git_revision(dirac_source)
    dirac_license = resolve_dirac_license(dirac_source)
    dirac_license_member = "licenses/DIRAC-LICENSE" if dirac_license else "licenses/DIRAC-NOTICE.txt"
    if dirac_license:
        archive_entries.append((dirac_license_member, dirac_license))
    else:
        notice = output / dirac_license_member
        notice.parent.mkdir(parents=True, exist_ok=True)
        checkout_revision = dirac_source_revision or "unresolved"
        if dirac_source:
            notice_intro = "The supplied DIRAC checkout did not contain a root LICENSE or COPYING file.\n"
        else:
            notice_intro = "No DIRAC checkout was supplied, so its upstream license was not bundled.\n"
        notice.write_text(
            notice_intro +
            f"Checkout revision: {checkout_revision}\n"
            "When a checkout is supplied, the upstream license must be read from LICENSE in that exact checkout.\n",
            encoding="utf-8",
        )
        archive_entries.append((dirac_license_member, notice))

    for row in sorted(inventory, key=lambda item: str(item.get("case", ""))):
        case_id = str(row.get("case", "")).zfill(3)
        export = exports.get(case_id)
        wfx_path = resolve_wfx(campaign, case_id, export)
        wfx_info = None
        if wfx_path:
            wfx_hash = digest(wfx_path)
            wfx_member = f"wfx/{wfx_hash}.wfx"
            wfx_info = {
                "status": "exported",
                "sha256": wfx_hash,
                "electrons": (export or {}).get("wfx_electrons"),
                "bytes": wfx_path.stat().st_size,
                "archive_member": wfx_member,
            }
            wfx_by_case[case_id] = wfx_path
            archive_entries.append((wfx_member, wfx_path))
        elif export:
            wfx_info = {"status": export.get("status", "not_exported"), "sha256": export.get("wfx_sha256")}
        else:
            wfx_info = {"status": "not_exported"}

        current = None
        alternatives = []
        if wfx_info.get("sha256") in analyses:
            current = analyses[wfx_info["sha256"]].get("main")
            alternatives = analyses[wfx_info["sha256"]].get("alternatives", [])

        executed_input_member = None
        executed_input_sha256 = None
        if wfx_path:
            executed_input = wfx_path.parent / "aim.inp"
            if executed_input.is_file():
                executed_input_member = f"cases/{case_id}/executed/aim.inp"
                executed_input_sha256 = digest(executed_input)
                archive_entries.append((executed_input_member, executed_input))

        analysis_info = None
        source_names = []
        if current:
            object_dir, result_path, result = current
            integration = result.get("basin_integration") or {}
            integration_complete = (
                integration.get("status") == 0
                and integration.get("flags", 0) == 0
                and integration.get("n_unconverged", 0) == 0
                and all(basin.get("converged") is True for basin in integration.get("basins", []))
            )
            analysis_status = "integrated" if integration_complete else "integration_warning"
            archive_base = f"cases/{case_id}"
            result_member = f"{archive_base}/result.json"
            wfx_member = wfx_info.get("archive_member") or f"wfx/{result.get('wfx_sha256', 'unavailable')}.wfx"
            sanitized_result = sanitize_replay_result(result, wfx_member)
            staged_result = output / result_member
            staged_result.parent.mkdir(parents=True, exist_ok=True)
            staged_result.write_text(json.dumps(sanitized_result, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                                     encoding="utf-8")
            replay_result_sha256 = digest(staged_result)
            archive_entries.append((result_member, staged_result))
            aim_json = object_dir / "aim.json"
            aim_h5 = object_dir / "aim.h5"
            aim_json_member = f"{archive_base}/aim.json" if aim_json.is_file() else None
            aim_h5_member = f"{archive_base}/aim.h5" if aim_h5.is_file() else None
            if aim_json_member:
                stage_aim_manifest(aim_json_member, aim_json, wfx_member,
                                   replay_result_sha256, result_member)
            if aim_h5_member:
                archive_entries.append((aim_h5_member, aim_h5))
            archive_members = {
                "replay_json": result_member,
                "aim_json": aim_json_member,
                "aim_hdf5": aim_h5_member,
            }
            if executed_input_member:
                archive_members["executed_input"] = executed_input_member
            analysis_info = {
                "status": analysis_status,
                "hamiltonian": result.get("hamiltonian"),
                "density": result.get("density"),
                "electron_count": result.get("n_electrons"),
                "wfx_electrons": result.get("wfx_electrons"),
                "nuclear_charges": result.get("nuclear_charges", []),
                "coordinates_bohr": result.get("coordinates_bohr", []),
                "n_raw_primitives": result.get("n_raw_primitives"),
                "probe_max_abs_delta": result.get("probe_max_abs_delta"),
                "topology": topology_summary(result),
                "basins": basin_records(integration),
                "basin_status": integration.get("status"),
                "basin_flags": integration.get("flags"),
                "population_sum_e": integration.get("population_sum_e"),
                "expected_e": integration.get("expected_e"),
                "raw_closure_e": integration.get("raw_closure_e"),
                "raw_sum_L_hartree": integration.get("raw_sum_L_hartree"),
                "wall_s": result.get("wall_s"),
                "library_sha256": result.get("library_sha256"),
                "library_workers": result.get("aim_worker_ceiling"),
                "archive_members": archive_members,
            }
            if executed_input_sha256:
                analysis_info["executed_input_sha256"] = executed_input_sha256
            for index, (package_dir, topology_path, alternative) in enumerate(alternatives, start=1):
                alt_name = (f"{archive_base}/topology-{index:02d}"
                            f"-rho-{alternative.get('topology', {}).get('density_floor', 'unknown')}"
                            f"-box-{alternative.get('topology', {}).get('requested_box_margin_bohr', 'default')}")
                alt_result_member = f"{alt_name}/topology.json"
                sanitized_alternative = sanitize_replay_result(alternative, wfx_member)
                staged_alternative = output / alt_result_member
                staged_alternative.parent.mkdir(parents=True, exist_ok=True)
                staged_alternative.write_text(
                    json.dumps(sanitized_alternative, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8",
                )
                alternative_sha256 = digest(staged_alternative)
                archive_entries.append((alt_result_member, staged_alternative))
                alt_aim_json = package_dir / "aim.json"
                alt_aim_h5 = package_dir / "aim.h5"
                if not alt_aim_json.is_file():
                    alt_aim_json = next(iter(sorted(package_dir.glob("topology-rho-*.json"))), alt_aim_json)
                if not alt_aim_h5.is_file():
                    alt_aim_h5 = next(iter(sorted(package_dir.glob("topology-rho-*.h5"))), alt_aim_h5)
                alt_aim_json_member = f"{alt_name}/aim.json" if alt_aim_json.is_file() else None
                alt_aim_h5_member = f"{alt_name}/aim.h5" if alt_aim_h5.is_file() else None
                if alt_aim_json_member:
                    stage_aim_manifest(alt_aim_json_member, alt_aim_json, wfx_member,
                                       alternative_sha256, alt_result_member)
                if alt_aim_h5_member:
                    archive_entries.append((alt_aim_h5_member, alt_aim_h5))
                alt_topology = alternative.get("topology") or {}
                alt_archive_members = {
                    "topology_json": alt_result_member,
                    "aim_json": alt_aim_json_member,
                    "aim_hdf5": alt_aim_h5_member,
                }
                analysis_info.setdefault("topology_alternatives", []).append({
                    "topology": topology_summary(alternative),
                    "archive_members": alt_archive_members,
                })

        if executed_input_member:
            wfx_info["executed_input"] = {
                "archive_member": executed_input_member,
                "sha256": executed_input_sha256,
            }

        native = native_runs.get(case_id)
        source = row.get("source")
        input_file = row.get("input")
        molecule_file = row.get("molecule")
        if dirac_source and input_file:
            for source_path, kind in ((dirac_source / input_file, "input"),
                                      (dirac_source / molecule_file if molecule_file else None, "molecule")):
                if source_path and source_path.is_file():
                    member = f"cases/{case_id}/source/{kind}-{source_path.name}"
                    archive_entries.append((member, source_path))
                    source_names.append(member)
        if row.get("molecule_text"):
            name = Path(row.get("molecule_reference") or f"{case_id}.xyz").name
            member = f"cases/{case_id}/source/molecule-{name}"
            generated_path = output / member
            generated_path.parent.mkdir(parents=True, exist_ok=True)
            generated_path.write_text(row["molecule_text"], encoding="utf-8")
            source_names.append(member)
            archive_entries.append((member, generated_path))

        cases.append({
            "case": case_id,
            "label": molecule_label(row),
            "source": source,
            "input": input_file,
            "molecule": molecule_file,
            "input_reference": row.get("input_reference"),
            "molecule_reference": row.get("molecule_reference"),
            "input_resolution": row.get("input_resolution"),
            "inventory_status": row.get("status"),
            "inventory_reason": row.get("reason"),
            "methods": row.get("methods", []),
            "pam_options": row.get("pam_options", {}),
            "native": {
                "status": native.get("status") if native else "not_run",
                "hamiltonian": native.get("model_hamiltonian") if native else None,
                "density": native.get("analysed_density") if native else None,
                "wall_s": native.get("wall_s") if native else None,
            },
            "wfx": wfx_info,
            "analysis": analysis_info,
            "source_archive_members": source_names,
        })

    manifest = {
        "schema": "aim.dirac-zoo.v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "campaign_source": "DIRAC tutorial and test inventory",
        "dirac_source_revision": dirac_source_revision,
        "dirac_citation": DIRAC_CITATION,
        "dirac_license_archive_member": dirac_license_member,
        "dirac_license_scope": (
            "Upstream DIRAC checkout license only; campaign inputs and dependencies are not certified here."
        ),
        "analysis_library_sha256": library_hash,
        "case_count": len(cases),
        "cases": cases,
        "data_bundle": "dirac-zoo-data.zip",
    }
    manifest_path = output / "cases.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                             encoding="utf-8")

    lines = [f"DIRAC Zoo case index ({len(cases)} cases)",
             f"DIRAC source revision: {dirac_source_revision or 'unresolved'}",
             f"DIRAC citation: {DIRAC_CITATION}",
             f"DIRAC license archive member: {dirac_license_member}",
             "DIRAC license scope: upstream checkout only; campaign inputs and dependencies are not certified.",
             f"AIM replay library SHA-256: {library_hash}",
             "Values are raw outputs. Search flags and unrun cases are retained.", ""]
    for case in cases:
        analysis = case.get("analysis") or {}
        top = analysis.get("topology") or {}
        basins = analysis.get("basins") or []
        status = analysis.get("status", "no current-library AIM replay")
        row = f"{case['case']}  {case['label']}  | inventory={case['inventory_status']} | WFX={case['wfx']['status']} | AIM={status}"
        if top:
            row += (
                f" | N/B/R/C={top.get('counts_nbrc')} | Euler={top.get('euler')}"
                f" | topology_status={top.get('status')} | topology_flags={top.get('search_flags')}"
                f" | basin_status={analysis.get('basin_status')} | basin_flags={analysis.get('basin_flags')}"
            )
        lines.append(row)
        if case.get("source"):
            lines.append(f"  Source: {case['source']}")
        if case.get("input"):
            lines.append(f"  Source input: {case['input']}")
        if case.get("molecule"):
            lines.append(f"  Molecule geometry: {case['molecule']}")
        executed = (case.get("wfx") or {}).get("executed_input")
        if executed:
            lines.append(
                f"  Effective DIRAC WFX-export deck: {executed.get('archive_member')} "
                f"(SHA-256 {executed.get('sha256')})"
            )
        if analysis:
            lines.append(f"  Density: {analysis.get('density')} | electrons={analysis.get('electron_count')} | raw closure={analysis.get('raw_closure_e')} e")
            for basin in basins:
                lines.append(f"  Basin {basin['index']}: N={basin['population_e']} e, charge={basin['charge_e']} e, G={basin['G_hartree']} Ha, K={basin['K_hartree']} Ha, L={basin['L_hartree']} Ha")
            for index, alternative in enumerate(analysis.get("topology_alternatives", []), start=1):
                alternative_topology = alternative.get("topology") or {}
                alternative_members = alternative.get("archive_members") or {}
                counts = alternative_topology.get("counts_nbrc")
                bond_paths = len(alternative_topology.get("bond_paths") or [])
                alternative_line = (
                    f"  Topology alternative {index}: N/B/R/C={counts} | "
                    f"Euler={alternative_topology.get('euler')} | "
                    f"bond_paths={bond_paths} | "
                    f"density_floor={alternative_topology.get('density_floor')} | "
                    f"box_margin={alternative_topology.get('requested_box_margin_bohr')} | "
                    f"topology_status={alternative_topology.get('status')} | "
                    f"topology_flags={alternative_topology.get('search_flags')} | "
                    f"replay={alternative_members.get('topology_json')}"
                )
                bond_cp_densities = alternative_topology.get("bond_cp_densities_e_bohr3") or []
                if bond_cp_densities:
                    formatted = ", ".join(str(value) for value in bond_cp_densities)
                    alternative_line += f" | bond_cp_density={formatted} e/bohr^3"
                lines.append(alternative_line)
        if case.get("input_resolution"):
            lines.append(f"  Input resolution: {case['input_resolution']}")
        lines.append("")
    text_path = output / "cases.txt"
    text_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=2) as archive:
        archive.write(manifest_path, "cases.json")
        archive.write(text_path, "cases.txt")
        seen = set()
        for member, source_path in archive_entries:
            if not source_path.is_file():
                continue
            if member in seen:
                continue
            archive.write(source_path, member)
            seen.add(member)

    return manifest_path, text_path, archive_path, cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path, help="DIRAC example campaign build directory")
    parser.add_argument("--dirac-source", type=Path, help="DIRAC checkout containing the source decks and geometries")
    parser.add_argument("--library-hash", required=True, help="SHA-256 of the selected libaim build")
    parser.add_argument("--output", type=Path, required=True, help="directory for cases.json and cases.txt")
    args = parser.parse_args()
    campaign = args.campaign.resolve(strict=True)
    inventory = read_json(campaign / "inventory.json")
    report = read_json(campaign / "report.json") if (campaign / "report.json").is_file() else {}
    native_runs = {str(item.get("case", "")).zfill(3): item
                   for item in report.get("modes", {}).get("native", {}).get("runs", [])}
    exports = {}
    wfx_dir = campaign / "wfx"
    if wfx_dir.is_dir():
        for directory in wfx_dir.iterdir():
            result_path = directory / "result.json"
            if directory.is_dir() and result_path.is_file():
                result = read_json(result_path)
                exports[str(result.get("case", directory.name)).zfill(3)] = result
    analyses = replay_index(campaign / "wfx-aim" / args.library_hash)
    manifest_path, text_path, archive_path, cases = write_bundle(
        campaign, args.dirac_source.resolve() if args.dirac_source else None,
        args.library_hash, args.output, inventory, native_runs, exports, analyses)
    print(f"indexed {len(cases)} cases")
    print(f"JSON: {manifest_path}")
    print(f"text: {text_path}")
    print(f"WFX and AIM archive: {archive_path} ({archive_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
