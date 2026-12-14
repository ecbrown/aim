#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Build a geometry and IAS sidecar for an unchanged DIRAC Zoo catalogue."""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile
from zipfile import ZipFile


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def write_json(dest, data):
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=dest.parent, delete=False) as stream:
        temp = Path(stream.name)
        try:
            json.dump(data, stream, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
            stream.write("\n")
            stream.close()
            temp.chmod(0o644)
            temp.replace(dest)
        finally:
            temp.unlink(missing_ok=True)


def write_scene_cache(dest, data):
    rows = []
    for scene in data["cases"]:
        case = scene["case"]
        if not re.fullmatch(r"[0-9]+", case):
            raise ValueError(f"invalid numeric case ID {case!r}")
        row = {
            "case": case,
            "geometry": scene["geometry"],
            "geometry_status": scene["geometry_status"],
            "ias": {**scene["ias"], "patches": []},
            "planes_status": scene["planes_status"],
        }
        if replay := scene["topology_only"]:
            row["topology_status"] = {
                "status": replay["status"],
                "search_flags": replay["topology"]["search_flags"],
                "euler": replay["topology"]["euler"],
            }
        if (scene["topology_only"] or scene["ias"]["patches"] or scene["planes"]
                or scene.get("symmetry_planes") or scene.get("symmetry_plane_families")):
            relative = f"scenes/{case}.json"
            path = dest.parent / relative
            layers = {
                "schema": "aim.dirac-zoo.scene.v1",
                "case": case,
                "catalogue_sha256": data["catalogue_sha256"],
                **{key: scene[key] for key in (
                    "ias", "planes", "planes_status", "topology_only",
                    "sample_provenance", "symmetry_planes", "symmetry_plane_families",
                    "plane_symmetry_annotations",
                ) if key in scene},
            }
            write_json(path, layers)
            row.update(detail_file=relative, detail_sha256=digest(path))
        rows.append(row)
    write_json(dest, {**data, "cases": rows})


def pending_ias(case):
    analysis = case.get("analysis")
    if analysis and analysis.get("status") == "integrated" and len(analysis.get("basins", [])) == 1:
        status = "single_recorded_basin"
        detail = "The recorded partition has one basin and no surface between distinct recorded basins."
    elif analysis:
        status = "mesh_pending"
        detail = "This case has an AIM replay. A numerical interatomic surface mesh is pending."
    elif (case.get("wfx") or {}).get("status") == "exported":
        status = "analysis_pending"
        detail = "This case has an archived WFX. AIM analysis and its interatomic surfaces are pending."
    else:
        status = "no_wavefunction"
        detail = "The catalogue has no archived wavefunction for this case."
    return {"status": status, "detail": detail, "patches": []}


def finite_xyz(coords):
    return (isinstance(coords, list) and len(coords) == 3
            and all(type(x) in (int, float) and math.isfinite(x) for x in coords))


def validate_mesh(case, result):
    if not isinstance(result.get("status"), str) or not isinstance(result.get("detail"), str):
        raise ValueError(f"{case['case']}: missing IAS status or description")
    patches = result.get("patches")
    if not isinstance(patches, list):
        raise ValueError(f"{case['case']}: IAS patches must be an array")
    if not patches:
        return
    wfx_digest = (case.get("wfx") or {}).get("sha256")
    if not wfx_digest or wfx_digest != result.get("wfx_sha256"):
        raise ValueError(f"{case['case']}: IAS mesh does not match the catalogue wavefunction")
    for patch in patches:
        vertices = patch["vertices_bohr"]
        faces = patch["triangles"]
        if len(vertices) < 3 or not all(finite_xyz(p) for p in vertices) or not faces:
            raise ValueError(f"{case['case']}: invalid vertex data or missing faces")
        for face in faces:
            if (not isinstance(face, list) or len(face) != 3
                    or any(type(i) is not int or not 0 <= i < len(vertices) for i in face)
                    or len(set(face)) != 3):
                raise ValueError(f"{case['case']}: invalid IAS triangle")


def validate_planes(case, planes):
    wfx_digest = (case.get("wfx") or {}).get("sha256")
    for plane in planes:
        if not wfx_digest or plane.get("wfx_sha256") != wfx_digest:
            raise ValueError(f"{case['case']}: density plane does not match the catalogue wavefunction")
        if not all(isinstance(plane.get(key), str) and plane[key].strip()
                   for key in ("label", "field", "unit")):
            raise ValueError(f"{case['case']}: density plane is missing a label, field or unit")
        axes = plane.get("axes")
        if (not finite_xyz(plane.get("center_bohr")) or not isinstance(axes, list)
                or len(axes) != 2 or not all(finite_xyz(axis) for axis in axes)):
            raise ValueError(f"{case['case']}: invalid density plane coordinates")
        if (not all(abs(sum(x*x for x in axis) - 1) < 1e-6 for axis in axes)
                or abs(sum(x*y for x, y in zip(*axes))) >= 1e-6):
            raise ValueError(f"{case['case']}: density plane directions must be orthonormal")
        for key in ("u_range_bohr", "v_range_bohr"):
            extent = plane.get(key)
            if (not isinstance(extent, list) or len(extent) != 2
                    or not all(type(x) in (int, float) and math.isfinite(x) for x in extent)
                    or extent[1] <= extent[0]):
                raise ValueError(f"{case['case']}: invalid density plane interval")
        shape, values = plane.get("shape"), plane.get("values")
        if (not isinstance(shape, list) or len(shape) != 2
                or not all(type(n) is int and n >= 2 for n in shape)
                or not isinstance(values, list) or len(values) != shape[0]*shape[1]
                or not all(type(x) in (int, float) and math.isfinite(x) and x >= 0 for x in values)):
            raise ValueError(f"{case['case']}: invalid values or grid shape for a density plane")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def same_plane(point, normal, candidate):
    candidate_normal = candidate["normal"]
    return (abs(abs(dot(normal, candidate_normal)) - 1) <= 1e-8
            and abs(dot(subtract(point, candidate["center_bohr"]), candidate_normal)) <= 1e-7)


def annotate_symmetry(geometry, ias, planes, geometry_reflections):
    from dirac_zoo_symmetry import annotate_sample_planes, attach_sampled_density_evidence

    metadata = {"symmetry_planes": [], "symmetry_plane_families": []}
    if geometry_reflections and geometry:
        from dirac_zoo_symmetry import symmetry_metadata_for_geometry

        metadata = symmetry_metadata_for_geometry(geometry["atoms"], geometry.get("source"))
    symmetry = metadata["symmetry_planes"]
    for patch in ias["patches"]:
        evidence = patch.get("diagnostics") or {}
        construction = str(evidence.get("construction", "")).partition(";")[0]
        if (construction != "finite disk on equal-charge diatomic reflection plane"
                or evidence.get("wfx_sha256") != ias["wfx_sha256"]
                or not evidence.get("sample_count_reflection_pairs")
                or not evidence.get("sample_count_plane_gradients")):
            continue
        limits = {
            "independent_reader_reflection_density_delta_over_sampled_max": 2e-10,
            "aim_analytic_max_relative_plane_normal_gradient": 2e-8,
            "independent_reader_max_relative_plane_normal_gradient_fd": 2e-6,
        }
        if any(not 0 <= evidence.get(key, math.inf) <= limit for key, limit in limits.items()):
            continue
        xyz = patch["vertices_bohr"]
        center = evidence.get("plane_point_bohr")
        normal = evidence.get("plane_normal_unit")
        if not finite_xyz(center) or not finite_xyz(normal) or abs(dot(normal, normal) - 1) > 1e-8:
            continue
        if any(abs(dot(subtract(p, center), normal)) > 1e-7 for p in xyz):
            continue
        for index, candidate in enumerate(symmetry):
            if same_plane(center, normal, candidate):
                symmetry[index] = attach_sampled_density_evidence(candidate, {
                    **evidence,
                    "status": "sampled_agreement_within_tolerance",
                    "wfx_sha256": ias["wfx_sha256"],
                    "density_selector": "psi_dag_psi",
                    "field": "J_e^0",
                    "plane_signature": {"center_bohr": center, "normal": normal},
                    "scope": "paired density and plane-normal derivative checks on a finite WFX patch",
                })
                break
    annotations = annotate_sample_planes(symmetry, planes, metadata["symmetry_plane_families"])
    return metadata, annotations


def read_layer_index(path):
    if path is None:
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    rows = data["cases"]
    by_id = {row["case"]: row for row in rows}
    if len(by_id) != len(rows):
        raise ValueError(f"duplicate case in {path}")
    return by_id


def read_topology_only(case, root, expected_library):
    if root is None or case.get("analysis"):
        return None
    from build_dirac_zoo import topology_summary

    wfx = case.get("wfx") or {}
    wfx_digest = wfx.get("sha256")
    if wfx.get("status") != "exported" or not re.fullmatch(r"[a-f0-9]{64}", wfx_digest or ""):
        return None
    path = root / wfx_digest / "topology.json"
    if not path.is_file():
        return None
    raw = path.read_bytes()
    replay = json.loads(raw)
    if replay.get("wfx_sha256") != wfx_digest or replay.get("library_sha256") != expected_library:
        raise ValueError(f"{case['case']}: topology record does not match the expected WFX and library")
    topology = topology_summary(replay)
    for point, row in zip(topology["critical_points"], replay["topology"]["critical_points_flat14"]):
        point["gradient_norm_e_bohr4"] = row[4]
        point["hessian_eigenvalues_e_bohr5"] = row[5:8]
        point["laplacian_e_bohr5"] = row[8]
    clean = topology["status"] == 0 and topology["search_flags"] == 0 and topology["euler"] == 1
    return {
        "status": "topology_ready" if clean else "topology_with_warning",
        "wfx_sha256": wfx_digest,
        "library_sha256": expected_library,
        "topology_record_sha256": hashlib.sha256(raw).hexdigest(),
        "density_field": replay["density"],
        "topology": topology,
    }


def make_scenes(catalogue_path, archive_path, archive_sha256, dirac_source, ias_path, plane_path,
                topology_root, topology_library, geometry_reflections):
    from dirac_zoo_geometry import resolve_geometry_record

    original = catalogue_path.read_bytes()
    catalogue = json.loads(original)
    if archive_path.name != catalogue["data_bundle"] or digest(archive_path) != archive_sha256:
        raise ValueError("archive does not match the frozen DIRAC Zoo bundle")
    cases = catalogue["cases"]
    ids = {case["case"] for case in cases}
    if len(ids) != len(cases):
        raise ValueError("duplicate case in catalogue")
    ias_ready = read_layer_index(ias_path)
    planes_ready = read_layer_index(plane_path)
    if (ias_ready.keys() | planes_ready.keys()) - ids:
        raise ValueError("scientific layer index names cases outside the catalogue")
    plane_aliases = {}
    for plane_row in planes_ready.values():
        if plane_row.get("planes"):
            plane_aliases[plane_row["planes"][0]["wfx_sha256"]] = plane_row
    scenes = []
    with ZipFile(archive_path) as archive:
        for case in cases:
            alias = (case.get("wfx") or {}).get("sha256")
            resolve = resolve_geometry_record(case, archive, dirac_source, prefer_wfx_frame=bool(alias))
            geometry = resolve["geometry"]
            if geometry is not None and (not geometry["atoms"] or not all(
                    atom.get("symbol") and finite_xyz(atom.get("xyz_bohr")) for atom in geometry["atoms"])):
                raise ValueError(f"{case['case']}: invalid geometry passed the source resolver")
            ias = ias_ready.get(case["case"], {}).get("ias") or pending_ias(case)
            validate_mesh(case, ias)
            plane_row = planes_ready.get(case["case"], plane_aliases.get(alias, {}))
            planes = plane_row.get("planes", [])
            validate_planes(case, planes)
            provenance = dict(plane_row.get("sample_provenance") or {})
            parser_path = provenance.pop("wfx_parser_path", None)
            if parser_path:
                provenance["wfx_parser_file"] = Path(parser_path).name
            symmetry, annotations = annotate_symmetry(geometry, ias, planes, geometry_reflections)
            topology = read_topology_only(case, topology_root, topology_library)
            scenes.append({
                "case": case["case"],
                "geometry": geometry,
                "geometry_status": {
                    "status": "available" if geometry else "unavailable",
                    "detail": resolve["reason"],
                },
                "ias": ias,
                "topology_only": topology,
                "symmetry_planes": symmetry["symmetry_planes"],
                "symmetry_plane_families": symmetry["symmetry_plane_families"],
                "plane_symmetry_annotations": annotations,
                "sample_provenance": provenance,
                "planes": planes,
                "planes_status": plane_row.get("planes_status", {
                    "status": "pending" if (case.get("wfx") or {}).get("status") == "exported" else "no_wavefunction",
                    "detail": "No sampled density plane is available for this case.",
                }),
            })
    return {
        "schema": "aim.dirac-zoo.scenes.v1",
        "catalogue_sha256": hashlib.sha256(original).hexdigest(),
        "archive_sha256": archive_sha256,
        "cases": scenes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--archive-sha256", required=True)
    parser.add_argument("--dirac-source", type=Path, help="source checkout for recorded geometry files")
    parser.add_argument("--ias-index", type=Path)
    parser.add_argument("--plane-index", type=Path)
    parser.add_argument("--topology-objects", type=Path, help="directory of WFX-digest topology replay objects")
    parser.add_argument("--topology-library-sha256", help="required library hash for those topology records")
    parser.add_argument("--geometry-reflections", action="store_true",
                        help="check nuclear-geometry reflection planes using the symmetry helper")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if bool(args.topology_objects) != bool(args.topology_library_sha256):
        parser.error("--topology-objects and --topology-library-sha256 are used together")
    if args.topology_library_sha256 and not re.fullmatch(r"[a-f0-9]{64}", args.topology_library_sha256):
        parser.error("--topology-library-sha256 must be a lowercase SHA-256 digest")
    result = make_scenes(args.catalogue, args.archive, args.archive_sha256, args.dirac_source,
                         args.ias_index, args.plane_index, args.topology_objects, args.topology_library_sha256,
                         args.geometry_reflections)
    write_scene_cache(args.out, result)
    cases = result["cases"]
    print(f"{len(cases)} cases; geometry available for {sum(row['geometry'] is not None for row in cases)}")
    print(f"Additional topology-only graphs for {sum(row['topology_only'] is not None for row in cases)} cases")
    print("IAS coverage:", dict(Counter(row["ias"]["status"] for row in cases)))
    print(f"Sampled density planes available for {sum(bool(row['planes']) for row in cases)} cases")


if __name__ == "__main__":
    main()
