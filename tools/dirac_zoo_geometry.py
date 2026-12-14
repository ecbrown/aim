#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Recover exact molecular coordinates for the frozen DIRAC Zoo catalogue.

This module deliberately reads source geometry instead of inferring bonds or
constructing coordinates from a molecule name.  Its public entry points are
``resolve_geometry`` and ``resolve_geometry_record``.  The latter also gives
an explicit reason when no exact geometry source can be resolved.

Geometry coordinates are returned in bohr.  DIRAC .mol files use bohr unless
the column-20 ``A`` unit marker says angstrom; DIRAC XYZ coordinates default
to angstrom and may be overridden by the associated input's ``*COORDINATES /
.UNITS`` block.  WFX nuclear coordinates are already in bohr.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Iterator, Mapping
import zipfile


# This is the Angstrom-to-bohr factor used by the DIRAC WFX coordinates in the
# frozen archive (e.g. an input coordinate of exactly 1 Angstrom exports as
# 1.889726125907782 bohr).
BOHR_PER_ANGSTROM = 1.889726125907782
ELEMENTS = (
    "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra",
    "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
    "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
)
ELEMENT_BY_CASEFOLD = {symbol.casefold(): symbol for symbol in ELEMENTS if symbol}
COMMON_ELEMENT_NAMES = {
    "hydrogen": "H", "helium": "He", "carbon": "C", "nitrogen": "N", "oxygen": "O",
    "fluorine": "F", "neon": "Ne", "chlorine": "Cl", "argon": "Ar", "copper": "Cu",
    "bromine": "Br", "lead": "Pb", "uranium": "U", "plutonium": "Pu", "curium": "Cm",
}
_FLOAT = re.compile(r"^[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[EeDd][+-]?\d+)?$")
_SOURCE_ANCHOR = re.compile(r"^(.*?):(\d+)(?::\d+)?$")
class GeometryError(ValueError):
    """The supplied source is not a complete, finite geometry record."""


def _number(token: str) -> float:
    if not _FLOAT.fullmatch(token):
        raise GeometryError(f"not a numeric coordinate/value: {token!r}")
    value = float(token.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise GeometryError(f"non-finite coordinate/value: {token!r}")
    return value


def _int(token: str) -> int:
    try:
        value = int(token)
    except ValueError as exc:
        raise GeometryError(f"not an integer: {token!r}") from exc
    if value < 0:
        raise GeometryError(f"negative count: {token!r}")
    return value


def _canonical_symbol(label: str, atomic_number: int | None = None) -> str:
    """Convert a DIRAC atom type/name to a viewer symbol, retaining ghosts.

    DIRAC labels such as ``O1`` and ``FGh`` are atom types, not element
    symbols.  A ghost element retains its chemical symbol and is represented
    by its explicit zero nuclear charge.  A bare ``Gh`` remains ``Gh``.
    Unknown/dummy labels such as ``X`` are preserved.
    """
    raw = label.strip()
    if not raw:
        return ELEMENTS[atomic_number] if atomic_number and atomic_number < len(ELEMENTS) else "X"
    # Atom-name decorations are conventional numeric suffixes and point-charge
    # or ghost suffixes.  Keep the leading element spelling when it is valid.
    prefix = re.split(r"[.\-_]", raw, maxsplit=1)[0]
    prefix = re.sub(r"(?:Gh|Ghost)$", "", prefix, flags=re.IGNORECASE) or prefix
    prefix = re.sub(r"\d+$", "", prefix)
    key = prefix.casefold()
    if key in {"gh", "ghost", "bq"}:
        return "Gh" if key in {"gh", "ghost"} else "Bq"
    if key == "x":
        return "X"
    if key in ELEMENT_BY_CASEFOLD:
        return ELEMENT_BY_CASEFOLD[key]
    # WFX atom names for nonstandard labels sometimes consist of a valid
    # element followed by an index; prefer its explicit atomic-number field
    # only when the name did not carry a meaningful source symbol.
    if atomic_number and 0 < atomic_number < len(ELEMENTS):
        if prefix.casefold() in {"", "atom", "nuc"}:
            return ELEMENTS[atomic_number]
    return raw


def _atom(
    label: str,
    xyz: list[float],
    nuclear_charge: float | None,
    *,
    preserve_label: bool = False,
) -> dict[str, Any]:
    if len(xyz) != 3 or not all(math.isfinite(value) for value in xyz):
        raise GeometryError(f"atom {label!r} does not have three finite coordinates")
    if nuclear_charge is not None and not math.isfinite(nuclear_charge):
        raise GeometryError(f"atom {label!r} has a non-finite nuclear charge")
    symbol = _canonical_symbol(label)
    label_prefix = re.split(r"[.\-_]", label.strip(), maxsplit=1)[0]
    first_symbol = ELEMENT_BY_CASEFOLD.get(label_prefix[:1].casefold())
    if (symbol not in ELEMENTS and symbol not in {"X", "Gh", "Bq"}
            and not label_prefix.casefold().startswith("pc")
            and nuclear_charge is not None and first_symbol is not None):
        rounded_charge = round(nuclear_charge)
        if (0 < rounded_charge < len(ELEMENTS)
                and math.isclose(nuclear_charge, rounded_charge, rel_tol=0.0, abs_tol=1e-8)):
            # Some DIRAC labels identify a center/basis type (e.g. OH or OV)
            # rather than the chemical element; the explicit integer nuclear
            # charge in the same source line supplies the exact element.
            if rounded_charge == ELEMENTS.index(first_symbol):
                symbol = first_symbol
    result: dict[str, Any] = {"symbol": symbol, "xyz_bohr": xyz}
    if nuclear_charge is not None:
        result["nuclear_charge"] = float(nuclear_charge)
    if preserve_label:
        result["_source_label"] = label
    return result


def _xyz_row(line: str) -> tuple[str, list[float]] | None:
    fields = line.split()
    if len(fields) < 4:
        return None
    try:
        xyz = [_number(value) for value in fields[1:4]]
    except GeometryError:
        return None
    # Atom types are labels, and therefore must not look like a count/value.
    if _FLOAT.fullmatch(fields[0]):
        return None
    return fields[0], xyz


def _parse_xyz_records(text: str, *, scale: float, source: Mapping[str, Any]) -> dict[str, Any]:
    """Parse one standard XYZ frame and convert coordinates to bohr."""
    lines = text.splitlines()
    start = next((index for index, line in enumerate(lines) if line.strip()), None)
    if start is None:
        raise GeometryError("empty XYZ source")
    header = lines[start].split()
    if not header or not re.fullmatch(r"\d+", header[0]):
        raise GeometryError("XYZ source does not start with an atom count")
    count = _int(header[0])
    if count == 0:
        raise GeometryError("XYZ source declares zero atoms")
    cursor = start + 1
    while cursor < len(lines) and not lines[cursor].strip():
        cursor += 1
    # The comment line is optional in files used by DIRAC.  If the next line
    # is not an atom row, consume exactly one comment line.
    if cursor >= len(lines):
        raise GeometryError("XYZ source ends before its atom rows")
    if _xyz_row(lines[cursor]) is None:
        cursor += 1
        while cursor < len(lines) and not lines[cursor].strip():
            cursor += 1
    atoms: list[dict[str, Any]] = []
    for _ in range(count):
        while cursor < len(lines) and not lines[cursor].strip():
            cursor += 1
        if cursor >= len(lines):
            raise GeometryError(f"XYZ source declares {count} atoms but has only {len(atoms)} rows")
        row = _xyz_row(lines[cursor])
        if row is None:
            raise GeometryError(f"invalid XYZ atom row at line {cursor + 1}")
        label, xyz = row
        atoms.append(_atom(label, [component * scale for component in xyz], None, preserve_label=True))
        cursor += 1
    # A second frame is ambiguous for a static case; do not silently choose it.
    trailing = [line for line in lines[cursor:] if line.strip()]
    if trailing:
        raise GeometryError("XYZ source contains trailing data or multiple frames")
    geometry = {"atoms": atoms, "source": dict(source)}
    return geometry


def _xyz_candidates(text: str) -> list[tuple[int, str]]:
    """Return exact count-prefixed XYZ blocks and their one-based start lines."""
    lines = text.splitlines()
    candidates: list[tuple[int, str]] = []
    for start, line in enumerate(lines):
        fields = line.split()
        if len(fields) != 1 or not re.fullmatch(r"\d+", fields[0]):
            continue
        count = int(fields[0])
        if count < 1 or count > 1000:
            continue
        cursor = start + 1
        while cursor < len(lines) and not lines[cursor].strip():
            cursor += 1
        if cursor >= len(lines):
            continue
        if _xyz_row(lines[cursor]) is None:
            cursor += 1  # XYZ comment line
            while cursor < len(lines) and not lines[cursor].strip():
                cursor += 1
        rows: list[str] = []
        for _ in range(count):
            while cursor < len(lines) and not lines[cursor].strip():
                cursor += 1
            if cursor >= len(lines) or _xyz_row(lines[cursor]) is None:
                rows = []
                break
            rows.append(lines[cursor])
            cursor += 1
        if len(rows) == count:
            candidates.append((start + 1, "\n".join([line, "", *rows]) + "\n"))
    return candidates


def _parse_mol_header(line: str) -> tuple[int, list[str], bool]:
    """Read a DIRAC molecule header's type count, symmetry generators and units."""
    is_angstrom = len(line) >= 20 and line[19].upper() == "A"
    clean = line[:19] + line[20:] if is_angstrom else line
    fields = clean.split()
    if len(fields) < 2 or fields[0].upper() != "C":
        raise GeometryError("DIRAC .mol geometry header must start with C")
    type_count = _int(fields[1])
    rest = fields[2:]
    if not rest:
        return type_count, [], is_angstrom
    match = re.fullmatch(r"(\d+)([A-Za-z]*)", rest[0])
    if not match:
        raise GeometryError(f"cannot read DIRAC symmetry count from {line!r}")
    operation_count = int(match.group(1))
    operation_codes: list[str] = []
    if match.group(2):
        operation_codes.append(match.group(2).upper())
    operation_codes.extend(token.upper() for token in rest[1:])
    if len(operation_codes) != operation_count:
        raise GeometryError(
            f"DIRAC .mol header declares {operation_count} symmetry generators, "
            f"found {len(operation_codes)}"
        )
    return type_count, operation_codes, is_angstrom


def _group_sign_masks(operation_codes: list[str]) -> list[int]:
    """Expand DIRAC X/Y/Z plane, 2-fold and inversion generators."""
    generators: list[int] = []
    axis_bits = {"X": 1, "Y": 2, "Z": 4}
    for code in operation_codes:
        code = re.sub(r"^\d+", "", code.upper())
        if not code or any(axis not in axis_bits for axis in code):
            raise GeometryError(f"unsupported DIRAC symmetry operation {code!r}")
        mask = 0
        for axis in code:
            mask ^= axis_bits[axis]
        generators.append(mask)
    masks = [0]
    seen = {0}
    cursor = 0
    while cursor < len(masks):
        current = masks[cursor]
        cursor += 1
        for generator in generators:
            candidate = current ^ generator
            if candidate not in seen:
                seen.add(candidate)
                masks.append(candidate)
    return masks


def _parse_mol_records(text: str, *, source: Mapping[str, Any]) -> dict[str, Any]:
    """Parse the geometry groups in a DIRAC .mol file and expand its symmetry."""
    lines = text.splitlines()
    header_index = None
    header_info = None
    for index in range(min(12, len(lines))):
        candidate = lines[index]
        fields = candidate.split()
        if len(fields) >= 2 and fields[0].upper() == "C" and re.fullmatch(r"\d+", fields[1]):
            try:
                info = _parse_mol_header(candidate)
            except GeometryError:
                continue
            header_index = index
            header_info = info
            break
    if header_index is None or header_info is None:
        raise GeometryError("DIRAC .mol source has no recognizable C geometry header")
    type_count, operation_codes, is_angstrom = header_info
    if type_count == 0:
        raise GeometryError("DIRAC .mol source declares zero atom types")
    scale = BOHR_PER_ANGSTROM if is_angstrom else 1.0
    masks = _group_sign_masks(operation_codes)
    unique_atoms: list[dict[str, Any]] = []
    cursor = header_index + 1
    groups_seen = 0
    while cursor < len(lines) and groups_seen < type_count:
        fields = lines[cursor].split()
        if len(fields) < 2 or not _FLOAT.fullmatch(fields[0]) or not re.fullmatch(r"\d+", fields[1]):
            cursor += 1
            continue
        charge = _number(fields[0])
        count = _int(fields[1])
        if count < 1:
            cursor += 1
            continue
        row_start = cursor + 1
        atom_rows: list[tuple[str, list[float]]] = []
        row_cursor = row_start
        for _ in range(count):
            while row_cursor < len(lines) and not lines[row_cursor].strip():
                row_cursor += 1
            if row_cursor >= len(lines):
                atom_rows = []
                break
            fields_row = lines[row_cursor].split()
            if len(fields_row) < 4 or _FLOAT.fullmatch(fields_row[0]):
                atom_rows = []
                break
            try:
                xyz = [_number(value) for value in fields_row[1:4]]
            except GeometryError:
                atom_rows = []
                break
            atom_rows.append((fields_row[0], xyz))
            row_cursor += 1
        if len(atom_rows) != count:
            cursor += 1
            continue
        for label, xyz in atom_rows:
            unique_atoms.append(_atom(label, [value * scale for value in xyz], charge))
        groups_seen += 1
        cursor = row_cursor
    if groups_seen != type_count or not unique_atoms:
        raise GeometryError(f"DIRAC .mol source has {groups_seen} readable geometry groups; expected {type_count}")

    atoms: list[dict[str, Any]] = []
    for source_atom in unique_atoms:
        original = source_atom["xyz_bohr"]
        orbit_seen: set[tuple[float, float, float]] = set()
        for mask in masks:
            xyz = [(-value if mask & (1 << index) else value) for index, value in enumerate(original)]
            key = tuple(0.0 if value == 0.0 else round(value, 12) for value in xyz)
            if key in orbit_seen:
                continue
            orbit_seen.add(key)
            atoms.append(_atom(source_atom["symbol"], xyz, source_atom.get("nuclear_charge")))

    provenance = dict(source)
    provenance.update({
        "format": "dirac-mol",
        "units": "angstrom" if is_angstrom else "bohr",
        "symmetry_operations": operation_codes,
        "symmetry_unique_atom_count": len(unique_atoms),
    })
    if len(atoms) != len(unique_atoms):
        provenance["symmetry_expanded_atom_count"] = len(atoms)
    return {"atoms": atoms, "source": provenance}


def _wfx_block(text: str, tag: str) -> str:
    pattern = re.compile(r"<\s*" + re.escape(tag) + r"\s*>(.*?)<\s*/\s*" + re.escape(tag) + r"\s*>", re.IGNORECASE | re.DOTALL)
    match = pattern.search(text)
    if not match:
        raise GeometryError(f"WFX is missing <{tag}>")
    return match.group(1)


def _parse_wfx_records(text: str, *, source: Mapping[str, Any]) -> dict[str, Any]:
    """Read the first (nuclear) WFX coordinate blocks, in atomic units."""
    count_fields = _wfx_block(text, "Number of Nuclei").split()
    if len(count_fields) != 1:
        raise GeometryError("WFX Number of Nuclei block is malformed")
    count = _int(count_fields[0])
    if count == 0:
        raise GeometryError("WFX declares zero nuclei")
    names = _wfx_block(text, "Nuclear Names").split()
    charges = [_number(value) for value in _wfx_block(text, "Nuclear Charges").split()]
    coords = [_number(value) for value in _wfx_block(text, "Nuclear Cartesian Coordinates").split()]
    try:
        atomic_numbers = [_int(value) for value in _wfx_block(text, "Atomic Numbers").split()]
    except GeometryError:
        atomic_numbers = []
    if len(names) != count or len(charges) != count or len(coords) != 3 * count:
        raise GeometryError("WFX nuclear names, charges and coordinates do not match Number of Nuclei")
    if atomic_numbers and len(atomic_numbers) != count:
        raise GeometryError("WFX Atomic Numbers do not match Number of Nuclei")
    atoms = []
    for index in range(count):
        raw_name = names[index]
        z = atomic_numbers[index] if atomic_numbers else None
        symbol = _canonical_symbol(raw_name, z)
        atom = _atom(symbol, coords[3 * index:3 * index + 3], charges[index])
        atoms.append(atom)
    provenance = dict(source)
    provenance.update({"format": "wfx", "units": "bohr"})
    return {"atoms": atoms, "source": provenance}


def _source_revision(directory: Path | None) -> str | None:
    if directory is None:
        return None
    try:
        result = subprocess.run(
            ["git", "-C", str(directory), "rev-parse", "--verify", "HEAD"],
            check=True, capture_output=True, text=True, timeout=3,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return result.stdout.strip() or None


@contextmanager
def _archive_context(archive: zipfile.ZipFile | str | Path | None) -> Iterator[zipfile.ZipFile | None]:
    if archive is None or isinstance(archive, zipfile.ZipFile):
        yield archive
        return
    with zipfile.ZipFile(archive) as opened:
        yield opened


def _archive_read(archive: zipfile.ZipFile | None, member: str) -> bytes | None:
    if archive is None:
        return None
    try:
        return archive.read(member)
    except KeyError:
        return None


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _candidate_archive_geometry(case: Mapping[str, Any], archive: zipfile.ZipFile | None) -> tuple[str, bytes] | None:
    if archive is None:
        return None
    case_id = str(case.get("case", "")).zfill(3)
    members = case.get("source_archive_members") or []
    molecule_path = case.get("molecule")
    names = []
    if molecule_path:
        expected = Path(str(molecule_path)).name
        names.extend(member for member in members if member.startswith(f"cases/{case_id}/source/molecule-") and Path(member).name.removeprefix("molecule-") == expected)
    if not names:
        names.extend(
            member for member in members
            if member.startswith(f"cases/{case_id}/source/molecule-") and member.lower().endswith((".mol", ".xyz"))
        )
    for member in names:
        data = _archive_read(archive, member)
        if data is not None:
            return member, data
    return None


def _safe_source_path(root: Path, relative: str) -> Path | None:
    candidate = (root / relative).resolve()
    try:
        candidate.relative_to(root.resolve())
    except ValueError:
        return None
    return candidate if candidate.is_file() else None


def _case_source_doc(case: Mapping[str, Any], root: Path) -> tuple[Path, int] | None:
    source = case.get("source")
    if not isinstance(source, str):
        return None
    match = _SOURCE_ANCHOR.match(source)
    if not match:
        return None
    relative, line_text = match.groups()
    path = _safe_source_path(root, relative)
    if not path:
        return None
    return path, int(line_text)


def _literalinclude_molecule(case: Mapping[str, Any], root: Path) -> tuple[Path, Path] | None:
    """Resolve a referenced .mol/.xyz through a literalinclude in its source page."""
    source_doc = _case_source_doc(case, root)
    if source_doc is None:
        return None
    doc_path, anchor_line = source_doc
    try:
        text = doc_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    reference = str(case.get("molecule_reference") or "").strip()
    ref_name = Path(reference).name
    if not ref_name or ref_name.startswith("<") or "${" in ref_name:
        return None
    possible_names = {ref_name}
    if not Path(ref_name).suffix:
        possible_names.update({ref_name + ".mol", ref_name + ".xyz"})
    directives = []
    for index, line in enumerate(text.splitlines(), start=1):
        match = re.match(r"\s*\.\.\s+literalinclude::\s+(.+?)\s*$", line)
        if match:
            target = match.group(1).strip().split()[0]
            if Path(target).name in possible_names:
                directives.append((index, target))
    if not directives:
        return None
    line, target = min(directives, key=lambda item: (abs(item[0] - anchor_line), item[0]))
    candidate = (doc_path.parent / target).resolve()
    try:
        candidate.relative_to(root.resolve())
    except ValueError:
        return None
    if candidate.is_file():
        return candidate, doc_path
    return None


def _option_value(line: str, option: str) -> str | None:
    match = re.search(r"--" + re.escape(option) + r"(?:\s*=\s*|\s+)([^\s]+)", line, re.IGNORECASE)
    if not match:
        return None
    return match.group(1).strip("`'\";,.)]")


def _documented_molecule_for_input(case: Mapping[str, Any], root: Path) -> tuple[Path, Path, int, str] | None:
    """Follow an exact RST input include to its documented ``pam --mol`` argument."""
    # When the frozen catalogue has a precise article/line anchor, its inline
    # geometry resolver is more specific than a same-basename deck elsewhere
    # in the article (the DIRAC two-component tutorial reuses input names).
    source = str(case.get("source") or "")
    if _SOURCE_ANCHOR.match(source):
        return None
    input_name = Path(str(case.get("input") or "")).name
    if not input_name:
        return None
    input_stem = Path(input_name).stem
    input_dir = _safe_source_path(root, str(Path(str(case.get("input"))).parent))
    if input_dir is None or not input_dir.is_dir():
        # _safe_source_path requires files; resolve the parent while preserving
        # the same root-boundary check.
        input_dir = (root / Path(str(case.get("input"))).parent).resolve()
        try:
            input_dir.relative_to(root.resolve())
        except ValueError:
            return None
    candidates: list[tuple[int, str, Path, int]] = []
    for doc_path in sorted(input_dir.glob("*.rst")):
        try:
            lines = doc_path.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        include_lines = []
        for index, line in enumerate(lines):
            include = re.match(r"\s*\.\.\s+literalinclude::\s+(.+?)\s*$", line)
            if include and Path(include.group(1).strip().split()[0]).name.casefold() == input_name.casefold():
                include_lines.append(index)
        commands = []
        for index, line in enumerate(lines):
            mol_arg = _option_value(line, "mol")
            if not mol_arg:
                continue
            inp_arg = _option_value(line, "inp")
            inp_base = Path(inp_arg).name if inp_arg else ""
            inp_stem = Path(inp_base).stem
            exact_input = inp_base.casefold() == input_name.casefold() or inp_stem.casefold() == input_stem.casefold()
            commands.append((index, mol_arg, exact_input))
        anchors = include_lines or [None]
        for anchor in anchors:
            eligible = [item for item in commands if item[2]]
            if not eligible and anchor is not None:
                # Some tutorial decks are included under one filename but run
                # through a short PAM alias (for example HF for UO2_HF.inp).
                # Only bind to the nearest following command when the include
                # is exact and unique in this document.
                following = [item for item in commands if item[0] >= anchor]
                if following:
                    first_line = min(item[0] for item in following)
                    eligible = [item for item in following if item[0] == first_line]
            if not eligible:
                continue
            nearest = min(eligible, key=lambda item: (abs(item[0] - (anchor if anchor is not None else item[0])), item[0]))
            distance = abs(nearest[0] - anchor) if anchor is not None else 0
            if anchor is not None and distance > 80:
                continue
            candidates.append((distance, nearest[1], doc_path, nearest[0] + 1))
    if not candidates:
        return None
    best_distance = min(item[0] for item in candidates)
    best = [item for item in candidates if item[0] == best_distance]
    distinct = {(item[1].casefold(), item[2]) for item in best}
    if len(distinct) != 1:
        return None
    _, mol_arg, doc_path, command_line = best[0]
    mol_path = Path(mol_arg)
    if mol_path.is_absolute() or "${" in mol_arg or mol_arg.startswith("<"):
        return None
    relative = doc_path.parent / mol_path
    alternatives = [relative]
    if not mol_path.suffix:
        alternatives.extend((relative.with_suffix(".mol"), relative.with_suffix(".xyz")))
    existing = [path.resolve() for path in alternatives if path.is_file()]
    existing = [path for path in existing if path.is_relative_to(root.resolve())]
    if len(existing) != 1:
        return None
    return existing[0], doc_path, command_line, mol_arg


def _inline_xyz_from_source(case: Mapping[str, Any], root: Path) -> tuple[Path, int, str] | None:
    source_doc = _case_source_doc(case, root)
    if source_doc is None:
        return None
    doc_path, anchor_line = source_doc
    try:
        text = doc_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    candidates = _xyz_candidates(text)
    if not candidates:
        return None
    line, xyz_text = min(candidates, key=lambda item: (abs(item[0] - anchor_line), item[0]))
    # All inline source blocks must be local to the cited example.  This cap
    # prevents a nearby but unrelated geometry elsewhere in a long chapter
    # from being mistaken for the case's source.
    if abs(line - anchor_line) > 240:
        return None
    return doc_path, line, xyz_text


def _expected_single_atom_symbol(case: Mapping[str, Any]) -> str | None:
    """Return an explicit element identity when the case names one atom."""
    candidates = []
    for raw in (case.get("label"), case.get("molecule_reference")):
        if not isinstance(raw, str):
            continue
        stem = Path(raw).stem.strip()
        word = re.match(r"^([A-Za-z]{1,2})(?:\b|$)", stem)
        names = [stem.casefold()]
        if word:
            names.append(word.group(1).casefold())
        for name in names:
            if name in COMMON_ELEMENT_NAMES:
                candidates.append(COMMON_ELEMENT_NAMES[name])
            elif name in ELEMENT_BY_CASEFOLD:
                candidates.append(ELEMENT_BY_CASEFOLD[name])
    unique = set(candidates)
    return next(iter(unique)) if len(unique) == 1 else None


def _center_charges_from_input(text: str) -> dict[str, float]:
    """Return explicit DIRAC .NUCLEUS overrides keyed by atom type."""
    lines = text.splitlines()
    overrides: dict[str, float] = {}
    in_nucleus = False
    for line in lines:
        content = line.split("!", 1)[0].split("#", 1)[0].strip()
        if not content:
            continue
        upper = content.upper()
        if upper == ".NUCLEUS":
            in_nucleus = True
            continue
        if in_nucleus:
            fields = content.split()
            if fields and _FLOAT.fullmatch(fields[0]):
                continue
            if len(fields) >= 2 and _FLOAT.fullmatch(fields[1]):
                overrides[fields[0].casefold()] = _number(fields[1])
                continue
            if fields and (fields[0].startswith("*") or fields[0].startswith(".")):
                in_nucleus = False
        # A section/keyword boundary closes an empty or completed block.
        elif upper.startswith(".NUCLEUS "):
            fields = content.split()
            if len(fields) >= 3 and _FLOAT.fullmatch(fields[2]):
                overrides[fields[1].casefold()] = _number(fields[2])
    return overrides


def _xyz_unit_scale(input_text: str | None) -> tuple[float, str]:
    """Read the DIRAC XYZ coordinate unit override, defaulting to angstrom."""
    if input_text:
        lines = input_text.splitlines()
        for index, line in enumerate(lines):
            content = line.split("!", 1)[0].split("#", 1)[0].strip().upper()
            if content not in {"*COORDINATES", "**COORDINATES"}:
                continue
            for cursor in range(index + 1, min(index + 7, len(lines))):
                unit_line = lines[cursor].split("!", 1)[0].split("#", 1)[0].strip()
                if not unit_line:
                    continue
                if unit_line.upper() == ".UNITS":
                    for value_index in range(cursor + 1, min(cursor + 4, len(lines))):
                        values = lines[value_index].split("!", 1)[0].split("#", 1)[0].split()
                        if not values:
                            continue
                        unit = values[0].casefold()
                        if unit in {"au", "a.u.", "bohr", "bohrs", "atomic"}:
                            return 1.0, "bohr"
                        if unit in {"a", "ang", "angstrom", "angstroms"}:
                            return BOHR_PER_ANGSTROM, "angstrom"
                        if unit in {"pm", "picometer", "picometers"}:
                            return BOHR_PER_ANGSTROM / 100.0, "pm"
                        if len(values) >= 2 and _FLOAT.fullmatch(values[1]):
                            factor = _number(values[1])
                            if len(values) >= 3 and values[2].casefold() in {"a", "ang", "angstrom"}:
                                factor *= BOHR_PER_ANGSTROM
                                return factor, f"{values[0]} (angstrom scale {values[1]})"
                            return factor, f"{values[0]} (bohr scale {values[1]})"
                        return BOHR_PER_ANGSTROM, "angstrom (DIRAC XYZ default)"
                    return BOHR_PER_ANGSTROM, "angstrom (DIRAC XYZ default)"
                if unit_line.startswith(("*", ".")):
                    break
    return BOHR_PER_ANGSTROM, "angstrom (DIRAC XYZ default)"


def _apply_xyz_overrides(geometry: dict[str, Any], input_text: str | None, source: dict[str, Any]) -> None:
    overrides = _center_charges_from_input(input_text or "")
    for atom in geometry["atoms"]:
        raw_label = atom.pop("_source_label", atom["symbol"])
        charge = overrides.get(raw_label.casefold())
        if charge is not None:
            atom["nuclear_charge"] = charge
        elif "nuclear_charge" not in atom:
            if re.search(r"(?:\.gh|gh|ghost)$", raw_label, re.IGNORECASE):
                atom["nuclear_charge"] = 0.0
            elif atom["symbol"] in ELEMENTS:
                atom["nuclear_charge"] = float(ELEMENTS.index(atom["symbol"]))
    if overrides:
        source["nuclear_charge_overrides_from_input"] = True


def _wfx_geometry(case: Mapping[str, Any], archive: zipfile.ZipFile | None) -> dict[str, Any] | None:
    wfx = case.get("wfx") or {}
    member = wfx.get("archive_member")
    if not member:
        digest = wfx.get("sha256")
        if digest:
            member = f"wfx/{digest}.wfx"
    if not member:
        return None
    data = _archive_read(archive, str(member))
    if data is None:
        return None
    expected = wfx.get("sha256")
    actual = _sha256(data)
    if expected and actual != expected:
        raise GeometryError(f"archived WFX hash mismatch for {member}")
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError as exc:
        raise GeometryError(f"archived WFX is not ASCII: {member}") from exc
    source = {
        "kind": "wfx",
        "path": str(member),
        "sha256": actual,
        "case_wfx_sha256": expected or actual,
    }
    return _parse_wfx_records(text, source=source)


def _geometry_from_bytes(
    data: bytes,
    path: str,
    *,
    input_text: str | None,
    provenance: Mapping[str, Any],
) -> dict[str, Any]:
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = data.decode("latin-1")
    source = dict(provenance)
    suffix = Path(path).suffix.casefold()
    if suffix == ".mol":
        return _parse_mol_records(text, source=source)
    if suffix == ".xyz":
        scale, unit = _xyz_unit_scale(input_text)
        source.update({"format": "xyz", "units": unit})
        geometry = _parse_xyz_records(text, scale=scale, source=source)
        _apply_xyz_overrides(geometry, input_text, geometry["source"])
        return geometry
    raise GeometryError(f"unsupported geometry source extension: {suffix or '(none)'}")


def _read_case_input(case: Mapping[str, Any], archive: zipfile.ZipFile | None, root: Path | None) -> tuple[str | None, dict[str, Any] | None]:
    case_id = str(case.get("case", "")).zfill(3)
    input_path = case.get("input")
    if not input_path:
        return None, None
    member = next((name for name in case.get("source_archive_members", [])
                  if name.startswith(f"cases/{case_id}/source/input-")
                  and Path(name).name.removeprefix("input-") == Path(str(input_path)).name), None)
    if member and archive is not None:
        data = _archive_read(archive, member)
        if data is not None:
            return data.decode("utf-8", errors="replace"), {"kind": "archive_member", "path": member, "sha256": _sha256(data)}
    if root is not None:
        path = _safe_source_path(root, str(input_path))
        if path:
            data = path.read_bytes()
            return data.decode("utf-8", errors="replace"), {
                "kind": "checkout_file", "path": path.relative_to(root.resolve()).as_posix(),
                "sha256": _sha256(data), "dirac_source_revision": _source_revision(root),
            }
    return None, None


def _source_geometry_candidates(case: Mapping[str, Any], archive: zipfile.ZipFile | None, root: Path | None):
    """Yield exact source-file candidates in archive-first order."""
    archived = _candidate_archive_geometry(case, archive)
    if archived:
        member, data = archived
        yield data, member, {"kind": "archive_member", "path": member, "sha256": _sha256(data)}
    if root is None:
        return
    molecule = case.get("molecule")
    if molecule:
        path = _safe_source_path(root, str(molecule))
        if path:
            data = path.read_bytes()
            yield data, str(molecule), {
                "kind": "checkout_file", "path": path.relative_to(root.resolve()).as_posix(),
                "sha256": _sha256(data), "dirac_source_revision": _source_revision(root),
            }
    included = _literalinclude_molecule(case, root)
    if included:
        path, doc_path = included
        data = path.read_bytes()
        yield data, path.name, {
            "kind": "literalinclude", "path": path.relative_to(root.resolve()).as_posix(),
            "document": doc_path.relative_to(root.resolve()).as_posix(),
            "sha256": _sha256(data), "dirac_source_revision": _source_revision(root),
        }
    documented = _documented_molecule_for_input(case, root)
    if documented:
        path, doc_path, command_line, molecule_argument = documented
        data = path.read_bytes()
        yield data, path.name, {
            "kind": "documented_command",
            "path": path.relative_to(root).as_posix(),
            "document": doc_path.relative_to(root).as_posix(),
            "command_line": command_line,
            "molecule_argument": molecule_argument,
            "sha256": _sha256(data),
            "dirac_source_revision": _source_revision(root),
        }


_PUBLISHED_OUTPUT_GEOMETRIES = {
    # Case 028 is the frozen 5f configuration; case 029 is the relaxed 5f
    # configuration.  These exact files print the XYZ coordinates under an
    # explicit Angstrom heading and were independently mapped to their decks.
    "028": "doc/tutorials/case_studies/CmF/CmF_5f_frz_CmF.out",
    "029": "doc/tutorials/case_studies/CmF/CmF_5f_relax_CmF.out",
}


def _published_output_geometry(case: Mapping[str, Any], root: Path) -> dict[str, Any] | None:
    """Read only the explicitly labelled XYZ coordinate section in a DIRAC output."""
    case_id = str(case.get("case", "")).zfill(3)
    relative = _PUBLISHED_OUTPUT_GEOMETRIES.get(case_id)
    if not relative:
        return None
    path = _safe_source_path(root, relative)
    if not path:
        return None
    data = path.read_bytes()
    text = data.decode("utf-8", errors="replace")
    lines = text.splitlines()
    marker = re.compile(r"Cartesian coordinates in XYZ format\s*\(\s*Angstroms?\s*\)", re.IGNORECASE)
    section_index = next((index for index, line in enumerate(lines) if marker.search(line)), None)
    if section_index is None:
        raise GeometryError(f"{relative} has no explicit XYZ/Angstrom coordinate heading")
    for count_index in range(section_index + 1, min(section_index + 12, len(lines))):
        fields = lines[count_index].split()
        if len(fields) != 1 or not re.fullmatch(r"\d+", fields[0]):
            continue
        count = _int(fields[0])
        cursor = count_index + 1
        while cursor < len(lines) and not lines[cursor].strip():
            cursor += 1
        atom_rows = []
        for _ in range(count):
            if cursor >= len(lines):
                atom_rows = []
                break
            row = _xyz_row(lines[cursor])
            if row is None:
                atom_rows = []
                break
            atom_rows.append(row)
            cursor += 1
        if len(atom_rows) != count or not atom_rows:
            continue
        atoms = []
        for label, xyz in atom_rows:
            symbol = _canonical_symbol(label)
            charge = float(ELEMENTS.index(symbol)) if symbol in ELEMENTS else None
            atoms.append(_atom(label, [component * BOHR_PER_ANGSTROM for component in xyz], charge))
        return {
            "atoms": atoms,
            "source": {
                "kind": "published_dirac_output",
                "path": relative,
                "sha256": _sha256(data),
                "section_line": section_index + 1,
                "geometry_line": count_index + 1,
                "format": "xyz",
                "units": "angstrom",
                "dirac_source_revision": _source_revision(root),
            },
        }
    raise GeometryError(f"{relative} has an Angstrom coordinate heading but no complete XYZ atom block")


def resolve_geometry_record(
    case: Mapping[str, Any],
    archive: zipfile.ZipFile | str | Path | None,
    dirac_source: str | Path | None = None,
    *,
    prefer_wfx_frame: bool = False,
) -> dict[str, Any]:
    """Return ``{"geometry": ..., "reason": ...}`` for one Zoo case.

    ``archive`` may be an open ``zipfile.ZipFile`` or the frozen Zoo ZIP path.
    ``dirac_source`` is an optional checkout of the frozen/live DIRAC source.
    Archived source geometry is tried first, followed by exact checkout paths,
    source-page literalincludes and documented PAM molecule commands, inline
    XYZ or published DIRAC output, and exact WFX coordinates.  Set
    ``prefer_wfx_frame`` when co-rendering with WFX-derived fields or topology
    so the nuclei use that calculation's coordinate frame.  No molecular
    formula or bond inference is performed.
    """
    case_id = str(case.get("case", "unknown")).zfill(3)
    root = Path(dirac_source).resolve() if dirac_source is not None else None
    failures: list[str] = []
    try:
        with _archive_context(archive) as opened:
            input_text, input_source = _read_case_input(case, opened, root)
            if prefer_wfx_frame:
                try:
                    wfx_geometry = _wfx_geometry(case, opened)
                    if wfx_geometry:
                        return {"geometry": wfx_geometry, "reason": None}
                except GeometryError as exc:
                    failures.append(f"preferred WFX frame: {exc}")
            for data, name, provenance in _source_geometry_candidates(case, opened, root):
                try:
                    geometry = _geometry_from_bytes(data, name, input_text=input_text, provenance=provenance)
                    if input_source and Path(name).suffix.casefold() == ".xyz":
                        geometry["source"].setdefault("input_source", input_source)
                    return {"geometry": geometry, "reason": None}
                except GeometryError as exc:
                    failures.append(f"{name}: {exc}")

            if root is not None:
                inline = _inline_xyz_from_source(case, root)
                if inline:
                    doc_path, line, xyz_text = inline
                    data = doc_path.read_bytes()
                    scale, unit = _xyz_unit_scale(input_text)
                    source = {
                        "kind": "inline_xyz",
                        "path": doc_path.relative_to(root).as_posix(),
                        "line": line,
                        "sha256": _sha256(data),
                        "dirac_source_revision": _source_revision(root),
                        "format": "xyz",
                        "units": unit,
                    }
                    try:
                        if re.search(r"(?mi)^\s*XX\s+[-+0-9.]", xyz_text):
                            raise GeometryError("inline XYZ is a template with placeholder atom XX")
                        geometry = _parse_xyz_records(xyz_text, scale=scale, source=source)
                        _apply_xyz_overrides(geometry, input_text, geometry["source"])
                        expected_symbol = _expected_single_atom_symbol(case)
                        if (expected_symbol and len(geometry["atoms"]) == 1
                                and geometry["atoms"][0]["symbol"] != expected_symbol):
                            raise GeometryError(
                                f"inline XYZ atom {geometry['atoms'][0]['symbol']} conflicts with "
                                f"the case's explicit single-atom identity {expected_symbol}"
                            )
                        for atom in geometry["atoms"]:
                            if "nuclear_charge" not in atom and atom["symbol"] in ELEMENTS:
                                atom["nuclear_charge"] = float(ELEMENTS.index(atom["symbol"]))
                        return {"geometry": geometry, "reason": None}
                    except GeometryError as exc:
                        failures.append(f"{source['path']}:{line}: {exc}")

                try:
                    output_geometry = _published_output_geometry(case, root)
                    if output_geometry:
                        return {"geometry": output_geometry, "reason": None}
                except GeometryError as exc:
                    failures.append(f"published output: {exc}")

            try:
                wfx_geometry = _wfx_geometry(case, opened)
                if wfx_geometry:
                    return {"geometry": wfx_geometry, "reason": None}
            except GeometryError as exc:
                failures.append(f"WFX: {exc}")
    except (OSError, zipfile.BadZipFile) as exc:
        failures.append(f"archive could not be read: {exc}")

    details = "; ".join(failures)
    searched = ["the frozen archive"] if archive is not None else []
    if root is not None:
        searched.append("the DIRAC checkout and its documented source")
    if not searched:
        searched.append("the supplied sources")
    reason = "no exact geometry could be resolved from " + " or ".join(searched)
    if case.get("molecule"):
        reason += f" for molecule path {case['molecule']!r}"
    elif case.get("molecule_reference"):
        reason += f" for molecule reference {case['molecule_reference']!r}"
    elif case.get("input"):
        reason += f" for input deck {case['input']!r}"
    if not case.get("molecule") and not case.get("molecule_reference"):
        reason += "; the frozen case has no molecule path or geometry reference"
    inventory_reason = case.get("inventory_reason") or case.get("input_resolution")
    if inventory_reason:
        reason += f"; catalogue note: {inventory_reason}"
    elif case.get("inventory_status"):
        reason += f"; inventory status: {case['inventory_status']}"
    if details:
        reason += f"; source checks: {details}"
    reason += "; no coordinates were inferred"
    return {"geometry": None, "reason": reason}


def resolve_geometry(
    case: Mapping[str, Any],
    archive: zipfile.ZipFile | str | Path | None,
    dirac_source: str | Path | None = None,
    *,
    prefer_wfx_frame: bool = False,
) -> dict[str, Any] | None:
    """Return a source-provenanced ``geometry`` object, or ``None``."""
    return resolve_geometry_record(case, archive, dirac_source, prefer_wfx_frame=prefer_wfx_frame)["geometry"]


def summarize_geometry_coverage(
    cases: list[Mapping[str, Any]],
    archive: zipfile.ZipFile | str | Path | None,
    dirac_source: str | Path | None = None,
    *,
    prefer_wfx_frame: bool = False,
) -> dict[str, Any]:
    """Resolve every supplied frozen case and report source-level coverage."""
    records = []
    by_source: dict[str, list[str]] = {}
    unavailable = []
    with _archive_context(archive) as opened:
        for case in cases:
            result = resolve_geometry_record(case, opened, dirac_source, prefer_wfx_frame=prefer_wfx_frame)
            case_id = str(case.get("case", "unknown")).zfill(3)
            geometry = result["geometry"]
            if geometry is None:
                unavailable.append({"case": case_id, "reason": result["reason"]})
                continue
            source = geometry.get("source") or {}
            kind = str(source.get("kind", "unknown"))
            by_source.setdefault(kind, []).append(case_id)
            records.append({"case": case_id, "atom_count": len(geometry["atoms"]), "source_kind": kind})
    return {
        "case_count": len(cases),
        "available_count": len(records),
        "unavailable_count": len(unavailable),
        "max_atom_count": max((record["atom_count"] for record in records), default=0),
        "max_atom_cases": [
            record["case"] for record in records
            if records and record["atom_count"] == max(item["atom_count"] for item in records)
        ],
        "available": records,
        "by_source": {kind: sorted(case_ids) for kind, case_ids in sorted(by_source.items())},
        "unavailable": unavailable,
    }


def _main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, required=True, help="frozen cases.json")
    parser.add_argument("--archive", type=Path, required=True, help="frozen dirac-zoo-data.zip")
    parser.add_argument("--dirac-source", type=Path, help="DIRAC checkout for source files and docs")
    parser.add_argument("--prefer-wfx-frame", action="store_true", help="use WFX coordinates when available")
    args = parser.parse_args(argv)
    data = json.loads(args.catalog.read_text(encoding="utf-8"))
    report = summarize_geometry_coverage(
        data.get("cases", []), args.archive, args.dirac_source,
        prefer_wfx_frame=args.prefer_wfx_frame,
    )
    json.dump(report, sys.stdout, ensure_ascii=False, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
