# Copyright (C) 2026 Eric Brown
"""Compare a selected DIRAC COSCI spinor density against its native checkpoint.

Superseded by wolfram/verifiers/VerifyDiracCOSCIState.wls (package wolfram/AIMDirac.wl), which reads the same
checkpoint and WFX, calls the state check of libaim and writes a receipt. The "verdict_strict" of its receipt is this
module's verdict. Its default verdict also tests the provenance block of the WFX, which this module does not read. This
module stays because tools/pack_dirac_wfx_aim.py imports it.
"""

from pathlib import Path
import re
from typing import Any


def _wfx_matrix(path: Path, np: Any) -> tuple[int, Any]:
    text = path.read_text(encoding="utf-8")
    sections = re.findall(r"<Kramers State Specific Spinor 1-RDMs>(.*?)"
                          r"</Kramers State Specific Spinor 1-RDMs>", text, flags=re.S)
    if len(sections) != 1:
        raise ValueError("COSCI WFX must contain one selected spinor 1-RDM section")
    record = re.fullmatch(
        r"\s*<KRDM Block>\s*(\d+)\s+COSCI_GOSCIP_UNRELAXED\s+(\d+)\s*"
        r"<Real Part>(.*?)</Real Part>\s*<Imag Part>(.*?)</Imag Part>\s*</KRDM Block>\s*",
        sections[0], flags=re.S,
    )
    if record is None:
        raise ValueError("COSCI WFX has an invalid selected spinor 1-RDM block")
    ordinal, size = map(int, record.group(1, 2))
    parts = [np.asarray(entry.replace("D", "E").replace("d", "e").split(), dtype=float)
             for entry in record.group(3, 4)]
    if ordinal < 1 or size < 1 or any(part.size != size * size or not np.isfinite(part).all()
                                    for part in parts):
        raise ValueError("COSCI WFX spinor 1-RDM shape or values are invalid")
    return ordinal, parts[0].reshape(size, size) + 1j * parts[1].reshape(size, size)


def verify_cosci_state_matrix(checkpoint: Path, wfx_path: Path, symmetry: int, root: int) -> dict[str, Any]:
    """Rebuild the selected native 1-RDM in full spinor order and check the WFX matrix."""
    try:
        import h5py
        import numpy as np
    except ImportError as exc:
        raise ValueError("Native COSCI state verification requires the project's HDF5 dependencies") from exc

    def read_local(group: Any, name: str) -> Any:
        dataset = group[name]
        if (not isinstance(dataset, h5py.Dataset) or dataset.file != group.file
                or dataset.external or dataset.is_virtual):
            raise ValueError(f"COSCI checkpoint data {name} must reside in the native file")
        return dataset[...]

    ordinal, wfx = _wfx_matrix(wfx_path, np)
    size = wfx.shape[0]
    try:
        with h5py.File(checkpoint, "r") as native:
            source = native["result/cosci_trdm"]
            group = source[f"symmetry_results/{symmetry}"]
            if source.file != native or group.file != native:
                raise ValueError("COSCI native root group must reside in the checkpoint")
            maps = read_local(source, "active_to_spinor")
            pair_class = read_local(source, "kp_class")
            roots = read_local(group, "state_root")
            if any(a.ndim != 1 or a.dtype.kind not in "iu" for a in (maps, pair_class, roots)):
                raise ValueError("COSCI native orbital maps and roots must be integer vectors")
            if (not maps.size or pair_class.size * 2 != size
                    or np.any(maps < 1) or np.any(maps > size)
                    or not np.isin(pair_class, [-1, 0, 1]).all()):
                raise ValueError("COSCI native orbital maps do not match the WFX spinor basis")
            active = maps.astype(np.intp) - 1
            expected_active = np.flatnonzero(np.repeat(pair_class == 1, 2))
            if not np.array_equal(np.sort(active), expected_active):
                raise ValueError("COSCI native active spinors and Kramers pair map disagree")
            match = np.flatnonzero(roots == root)
            if match.size != 1:
                raise ValueError("COSCI native checkpoint lacks one unique requested root")
            shape = (roots.size, active.size, active.size)
            part_re = read_local(group, "dm1_re").reshape(shape)[match[0]]
            part_im = read_local(group, "dm1_im").reshape(shape)[match[0]]
    except (KeyError, OSError, TypeError) as exc:
        raise ValueError(f"Cannot read the selected COSCI native density from {checkpoint}") from exc

    native_matrix = np.zeros_like(wfx)
    inactive = np.flatnonzero(np.repeat(pair_class == -1, 2))
    native_matrix[inactive, inactive] = 1.0
    native_matrix[np.ix_(active, active)] = part_re + 1j * part_im
    tolerance = 1.0e-12
    delta = float(np.max(np.abs(native_matrix - wfx)))
    if not np.isfinite(delta) or delta > tolerance:
        raise ValueError(f"COSCI native root {root} symmetry {symmetry} and WFX spinor 1-RDM differ "
                         f"(maximum absolute difference {delta:.6g})")
    return {"dimension": size, "max_abs_difference": delta,
            "absolute_tolerance": tolerance, "wfx_ordinal": ordinal}
