#!/usr/bin/env python3
# Copyright (C) 2026 Eric Brown
"""Resumable serial DIRAC -> libaim / AIM HDF5 (aim_h5 v1.0) test-suite campaign driver.

Runs selected or all 326 subdirectories of /home/ecbrown/src/dirac/test/ serially
without modifying /home/ecbrown/src/dirac or /home/ecbrown/src/QTAIM.

For each DIRAC `pam` invocation, a non-invasive shim in a temporary wrapper
directory sets DIRAC_PGA_EXPORT_2RDM=1 and appends --wfx --aimh5 (unless
already present), copies every produced *.wfx / *.aim.h5 pair into
upload/zoo/dirac/tests/<test_name>/, and invokes `aim/build/bin/aim run`
with `--iqa auto --ints 1` to generate all 4 deliverables per molecule:
  <mol_key>.in.wfx
  <mol_key>.out.wfx
  <mol_key>.in.aimh5
  <mol_key>.out.aimh5
plus `<mol_key>.aim.json` and `aim verify` verification on both `.out.aimh5` and
`.out.wfx`.

Writes live campaign progress atomically to:
  upload/zoo/dirac/campaign_manifest.json
  upload/zoo/dirac/CAMPAIGN_STATUS.md
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from typing import Any


AIM_ROOT = Path(__file__).resolve().parents[1]
AIM_CLI = AIM_ROOT / "build" / "bin" / "aim"
DIRAC_ROOT = Path("/home/ecbrown/src/dirac")
DIRAC_BUILD = DIRAC_BUILD_DEFAULT = DIRAC_ROOT / "build_ecbrown"
OUT_ROOT = AIM_ROOT / "upload" / "zoo" / "dirac"
TESTS_OUT_ROOT = OUT_ROOT / "tests"
SCRATCH_ROOT = OUT_ROOT / "_scratch"
MANIFEST_PATH = OUT_ROOT / "campaign_manifest.json"
STATUS_MD_PATH = OUT_ROOT / "CAMPAIGN_STATUS.md"

TIER_ORDER = ("short", "medium", "long", "verylong", "unregistered")

NON_RUNNABLE_SUPPORT_DIRS = {
    "FIXME",
    "__pycache__",
    "exacorr_summit",
    "reorder_matrix",
    "runtest",
    "testdata",
    "visual_3d_rspB_dc_dft_rkbimp_lao_micd_specific",
}

LUCITA_MPI_NAN_DIRS = {
    "lucita_large",
    "lucita_q_corrections",
    "lucita_short",
}


def _run_pgroup_timeout(
    cmd: list[str],
    *,
    cwd: Path | None,
    env: dict[str, str] | None,
    timeout: int,
) -> tuple[int, str, bool]:
    """Run cmd in its own process group so timeouts terminate pam/prte/dirac.x descendants."""
    proc = subprocess.Popen(
        cmd,
        cwd=str(cwd) if cwd is not None else None,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
        start_new_session=True,
    )
    try:
        out, _ = proc.communicate(timeout=timeout)
        return proc.returncode, out or "", False
    except subprocess.TimeoutExpired:
        for sig, wait_s in ((signal.SIGTERM, 3), (signal.SIGKILL, 5)):
            try:
                os.killpg(proc.pid, sig)
            except ProcessLookupError:
                break
            except OSError:
                break
            try:
                out, _ = proc.communicate(timeout=wait_s)
                return -9, out or "", True
            except subprocess.TimeoutExpired:
                continue
        proc.kill()
        out, _ = proc.communicate()
        return -9, out or "", True


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_head(repo: Path) -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True, timeout=5
        ).strip()
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def git_dirty_porcelain(repo: Path) -> list[str]:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo), "status", "--porcelain"], text=True, timeout=10
        )
        return [line for line in out.splitlines() if line.strip()]
    except (OSError, subprocess.SubprocessError):
        return []


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def atomic_write_json(path: Path, data: Any) -> None:
    atomic_write_text(path, json.dumps(data, indent=2, ensure_ascii=False) + "\n")


def ctest_names(dirac_build: Path, label: str | None = None) -> set[str]:
    cmd = ["ctest", "--test-dir", str(dirac_build), "-N"]
    if label:
        cmd.extend(["-L", f"^{label}$"])
    out = subprocess.check_output(cmd, text=True, timeout=15)
    return set(re.findall(r"Test\s+#\d+:\s+(\S+)", out))


def discover_dirac_tests(dirac_root: Path, dirac_build: Path) -> list[tuple[str, str]]:
    """Return ordered list of (test_name, tier)."""
    test_dirs = sorted(
        p.name for p in (dirac_root / "test").iterdir() if p.is_dir()
    )
    all_ct = ctest_names(dirac_build)
    short_ct = ctest_names(dirac_build, "short")
    med_ct = ctest_names(dirac_build, "medium")
    long_ct = ctest_names(dirac_build, "long")
    vlong_ct = ctest_names(dirac_build, "verylong")

    tiered: list[tuple[str, str]] = []
    seen: set[str] = set()

    def add_group(tier_name: str, names: list[str]) -> None:
        for nm in names:
            if nm not in seen:
                seen.add(nm)
                tiered.append((nm, tier_name))

    add_group("short", [d for d in test_dirs if d in short_ct])
    add_group("medium", [d for d in test_dirs if d in med_ct and d not in seen])
    add_group("long", [d for d in test_dirs if d in long_ct and d not in seen])
    add_group("verylong", [d for d in test_dirs if d in vlong_ct and d not in seen])
    add_group("long", [d for d in test_dirs if d in all_ct and d not in seen])
    add_group("unregistered", [d for d in test_dirs if d not in seen])
    return tiered


PAM_WRAPPER_TEMPLATE = r'''#!/usr/bin/env python3
"""Non-invasive pam shim capturing *.wfx and *.aim.h5 for the AIM DIRAC campaign."""

import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time

REAL_PAM = __REAL_PAM__
DIRAC_EXE = __DIRAC_EXE__


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        while True:
            b = fp.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def snapshot_outputs(cwd):
    snap = {}
    for fn in sorted(os.listdir(cwd)):
        if fn.endswith(".tmp") or ".tmp." in fn or ".selected-" in fn:
            continue
        if fn.endswith(".wfx") or fn.endswith(".aim.h5") or fn.endswith(".aimh5"):
            p = os.path.join(cwd, fn)
            if os.path.isfile(p):
                st = os.stat(p)
                snap[fn] = (st.st_mtime_ns, st.st_size)
    return snap


def sanitize_stem(name):
    out = []
    for ch in name:
        out.append(ch if (ch.isalnum() or ch in "._-") else "_")
    return "".join(out).strip("_") or "mol"


def main():
    args = list(sys.argv[1:])
    capture_dir = os.environ["AIM_CAMPAIGN_CAPTURE_DIR"]
    scratch_root = os.environ["AIM_CAMPAIGN_SCRATCH_DIR"]
    os.makedirs(capture_dir, exist_ok=True)
    os.makedirs(scratch_root, exist_ok=True)

    seq_file = os.path.join(capture_dir, ".seq")
    try:
        with open(seq_file, "r", encoding="utf-8") as fp:
            seq = int(fp.read().strip() or "0") + 1
    except OSError:
        seq = 1
    with open(seq_file, "w", encoding="utf-8") as fp:
        fp.write(str(seq))

    pam_scratch = os.path.join(scratch_root, f"pam_{seq:03d}")
    os.makedirs(pam_scratch, exist_ok=True)

    aim_h5_flags = {"--aim_h5", "--aim-h5", "--aimh5"}
    has_dirac = any(a == "--dirac" or a.startswith("--dirac=") for a in args)
    has_wfx = any(a == "--wfx" for a in args)
    has_aim_h5 = any(a in aim_h5_flags for a in args)
    has_section = any(a == "--wfx-section" or a.startswith("--wfx-section=") for a in args)
    has_scratch = any(
        a == "--scratch" or a.startswith("--scratch=") or
        a == "--scratchfull" or a.startswith("--scratchfull=")
        for a in args
    )

    fwd_args = []
    for a in args:
        if a.startswith("--dirac="):
            fwd_args.append(f"--dirac={DIRAC_EXE}")
        elif a in aim_h5_flags:
            if "--aimh5" not in fwd_args:
                fwd_args.append("--aimh5")
        else:
            fwd_args.append(a)
    if not has_dirac:
        fwd_args.append(f"--dirac={DIRAC_EXE}")
    if not has_section and not has_wfx:
        fwd_args.append("--wfx")
    if not has_aim_h5:
        fwd_args.append("--aimh5")

    env = os.environ.copy()
    wrapper_dir = os.path.dirname(os.path.abspath(__file__))
    env["PATH"] = wrapper_dir + os.pathsep + env.get("PATH", "")
    env["DIRAC_PGA_EXPORT_2RDM"] = "1"
    if not has_scratch:
        env["DIRAC_TMPDIR"] = pam_scratch

    cwd = os.getcwd()
    before = snapshot_outputs(cwd)
    t0 = time.monotonic()
    rc = 1
    try:
        proc = subprocess.run([sys.executable, REAL_PAM] + fwd_args, env=env)
        rc = proc.returncode
    finally:
        elapsed = time.monotonic() - t0
        after = snapshot_outputs(cwd)
        changed_wfx = [
            fn for fn in sorted(after)
            if fn.endswith(".wfx") and (fn not in before or after[fn] != before[fn])
        ]
        # Prefer explicit output wfx over raw DIRAC.wfx when both exist in the same invocation
        non_generic = [fn for fn in changed_wfx if fn != "DIRAC.wfx"]
        if non_generic:
            changed_wfx = non_generic

        captured = []
        for fn in changed_wfx:
            stem = fn[:-4]
            wfx_src = os.path.join(cwd, fn)
            if os.path.getsize(wfx_src) <= 0:
                continue
            h5_src = None
            for cand_h5 in (
                stem + ".aimh5",
                stem + ".aim.h5",
                "DIRAC.aimh5",
                "DIRAC.aim.h5",
            ):
                p_cand = os.path.join(cwd, cand_h5)
                if os.path.isfile(p_cand):
                    h5_src = p_cand
                    break
            base = f"{seq:02d}_{sanitize_stem(stem)}"
            wfx_dst = os.path.join(capture_dir, base + ".in.wfx")
            shutil.copy2(wfx_src, wfx_dst)
            h5_dst = None
            h5_sha = None
            if h5_src and os.path.getsize(h5_src) > 0:
                h5_dst = os.path.join(capture_dir, base + ".in.aimh5")
                shutil.copy2(h5_src, h5_dst)
                h5_sha = sha256(h5_dst)
            captured.append({
                "seq": seq,
                "key": base,
                "stem": sanitize_stem(stem),
                "source_wfx": fn,
                "in_wfx": os.path.basename(wfx_dst),
                "in_wfx_sha256": sha256(wfx_dst),
                "in_h5": os.path.basename(h5_dst) if h5_dst else None,
                "in_h5_sha256": h5_sha,
            })

        # Handle HDF5-only export fallback if an aimh5 / aim.h5 changed without a .wfx
        if not captured:
            changed_h5 = [
                fn for fn in sorted(after)
                if (fn.endswith(".aim.h5") or fn.endswith(".aimh5"))
                and (fn not in before or after[fn] != before[fn])
            ]
            non_gen_h5 = [fn for fn in changed_h5 if fn not in ("DIRAC.aim.h5", "DIRAC.aimh5")]
            if non_gen_h5:
                changed_h5 = non_gen_h5
            for fn in changed_h5:
                stem = fn[:-7] if fn.endswith(".aim.h5") else fn[:-6]
                h5_src = os.path.join(cwd, fn)
                if os.path.getsize(h5_src) <= 0:
                    continue
                base = f"{seq:02d}_{sanitize_stem(stem)}"
                h5_dst = os.path.join(capture_dir, base + ".in.aimh5")
                shutil.copy2(h5_src, h5_dst)
                captured.append({
                    "seq": seq,
                    "key": base,
                    "stem": sanitize_stem(stem),
                    "source_wfx": None,
                    "in_wfx": None,
                    "in_wfx_sha256": None,
                    "in_h5": os.path.basename(h5_dst),
                    "in_h5_sha256": sha256(h5_dst),
                })

        record = {
            "seq": seq,
            "pam_args": args,
            "returncode": rc,
            "wall_sec": round(elapsed, 3),
            "captured": captured,
        }
        with open(os.path.join(capture_dir, "captures.jsonl"), "a", encoding="utf-8") as fp:
            fp.write(json.dumps(record) + "\n")
        shutil.rmtree(pam_scratch, ignore_errors=True)

    sys.exit(rc)


if __name__ == "__main__":
    main()
'''


def build_wrapper_bin(dirac_root: Path, dirac_build: Path, bin_dir: Path) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)
    for entry in dirac_build.iterdir():
        if entry.name == "pam":
            continue
        link = bin_dir / entry.name
        if link.exists() or link.is_symlink():
            link.unlink()
        link.symlink_to(entry)
    conv = dirac_root / "utils" / "dirac_to_expanded_wfx.py"
    conv_link = bin_dir / "dirac_to_expanded_wfx.py"
    if conv_link.exists() or conv_link.is_symlink():
        conv_link.unlink()
    if conv.is_file():
        conv_link.symlink_to(conv)

    pam_text = (
        PAM_WRAPPER_TEMPLATE
        .replace("__REAL_PAM__", repr(str(dirac_build / "pam")))
        .replace("__DIRAC_EXE__", repr(str(dirac_build / "dirac.x")))
    )
    pam_path = bin_dir / "pam"
    pam_path.write_text(pam_text, encoding="utf-8")
    pam_path.chmod(0o755)

    cp_shim = bin_dir / "cp"
    cp_shim.write_text(
        "#!/usr/bin/env bash\n"
        "/usr/bin/cp \"$@\"\n"
        "rc=$?\n"
        "if [ $rc -eq 0 ] && [ $# -ge 2 ]; then\n"
        "  dst=\"${@: -1}\"\n"
        "  case \"$dst\" in\n"
        "    *.h5)\n"
        "      if [ -f \"$dst\" ] && [ -x /usr/bin/h5clear ]; then\n"
        "        /usr/bin/h5clear -s \"$dst\" >/dev/null 2>&1 || true\n"
        "      fi\n"
        "      ;;\n"
        "  esac\n"
        "fi\n"
        "exit $rc\n",
        encoding="utf-8",
    )
    cp_shim.chmod(0o755)


def write_status_markdown(manifest: dict[str, Any]) -> None:
    counts = manifest["counts"]
    lines = [
        "# DIRAC Serial Test Suite — `libaim 0.0.1` / `AIM HDF5` Campaign Status",
        "",
        f"- **Updated:** `{manifest['updated_utc']}`",
        f"- **AIM Git SHA:** `{manifest['aim_git_sha']}` (`libaim {manifest['aim_version']}`)",
        f"- **DIRAC Git SHA:** `{manifest['dirac_git_sha']}` (`aim` branch; `build_ecbrown` `ENABLE_AIM_WFX=ON`, `ENABLE_AIM_H5=ON`, `ENABLE_AIM_DIRECT=OFF`)",
        f"- **Totals ({counts['done']} / {counts['total_dirs']} directories processed):**",
        f"  - `completed`: **{counts['completed']}**",
        f"  - `completed_with_warning`: **{counts['completed_with_warning']}**",
        f"  - `dirac_no_wfx`: **{counts['dirac_no_wfx']}**",
        f"  - `skipped_disabled`: **{counts['skipped_disabled']}**",
        f"  - `support_or_notest`: **{counts['support_or_notest']}**",
        f"  - `dirac_failed`: **{counts['dirac_failed']}**",
        f"  - `aim_failed`: **{counts['aim_failed']}**",
        f"  - Total exported & verified molecules (`4` files each): **{counts['total_molecules']}** (`IQA={counts['iqa_molecules']}`, `4c={counts['four_c_molecules']}`)",
        "",
        "## Tier Breakdown",
        "",
        "| Tier | Processed | Total | Completed | Warnings | No-WFX | Skipped | Support | Failed | Molecules |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for tier in TIER_ORDER:
        t_rows = [r for r in manifest["tests"].values() if r["tier"] == tier]
        t_tot = manifest["tier_totals"].get(tier, len(t_rows))
        lines.append(
            f"| `{tier}` | {len(t_rows)} | {t_tot} | "
            f"{sum(r['status'] == 'completed' for r in t_rows)} | "
            f"{sum(r['status'] == 'completed_with_warning' for r in t_rows)} | "
            f"{sum(r['status'] == 'dirac_no_wfx' for r in t_rows)} | "
            f"{sum(r['status'] == 'skipped_disabled' for r in t_rows)} | "
            f"{sum(r['status'] == 'support_or_notest' for r in t_rows)} | "
            f"{sum(r['status'] in ('dirac_failed', 'aim_failed') for r in t_rows)} | "
            f"{sum(len(r.get('molecules', [])) for r in t_rows)} |"
        )

    interesting = [
        r for r in manifest["tests"].values()
        if r["status"] in ("completed", "completed_with_warning", "aim_failed", "dirac_failed")
    ]
    if interesting:
        lines.extend([
            "",
            "## Processed Test Details",
            "",
            "| Test | Tier | Status | DIRAC s | Mols | Sample Molecule Metrics / Note |",
            "| --- | --- | --- | ---: | ---: | --- |",
        ])
        for r in sorted(interesting, key=lambda x: (TIER_ORDER.index(x["tier"]), x["name"])):
            mols = r.get("molecules", [])
            if mols:
                m0 = mols[0]
                iqa_s = f"{m0['sum_E_IQA']:.4f}" if m0.get("sum_E_IQA") is not None else "n/a"
                note = (
                    f"`{m0['key']}` CPs={m0.get('counts_nbrc')} chi={m0.get('euler')} "
                    f"sum_N={m0.get('sum_N', 0):.5f} IQA={iqa_s} ({m0.get('wall_sec', 0):.2f}s)"
                )
                if len(mols) > 1:
                    note += f" (+{len(mols) - 1} more)"
            else:
                note = (r.get("reason") or r.get("error") or "")[:90]
            lines.append(
                f"| `{r['name']}` | `{r['tier']}` | `{r['status']}` | {r.get('dirac_wall_sec', 0):.1f} | {len(mols)} | {note} |"
            )

    atomic_write_text(STATUS_MD_PATH, "\n".join(lines) + "\n")


def rebuild_manifest(
    tiered: list[tuple[str, str]],
    existing_tests: dict[str, Any],
    aim_sha: str,
    dirac_sha: str,
) -> dict[str, Any]:
    tier_totals = {t: sum(1 for _, tr in tiered if tr == t) for t in TIER_ORDER}
    tests_vals = list(existing_tests.values())
    mols_all = [m for r in tests_vals for m in r.get("molecules", [])]
    manifest = {
        "schema": "aim.dirac_campaign.v1",
        "updated_utc": utc_now(),
        "aim_version": "0.0.1",
        "aim_git_sha": aim_sha,
        "dirac_git_sha": dirac_sha,
        "tier_totals": tier_totals,
        "counts": {
            "total_dirs": len(tiered),
            "done": len(existing_tests),
            "completed": sum(r["status"] == "completed" for r in tests_vals),
            "completed_with_warning": sum(r["status"] == "completed_with_warning" for r in tests_vals),
            "dirac_no_wfx": sum(r["status"] == "dirac_no_wfx" for r in tests_vals),
            "skipped_disabled": sum(r["status"] == "skipped_disabled" for r in tests_vals),
            "support_or_notest": sum(r["status"] == "support_or_notest" for r in tests_vals),
            "dirac_failed": sum(r["status"] == "dirac_failed" for r in tests_vals),
            "aim_failed": sum(r["status"] == "aim_failed" for r in tests_vals),
            "total_molecules": len(mols_all),
            "iqa_molecules": sum(1 for m in mols_all if m.get("has_iqa") == 1),
            "four_c_molecules": sum(1 for m in mols_all if m.get("is_4c") == 1),
        },
        "tests": existing_tests,
    }
    atomic_write_json(MANIFEST_PATH, manifest)
    write_status_markdown(manifest)
    return manifest


def run_one_test(
    test_name: str,
    tier: str,
    aim_cli: Path,
    dirac_root: Path,
    dirac_build: Path,
    aim_sha: str,
    dirac_timeout: int,
    aim_timeout: int,
) -> dict[str, Any]:
    test_src_dir = dirac_root / "test" / test_name
    test_script = test_src_dir / "test"
    out_dir = TESTS_OUT_ROOT / test_name
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if test_name in NON_RUNNABLE_SUPPORT_DIRS or not test_script.is_file():
        res = {
            "name": test_name,
            "tier": tier,
            "status": "support_or_notest",
            "reason": "no runnable test script" if not test_script.is_file() else "support directory",
            "aim_git_sha": aim_sha,
            "molecules": [],
            "updated_utc": utc_now(),
        }
        atomic_write_json(out_dir / "summary.json", res)
        return res

    if test_name in LUCITA_MPI_NAN_DIRS:
        res = {
            "name": test_name,
            "tier": tier,
            "status": "skipped_disabled",
            "reason": "upstream DIRAC VAR_MPI2 LUCITA MICDV6_par NaN Jacobi hang on 1 MPI rank",
            "aim_git_sha": aim_sha,
            "molecules": [],
            "updated_utc": utc_now(),
        }
        atomic_write_json(out_dir / "summary.json", res)
        return res

    # Special standalone CTests invoked outside pam in utils/
    test_scratch = SCRATCH_ROOT / test_name
    if test_scratch.exists():
        shutil.rmtree(test_scratch)
    wrapper_bin = test_scratch / "bin"
    work_dir = test_scratch / "work"
    capture_dir = test_scratch / "captures"
    pam_scr_dir = test_scratch / "pam_scr"
    work_dir.mkdir(parents=True, exist_ok=True)
    capture_dir.mkdir(parents=True, exist_ok=True)
    pam_scr_dir.mkdir(parents=True, exist_ok=True)
    build_wrapper_bin(dirac_root, dirac_build, wrapper_bin)

    env = os.environ.copy()
    env["PATH"] = f"{wrapper_bin}:{env.get('PATH', '')}"
    env["AIM_CAMPAIGN_CAPTURE_DIR"] = str(capture_dir)
    env["AIM_CAMPAIGN_SCRATCH_DIR"] = str(pam_scr_dir)
    env["DIRAC_TMPDIR"] = str(pam_scr_dir)
    env["DIRAC_PGA_EXPORT_2RDM"] = "1"
    if test_name in ("mcscf_energy", "krci_short"):
        env["ONLY_GASCIP"] = "ON"

    dirac_log_path = out_dir / "dirac_test.log"
    dirac_rc = -1
    dirac_timed_out = False
    t0 = time.monotonic()

    try:
        cmd = [
            sys.executable,
            str(test_script),
            f"--binary-dir={wrapper_bin}",
            f"--work-dir={work_dir}",
            "--verbose",
        ]
        dirac_rc, out_txt, dirac_timed_out = _run_pgroup_timeout(
            cmd, cwd=test_src_dir, env=env, timeout=dirac_timeout
        )
        if dirac_timed_out:
            out_txt += f"\n[CAMPAIGN TIMEOUT after {dirac_timeout}s]\n"
        dirac_log_path.write_text(out_txt, encoding="utf-8", errors="replace")

        dirac_wall = time.monotonic() - t0
        log_txt = dirac_log_path.read_text(encoding="utf-8", errors="replace") if dirac_log_path.is_file() else ""

        captures_file = capture_dir / "captures.jsonl"
        pam_records: list[dict[str, Any]] = []
        if captures_file.is_file():
            for line in captures_file.read_text(encoding="utf-8").splitlines():
                if line.strip():
                    pam_records.append(json.loads(line))

        raw_mols: list[dict[str, Any]] = []
        seen_wfx_sha: set[str] = set()
        seen_h5_sha: set[str] = set()
        for rec in pam_records:
            for item in rec.get("captured", []):
                w_sha = item.get("in_wfx_sha256")
                h_sha = item.get("in_h5_sha256")
                if w_sha and w_sha in seen_wfx_sha:
                    continue
                if not w_sha and h_sha and h_sha in seen_h5_sha:
                    continue
                if w_sha:
                    seen_wfx_sha.add(w_sha)
                if h_sha:
                    seen_h5_sha.add(h_sha)
                raw_mols.append(item)

        # Clean up non-essential names when only 1 distinct molecule exists; keep unique keys when >1
        stem_counts: dict[str, int] = {}
        for item in raw_mols:
            st = item["stem"]
            stem_counts[st] = stem_counts.get(st, 0) + 1

        molecules: list[dict[str, Any]] = []
        any_aim_fail = False
        any_warning = False

        for idx, item in enumerate(raw_mols):
            st = item["stem"]
            mol_key = st if stem_counts[st] == 1 else item["key"]
            in_wfx_out = out_dir / f"{mol_key}.in.wfx"
            in_h5_out = out_dir / f"{mol_key}.in.aimh5"
            out_h5_out = out_dir / f"{mol_key}.out.aimh5"
            out_wfx_out = out_dir / f"{mol_key}.out.wfx"
            aim_json_out = out_dir / f"{mol_key}.aim.json"

            if item.get("in_wfx"):
                shutil.copy2(capture_dir / item["in_wfx"], in_wfx_out)
            if item.get("in_h5"):
                shutil.copy2(capture_dir / item["in_h5"], in_h5_out)

            run_cmd = [
                str(aim_cli),
                "run",
                "--out-aimh5", str(out_h5_out),
                "--out-wfx", str(out_wfx_out),
                "--iqa", "auto",
                "--ints", "1",
                "--json", str(aim_json_out),
                "--in-wfx", str(in_wfx_out),
                "--in-aimh5", str(in_h5_out),
            ]
            aim_log = ""
            try:
                aproc = subprocess.run(
                    run_cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    timeout=aim_timeout,
                )
                aim_log = aproc.stdout or ""
                if aproc.returncode != 0:
                    any_aim_fail = True
                    molecules.append({
                        "key": mol_key,
                        "status": "aim_failed",
                        "aim_rc": aproc.returncode,
                        "error": aim_log[-400:],
                    })
                    continue

                v_h5 = subprocess.run(
                    [str(aim_cli), "verify", str(out_h5_out)],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    timeout=60,
                )
                v_wfx = subprocess.run(
                    [str(aim_cli), "verify", str(out_wfx_out)],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    timeout=120,
                )
                if v_h5.returncode != 0 or v_wfx.returncode != 0:
                    any_aim_fail = True
                    molecules.append({
                        "key": mol_key,
                        "status": "aim_failed",
                        "verify_h5_rc": v_h5.returncode,
                        "verify_wfx_rc": v_wfx.returncode,
                        "error": ((v_h5.stdout or "") + (v_wfx.stdout or ""))[-400:],
                    })
                    continue

                for req_p in (in_wfx_out, out_wfx_out, in_h5_out, out_h5_out, aim_json_out):
                    if not req_p.is_file() or req_p.stat().st_size <= 0:
                        raise RuntimeError(f"missing deliverable {req_p.name}")

                mdata = json.loads(aim_json_out.read_text(encoding="utf-8"))
                mdata["key"] = mol_key
                mdata["files"] = {
                    "in_wfx": in_wfx_out.name,
                    "out_wfx": out_wfx_out.name,
                    "in_h5": in_h5_out.name,
                    "out_h5": out_h5_out.name,
                    "json": aim_json_out.name,
                }
                _tools_dir = str(Path(__file__).resolve().parent)
                if _tools_dir not in sys.path:
                    sys.path.insert(0, _tools_dir)
                from aim_output_audit import audit_aim_deliverables

                audit_issues = audit_aim_deliverables(
                    in_wfx_out, in_h5_out, out_h5_out, out_wfx_out, aim_json_out
                )
                if audit_issues:
                    mdata["audit_issues"] = audit_issues
                    any_warning = True
                if mdata.get("run_rc") != 0 or mdata.get("n_unconverged_basins", 0) > 0:
                    any_warning = True
                molecules.append(mdata)
            except (subprocess.TimeoutExpired, OSError, RuntimeError, ValueError) as exc:
                any_aim_fail = True
                molecules.append({
                    "key": mol_key,
                    "status": "aim_failed",
                    "error": f"{exc}\n{aim_log[-300:]}",
                })

        disabled_markers = (
            "is not built",
            "requires MPI",
            "only available in parallel",
            "not compiled with",
            "ExaCorr",
            "PCMSolver",
            "MRCC",
            "OpenRSP",
            "PEI",
            "not supported in serial",
            "Skipping",
        )
        if any_aim_fail:
            status = "aim_failed"
            reason = "one or more AIM runs/verifications failed"
        elif molecules:
            if dirac_rc == 0 and not dirac_timed_out and not any_warning:
                status = "completed"
                reason = "DIRAC + 4-file AIM pipeline verified"
            else:
                status = "completed_with_warning"
                reasons = []
                if dirac_timed_out:
                    reasons.append(f"dirac_timeout({dirac_timeout}s)")
                elif dirac_rc != 0:
                    reasons.append(f"dirac_rc={dirac_rc}")
                if any_warning:
                    reasons.append("AIM_ERR_CONVERGE_or_unconverged_basin")
                    first_audit = next((m.get("audit_issues") for m in molecules if m.get("audit_issues")), None)
                    if first_audit:
                        reasons.append("AIM_OUTPUT_AUDIT: " + "; ".join(first_audit[:2]))
                reason = "; ".join(reasons)
        elif dirac_timed_out:
            status = "dirac_failed"
            reason = f"DIRAC timed out after {dirac_timeout}s with no WFX"
        elif dirac_rc != 0:
            if any(m in log_txt for m in disabled_markers) or test_name.startswith(("exacorr_", "pe_", "pde_")):
                status = "skipped_disabled"
                reason = "requires disabled DIRAC build feature or MPI"
            else:
                status = "dirac_failed"
                reason = f"DIRAC exited with rc={dirac_rc} and produced no WFX"
        else:
            status = "dirac_no_wfx"
            reason = "DIRAC passed (utility/non-density/ECP test produced no exportable WFX)"

        res = {
            "name": test_name,
            "tier": tier,
            "status": status,
            "reason": reason,
            "dirac_rc": dirac_rc,
            "dirac_timed_out": dirac_timed_out,
            "dirac_wall_sec": round(dirac_wall, 3),
            "pam_calls": len(pam_records),
            "aim_git_sha": aim_sha,
            "molecules": molecules,
            "updated_utc": utc_now(),
        }
        atomic_write_json(out_dir / "summary.json", res)
        return res
    finally:
        shutil.rmtree(test_scratch, ignore_errors=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run AIM on DIRAC test suite serially.")
    parser.add_argument("--tests", help="Comma-separated test directory names")
    parser.add_argument(
        "--tier",
        default="all",
        choices=("short", "medium", "long", "verylong", "unregistered", "all"),
        help="Tier to run (default: all)",
    )
    parser.add_argument("--resume", action="store_true", help="Skip tests already recorded in campaign_manifest.json")
    parser.add_argument("--force", action="store_true", help="Re-run even if already present")
    parser.add_argument(
        "--stop-on-problem",
        action="store_true",
        help="Exit immediately with code 3 on any test failure or output audit warning",
    )
    parser.add_argument("--max-tests", type=int, default=0, help="Optional cap on number of tests executed in this invocation")
    parser.add_argument("--dirac-timeout", type=int, default=1800, help="Per-test DIRAC timeout in seconds")
    parser.add_argument("--aim-timeout", type=int, default=3600, help="Per-molecule AIM timeout in seconds")
    args = parser.parse_args()

    if not AIM_CLI.is_file():
        print(f"ERROR: missing AIM CLI {AIM_CLI}", file=sys.stderr)
        return 1

    TESTS_OUT_ROOT.mkdir(parents=True, exist_ok=True)
    SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)

    aim_sha = git_head(AIM_ROOT)
    dirac_sha = git_head(DIRAC_ROOT)
    dirac_dirty_before = git_dirty_porcelain(DIRAC_ROOT)

    tiered = discover_dirac_tests(DIRAC_ROOT, DIRAC_BUILD)
    existing_tests: dict[str, Any] = {}
    if MANIFEST_PATH.is_file():
        old_m = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        existing_tests = old_m.get("tests", {})

    if args.tests:
        wanted = [t.strip() for t in args.tests.split(",") if t.strip()]
        tier_map = dict(tiered)
        queue = [(t, tier_map.get(t, "unregistered")) for t in wanted]
    elif args.tier == "all":
        queue = tiered
    else:
        queue = [(nm, tr) for nm, tr in tiered if tr == args.tier]

    print(
        f"[campaign] aim_sha={aim_sha[:10]} dirac_sha={dirac_sha[:10]} "
        f"queue={len(queue)} total_dirs={len(tiered)} resume={args.resume}",
        flush=True,
    )

    executed = 0
    for nm, tr in queue:
        if args.resume and not args.force and nm in existing_tests:
            continue
        if args.max_tests > 0 and executed >= args.max_tests:
            break
        print(f"==> [{executed + 1}] {nm} ({tr}) ...", flush=True)
        res = run_one_test(
            nm, tr, AIM_CLI, DIRAC_ROOT, DIRAC_BUILD, aim_sha,
            args.dirac_timeout, args.aim_timeout,
        )
        existing_tests[nm] = res
        manifest = rebuild_manifest(tiered, existing_tests, aim_sha, dirac_sha)
        c = manifest["counts"]
        print(
            f"    {res['status']} | mols={len(res['molecules'])} | dirac={res.get('dirac_wall_sec', 0):.1f}s | "
            f"progress={c['done']}/{c['total_dirs']} (ok={c['completed']} warn={c['completed_with_warning']} "
            f"nowfx={c['dirac_no_wfx']} skip={c['skipped_disabled']} fail={c['dirac_failed'] + c['aim_failed']})",
            flush=True,
        )
        executed += 1
        if args.stop_on_problem and res["status"] in ("aim_failed", "completed_with_warning", "dirac_failed"):
            print(f"STOPPING ON PROBLEM: {nm} ({tr}) -> {res['status']}: {res['reason']}", flush=True)
            for m in res.get("molecules", []):
                if m.get("error") or m.get("audit_issues"):
                    print(f"  mol={m.get('key')}: {m.get('audit_issues') or m.get('error')}", flush=True)
            return 3

    dirac_dirty_after = git_dirty_porcelain(DIRAC_ROOT)
    if dirac_dirty_before != dirac_dirty_after:
        print("WARNING: /home/ecbrown/src/dirac git status changed!", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
