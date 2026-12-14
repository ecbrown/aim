# Copyright (C) 2026 Eric Brown
"""upload.py: publish staged data (upload/<slug>/) to https://ftp.ericcbrown.com/pub/AIM/ and sync built HTML (docs/)
to https://ericcbrown.com/AIM/, then verify every published data file (including CORS for both origins) and site page
over HTTPS.

Only on the maintainer's go: --go is required. Files whose SHA-256 already matches are skipped. Nothing on the data
store is deleted unless --prune is given, and then only files under a page's own folder that the build no longer stages.
The record goes to upload/UPLOADED.json.

Usage: tools/upload.py --go [--prune]
"""
import argparse
import hashlib
import json
import os
import shutil
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORIGINS = ("https://ericcbrown.com", "https://ecbrown.github.io")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_local():
    path = os.path.join(ROOT, "site.local.json")
    if not os.path.exists(path):
        sys.exit("site.local.json is missing: it holds this machine's link ids and server folders (copy site.local.example.json)")
    return json.load(open(path, encoding="utf-8"))


def sync_tree(src_dir, dst_dir):
    copied, unchanged = 0, 0
    os.makedirs(dst_dir, exist_ok=True)
    src_entries = set(os.listdir(src_dir))
    for name in sorted(src_entries):
        s_path = os.path.join(src_dir, name)
        d_path = os.path.join(dst_dir, name)
        if os.path.isdir(s_path):
            c, u = sync_tree(s_path, d_path)
            copied += c
            unchanged += u
        else:
            if os.path.exists(d_path) and sha(s_path) == sha(d_path):
                unchanged += 1
            else:
                shutil.copy2(s_path, d_path)
                copied += 1
    for name in list(os.listdir(dst_dir)):
        if name not in src_entries:
            d_path = os.path.join(dst_dir, name)
            if os.path.isdir(d_path):
                shutil.rmtree(d_path)
            else:
                os.remove(d_path)
    return copied, unchanged


def staged_files(root):
    """Yield regular files below a page folder with slash-separated relative paths."""
    for folder, directories, names in os.walk(root):
        directories.sort()
        for name in sorted(names):
            path = os.path.join(folder, name)
            if os.path.isfile(path):
                yield path, os.path.relpath(path, root).replace(os.sep, "/")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--go", action="store_true", help="required: the maintainer's go to publish staged data and site")
    ap.add_argument("--prune", action="store_true", help="also remove data-host files the build no longer stages")
    args = ap.parse_args()
    if not args.go:
        sys.exit("refusing: uploading publishes outward; pass --go only with the maintainer's go")

    site = json.load(open(os.path.join(ROOT, "site.json"), encoding="utf-8"))
    local = load_local()
    host = site["data_host"]
    src = os.path.join(ROOT, "upload")
    docs = os.path.join(ROOT, "docs")
    dst = local.get("data_host", {}).get("local_dir")
    base = host["base"].rstrip("/") + "/"
    if not os.path.isdir(docs):
        sys.exit("docs/ is missing: run tools/build_site.py first")
    if not (dst and os.path.isdir(dst)):
        sys.exit(f"the served data folder {dst!r} is missing")

    zoo_page = next((page for page in site.get("pages", []) if page.get("slug") == "zoo/dirac"), None)
    zoo_bundle = ((zoo_page or {}).get("data_cache") or {}).get("bundle")
    staged_zoo_bundle = os.path.join(src, "zoo", "dirac", "dirac-zoo-data.zip")
    if os.path.isfile(staged_zoo_bundle):
        if not zoo_bundle:
            sys.exit("upload/zoo/dirac contains a DIRAC Zoo ZIP but site.json has no frozen bundle descriptor")
        if (os.path.getsize(staged_zoo_bundle) != zoo_bundle.get("bytes")
                or sha(staged_zoo_bundle) != zoo_bundle.get("sha256")):
            sys.exit("upload/zoo/dirac/dirac-zoo-data.zip does not match the frozen site.json SHA-256 and byte count")

    os.makedirs(src, exist_ok=True)
    record, problems = [], []
    for slug in sorted(d for d in os.listdir(src) if os.path.isdir(os.path.join(src, d))):
        page_src = os.path.join(src, slug)
        page_dst = os.path.join(dst, slug)
        os.makedirs(page_dst, exist_ok=True)
        staged = set()
        for a, relative_path in staged_files(page_src):
            staged.add(relative_path)
            b = os.path.join(page_dst, *relative_path.split("/"))
            os.makedirs(os.path.dirname(b), exist_ok=True)
            h = sha(a)
            action = "unchanged" if os.path.exists(b) and sha(b) == h else "copied"
            if action == "copied":
                shutil.copy2(a, b)
            url = base + slug + "/" + relative_path
            cors_map = {}
            status_ok = True
            for orig in ORIGINS:
                req = urllib.request.Request(url, method="HEAD", headers={"Origin": orig})
                try:
                    with urllib.request.urlopen(req, timeout=30) as r:
                        status, length, acao = r.status, r.headers.get("Content-Length"), r.headers.get("Access-Control-Allow-Origin")
                except Exception as e:  # noqa: BLE001
                    status, length, acao = f"error: {e}", None, None
                cors_map[orig] = acao
                if not (status == 200 and str(os.path.getsize(a)) == str(length)):
                    status_ok = False
                    problems.append(f"{url} ({orig}): status {status}, length {length}")
                if acao not in (orig, "*"):
                    problems.append(f"{url}: missing Access-Control-Allow-Origin for {orig} (got {acao!r})")
            record.append({"url": url, "sha256": h, "bytes": os.path.getsize(a), "action": action,
                           "ok": status_ok, "cors": cors_map})
        if args.prune:
            for folder, directories, names in os.walk(page_dst, topdown=False):
                for name in names:
                    path = os.path.join(folder, name)
                    relative_path = os.path.relpath(path, page_dst).replace(os.sep, "/")
                    if relative_path not in staged:
                        os.remove(path)
                        record.append({"url": base + slug + "/" + relative_path, "action": "removed"})
                for name in directories:
                    path = os.path.join(folder, name)
                    if os.path.islink(path):
                        os.remove(path)
                    elif os.path.isdir(path) and not os.listdir(path):
                        os.rmdir(path)

    site_cfg = local.get("site_host") or {}
    site_checks = []
    if site_cfg.get("local_dir"):
        s_copied, s_unchanged = sync_tree(docs, site_cfg["local_dir"])
        site_url = site_cfg.get("url", "https://ericcbrown.com/AIM/").rstrip("/") + "/"
        check_paths = [""] + [sec["slug"] + "/" for sec in site.get("sections", [])] + [
            p["slug"] + "/" for p in site.get("pages", []) if p["review"]["status"] == "passed"
        ]
        for rel in check_paths:
            u = site_url + rel
            req = urllib.request.Request(u, method="HEAD")
            try:
                with urllib.request.urlopen(req, timeout=30) as r:
                    st = r.status
            except Exception as e:  # noqa: BLE001
                st = f"error: {e}"
            if st != 200:
                problems.append(f"{u}: status {st}")
            site_checks.append({"url": u, "status": st})
    else:
        s_copied, s_unchanged = 0, 0

    json.dump({"data_base": base, "data_files": record, "site_copied": s_copied, "site_unchanged": s_unchanged,
               "site_checks": site_checks, "problems": problems},
              open(os.path.join(src, "UPLOADED.json"), "w", encoding="utf-8"), indent=1)
    for pr in problems:
        print("PROBLEM", pr)
    print(f"data: {sum(1 for r in record if r.get('action') == 'copied')} copied, "
          f"{sum(1 for r in record if r.get('action') == 'unchanged')} unchanged | "
          f"site: {s_copied} copied, {s_unchanged} unchanged ({len(site_checks)} HTTPS URLs checked) | "
          f"{len(problems)} problem(s)")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
