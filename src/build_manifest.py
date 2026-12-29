#!/usr/bin/env python3
"""Build or verify SHA-256 manifest.json for the PC-2272 repository."""
import hashlib
import json
import os
import sys

if sys.flags.optimize:
    print("REFUSED: python -O / PYTHONOPTIMIZE is forbidden", file=sys.stderr)
    sys.exit(2)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST_PATH = os.path.join(ROOT, "manifest.json")

EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json"}
EXCLUDE_SUFFIXES = (".pyc", ".pyo", ".o", ".tmp")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def collect_entries():
    entries = {}
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for fn in sorted(filenames):
            if fn in EXCLUDE_FILES or fn.endswith(EXCLUDE_SUFFIXES):
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT).replace(os.sep, "/")
            entries[rel] = {
                "sha256": sha256_file(full),
                "bytes": os.path.getsize(full),
            }
    return entries


def build():
    entries = collect_entries()
    doc = {
        "schema": "pc2272_manifest_v1",
        "problem": "PC-2272",
        "file_count": len(entries),
        "files": entries,
    }
    with open(MANIFEST_PATH, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"MANIFEST_BUILT files={len(entries)}")


def verify():
    with open(MANIFEST_PATH, "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    assert doc["schema"] == "pc2272_manifest_v1"
    expected = doc["files"]
    assert doc["file_count"] == len(expected)
    actual = collect_entries()
    exp_keys = set(expected.keys())
    act_keys = set(actual.keys())
    missing = sorted(exp_keys - act_keys)
    extra = sorted(act_keys - exp_keys)
    if missing or extra:
        print(f"MANIFEST_MISMATCH missing={missing} extra={extra}", file=sys.stderr)
        sys.exit(1)
    bad = []
    for k in sorted(exp_keys):
        if expected[k]["sha256"] != actual[k]["sha256"] or expected[k]["bytes"] != actual[k]["bytes"]:
            bad.append(k)
    if bad:
        print(f"MANIFEST_HASH_MISMATCH files={bad}", file=sys.stderr)
        sys.exit(1)
    print(f"MANIFEST_OK files={len(expected)}")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--build":
        build()
    elif len(sys.argv) == 2 and sys.argv[1] == "--verify":
        verify()
    else:
        print("Usage: build_manifest.py --build | --verify", file=sys.stderr)
        sys.exit(2)
