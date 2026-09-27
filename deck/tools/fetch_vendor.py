"""Download the third-party browser assets into deck/vendor/ for offline use.

The presentation cannot depend on the network: a venue with flaky wifi would
kill the interactive demo. Everything is therefore fetched once and committed.

Uses `requests`, not PowerShell's Invoke-WebRequest/curl -- those fail in this
environment with a schannel credential error.

    cd lectures
    uv run python ../deck/tools/fetch_vendor.py            # download what is missing
    uv run python ../deck/tools/fetch_vendor.py --force     # re-download all
    uv run python ../deck/tools/fetch_vendor.py --verify    # check hashes only

Pyodide packages are verified against the sha256 in pyodide-lock.json.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

import requests

PYODIDE_VERSION = "v0.27.7"
PYODIDE_BASE = f"https://cdn.jsdelivr.net/pyodide/{PYODIDE_VERSION}/full/"
REVEAL_VERSION = "5.2.1"
REVEAL_BASE = f"https://cdn.jsdelivr.net/npm/reveal.js@{REVEAL_VERSION}/"
MATHJAX_BASE = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/"

DECK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VENDOR = os.path.join(DECK, "vendor")

# Pyodide runtime files. Names verified present in the 0.27.7 CDN directory.
PYODIDE_RUNTIME = [
    "pyodide.js",
    "pyodide.mjs",
    "pyodide.asm.js",
    "pyodide.asm.wasm",
    "python_stdlib.zip",
    "pyodide-lock.json",
]

# Python packages to pre-install, with their dependency closure resolved from
# pyodide-lock.json at run time.
PYODIDE_PACKAGES = ["numpy", "scipy"]

# Reveal.js: the files a bare deck needs. Plugin scripts come from the same dist.
REVEAL_FILES = [
    "dist/reveal.js",
    "dist/reveal.css",
    "dist/theme/white.css",
    "dist/theme/black.css",
    "dist/reset.css",
    "plugin/highlight/highlight.js",
    "plugin/highlight/monokai.css",
    "plugin/notes/notes.js",
    "plugin/math/math.js",
]

MATHJAX_FILES = ["tex-svg.js"]


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: str, expect_sha256: str | None = None,
          force: bool = False) -> tuple[str, int]:
    """Download url -> dest unless present. Returns (status, bytes)."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)

    if os.path.exists(dest) and not force:
        size = os.path.getsize(dest)
        if expect_sha256:
            got = sha256_of(dest)
            if got != expect_sha256:
                return f"EXISTS but sha256 mismatch ({got[:12]}…)", size
            return "cached, verified", size
        return "cached", size

    r = requests.get(url, timeout=120)
    r.raise_for_status()
    data = r.content

    if expect_sha256:
        got = hashlib.sha256(data).hexdigest()
        if got != expect_sha256:
            raise ValueError(f"sha256 mismatch for {url}\n  expected {expect_sha256}\n  got      {got}")

    with open(dest, "wb") as f:
        f.write(data)
    return "downloaded", len(data)


def resolve_packages(lock: dict, roots: list[str]) -> list[str]:
    """Dependency closure of `roots`, dependencies first."""
    pkgs = lock["packages"]
    seen: set[str] = set()
    order: list[str] = []

    def visit(name: str) -> None:
        if name in seen or name not in pkgs:
            return
        seen.add(name)
        for dep in pkgs[name].get("depends", []):
            visit(dep)
        order.append(name)

    for root in roots:
        visit(root)
    return order


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-download everything")
    ap.add_argument("--verify", action="store_true", help="only check hashes, download nothing")
    args = ap.parse_args()

    print(f"vendor dir: {VENDOR}")
    print(f"pyodide   : {PYODIDE_VERSION}\n")

    total = 0
    rows: list[tuple[str, str, int]] = []

    # --- Pyodide runtime -----------------------------------------------------
    print("=== Pyodide runtime ===")
    for name in PYODIDE_RUNTIME:
        dest = os.path.join(VENDOR, "pyodide", name)
        if args.verify:
            status = "present" if os.path.exists(dest) else "MISSING"
            size = os.path.getsize(dest) if os.path.exists(dest) else 0
        else:
            status, size = fetch(PYODIDE_BASE + name, dest, force=args.force)
        rows.append((f"pyodide/{name}", status, size))
        total += size
        print(f"  {name:24} {status:22} {size/1e6:8.2f} MB")

    # --- Pyodide packages ----------------------------------------------------
    lock_path = os.path.join(VENDOR, "pyodide", "pyodide-lock.json")
    if not os.path.exists(lock_path):
        print("ERROR: pyodide-lock.json missing; cannot resolve packages", file=sys.stderr)
        return 2
    lock = json.load(open(lock_path, encoding="utf-8"))

    names = resolve_packages(lock, PYODIDE_PACKAGES)
    print(f"\n=== Pyodide packages ({len(names)} incl. dependencies) ===")
    for name in names:
        entry = lock["packages"][name]
        fname = entry["file_name"]
        dest = os.path.join(VENDOR, "pyodide", fname)
        if args.verify:
            status = "present" if os.path.exists(dest) else "MISSING"
            size = os.path.getsize(dest) if os.path.exists(dest) else 0
        else:
            status, size = fetch(PYODIDE_BASE + fname, dest,
                                 expect_sha256=entry.get("sha256"),
                                 force=args.force)
        rows.append((f"pyodide/{fname}", status, size))
        total += size
        print(f"  {name:22} {status:22} {size/1e6:8.2f} MB")

    # --- Reveal.js -----------------------------------------------------------
    print("\n=== Reveal.js ===")
    for rel in REVEAL_FILES:
        dest = os.path.join(VENDOR, "reveal", rel.replace("/", os.sep))
        if args.verify:
            status = "present" if os.path.exists(dest) else "MISSING"
            size = os.path.getsize(dest) if os.path.exists(dest) else 0
        else:
            try:
                status, size = fetch(REVEAL_BASE + rel, dest, force=args.force)
            except requests.HTTPError as e:
                status, size = f"FAILED ({e.response.status_code})", 0
        rows.append((f"reveal/{rel}", status, size))
        total += size
        print(f"  {rel:34} {status:22} {size/1e6:8.2f} MB")

    # --- MathJax -------------------------------------------------------------
    print("\n=== MathJax ===")
    for name in MATHJAX_FILES:
        dest = os.path.join(VENDOR, "mathjax", name)
        if args.verify:
            status = "present" if os.path.exists(dest) else "MISSING"
            size = os.path.getsize(dest) if os.path.exists(dest) else 0
        else:
            status, size = fetch(MATHJAX_BASE + name, dest, force=args.force)
        rows.append((f"mathjax/{name}", status, size))
        total += size
        print(f"  {name:34} {status:22} {size/1e6:8.2f} MB")

    # --- Summary -------------------------------------------------------------
    print(f"\n=== total {total/1e6:.1f} MB ===")
    bad = [r for r in rows if "MISMATCH" in r[1] or "MISSING" in r[1] or "FAILED" in r[1]]
    if bad:
        print("\nproblems:")
        for name, status, _ in bad:
            print(f"  {name}: {status}")
        return 1
    print("all assets present and verified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
