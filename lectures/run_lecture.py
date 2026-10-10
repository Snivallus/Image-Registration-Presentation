"""Run an edtrace lecture with the three Windows fixes applied.

Usage (from the lectures directory):

    python run_lecture.py template.lecture_02

Module names may be dotted. `template.lecture_02` imports lectures/template/ as a
namespace package, and the trace is still written as var/traces/lecture_02.json
(the output name is the last component, so the viewer URL does not depend on how
the sources are laid out on disk).

Why this exists -- bare `python -m edtrace.execute -m lecture_02` breaks on
Windows/cp936 in two ways:

1. execute.py prints the current source line on every traced step. With
   stdout encoding gbk, any non-ASCII source (=> arrows, Greek letters, CJK)
   raises UnicodeEncodeError and kills the run mid-trace. Fixed by forcing
   UTF-8 (PYTHONUTF8=1 is set for the subprocess / re-exec below, and the
   interpreter's stdio is reconfigured here).

2. edtrace builds renderings with Windows path separators, e.g.
   "var/files\\image-....png" and "images\\foo.png". Those strings are emitted
   into the trace JSON and then used by the browser as URLs, where a backslash
   is not a path separator. Normalized to "/" after tracing, which is safe
   because the trace is a data file consumed by the viewer.

Also works around an upstream bug in edtrace/arxiv_util.py: the arXiv id regex
(?P<id>\\d+\\.\\d+) truncates pre-2007 identifiers ("1608.03983" -> "03983"),
producing a wrong citation label and a dead link. Patched in-process.
"""

import argparse
import json
import os
import re
import sys
from dataclasses import asdict

HERE = os.path.dirname(os.path.abspath(__file__))

# --- Fix 1: UTF-8 everywhere -------------------------------------------------
# edtrace's execute.py both PRINTS source lines and does open(path).read() with no
# encoding=, so on a cp936 Windows box a lecture containing "=>" or CJK dies twice
# over: UnicodeEncodeError while printing, UnicodeDecodeError while reading back.
# The read happens inside edtrace, so setting UTF-8 only on our own streams is not
# enough -- patch open() as well. This must happen before edtrace is imported.
os.environ["PYTHONUTF8"] = "1"

import builtins

_open = builtins.open


def _utf8_open(file, mode="r", buffering=-1, encoding=None, errors=None,
               newline=None, closefd=True, opener=None):
    """Default text-mode open() to UTF-8, matching PYTHONUTF8=1 semantics."""
    if encoding is None and "b" not in mode:
        encoding = "utf-8"
    return _open(file, mode, buffering, encoding, errors, newline, closefd, opener)


builtins.open = _utf8_open

for stream in (sys.stdout, sys.stderr):
    try:
        stream.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, ValueError):
        pass


def patch_arxiv_id_regex() -> bool:
    """Repair the arXiv id regex so pre-2007 ids are not truncated."""
    try:
        from edtrace import arxiv_util
    except Exception:
        return False

    # Matches both new-style (2405.04434) and old-style (cs/0701001) ids,
    # including optional version and .pdf suffix.
    fixed = re.compile(
        r"arxiv\.org/(?:abs|pdf)/"
        r"(?P<id>(?:[a-z-]+(?:\.[A-Z]{2})?/\d{7}|\d{4}\.\d{4,5}))"
        r"(?:v\d+)?(?:\.pdf)?$"
    )

    def is_arxiv_link(url: str) -> bool:
        return url.startswith("https://arxiv.org/")

    def arxiv_reference(url: str, **kwargs):
        from bs4 import BeautifulSoup
        from edtrace.file_util import cached
        from edtrace.reference import Reference

        m = fixed.search(url)
        if not m:
            raise ValueError(f"Cannot handle this URL: {url}")
        paper_id = m.group("id")

        abs_url = f"https://arxiv.org/abs/{paper_id}"
        html_path = cached(abs_url, "arxiv")
        with open(html_path, "r", encoding="utf-8") as f:
            soup = BeautifulSoup(f.read(), "html.parser")

        def canonicalize(text: str) -> str:
            text = text.replace("\n", " ")
            return re.sub(r"\s+", " ", text).strip()

        def meta(name):
            tag = soup.find("meta", {"name": name})
            return tag["content"] if tag else ""

        title = canonicalize(meta("citation_title"))
        authors_div = soup.find("div", class_="authors")
        if authors_div:
            authors = [
                canonicalize(a.get_text())
                for a in authors_div.find_all("a")
                if "searchtype=author" in a.get("href", "")
            ]
        else:
            authors = [
                canonicalize(t["content"])
                for t in soup.find_all("meta", {"name": "citation_author"})
            ]
        date = meta("citation_date").replace("/", "-")
        og = soup.find("meta", {"property": "og:description"})
        summary = canonicalize(og["content"]) if og else ""

        return Reference(
            title=title, authors=authors, url=url, date=date,
            description=summary, **kwargs,
        )

    arxiv_util.is_arxiv_link = is_arxiv_link
    arxiv_util.arxiv_reference = arxiv_reference
    # execute_util imported these by name, so rebind there too.
    try:
        from edtrace import execute_util
        execute_util.is_arxiv_link = is_arxiv_link
        execute_util.arxiv_reference = arxiv_reference
    except Exception:
        pass
    return True


def normalize_paths(obj):
    """Recursively turn backslashes into forward slashes in path-like strings.

    Keys are normalized as well as values. `files` and `hidden_line_numbers` are
    keyed by the lecture's path, while the path the viewer looks up comes from a
    stack frame (a value, so it was normalized) -- normalizing only values made
    those two spellings disagree, and the code pane came up empty.
    """
    if isinstance(obj, dict):
        return {(k.replace("\\", "/") if isinstance(k, str) else k): normalize_paths(v)
                for k, v in obj.items()}
    if isinstance(obj, list):
        return [normalize_paths(v) for v in obj]
    if isinstance(obj, str) and "\\" in obj:
        return obj.replace("\\", "/")
    return obj


def main() -> int:
    parser = argparse.ArgumentParser(description="Run an edtrace lecture with Windows fixes.")
    parser.add_argument("module", nargs="+", help="module name(s), e.g. lecture_02")
    parser.add_argument("-o", "--output-dir", default="var/traces",
                        help="where to write <module>.json (default: var/traces)")
    parser.add_argument("-I", "--inspect-all-variables", action="store_true",
                        help="inspect every local, not just those marked # @inspect")
    parser.add_argument("--no-arxiv-patch", action="store_true",
                        help="skip the arXiv regex workaround")
    args = parser.parse_args()

    # Must run with HERE on sys.path so `lecture_XX` imports, and so that a
    # `template.lecture_XX` is found as a namespace package under HERE.
    if HERE not in sys.path:
        sys.path.insert(0, HERE)

    try:
        import edtrace.execute as ed_execute
    except ImportError as e:
        print(f"ERROR: cannot import edtrace ({e}).", file=sys.stderr)
        print("Run `uv sync` in the lectures directory first.", file=sys.stderr)
        return 2

    if not args.no_arxiv_patch:
        if patch_arxiv_id_regex():
            print("[run_lecture] applied arXiv id regex workaround")
        else:
            print("[run_lecture] WARNING: could not apply arXiv workaround", file=sys.stderr)

    os.makedirs(args.output_dir, exist_ok=True)
    failures = 0

    for module in args.module:
        module = module.replace(".py", "")
        print(f"=== Executing {module} ===")
        trace = ed_execute.execute(module_name=module,
                                   inspect_all_variables=args.inspect_all_variables)
        print(f"    {len(trace.steps)} steps")

        data = normalize_paths(asdict(trace))
        leaf = module.rsplit(".", 1)[-1]     # template.lecture_02 -> lecture_02
        out_path = os.path.join(args.output_dir, f"{leaf}.json")
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2)
        size_kb = os.path.getsize(out_path) / 1024
        print(f"    wrote {out_path} ({size_kb:.1f} KB)")
        if size_kb > 5000:
            print(f"    WARNING: trace is {size_kb/1024:.1f} MB -- check for an "
                  f"@inspect on a large array (a full 3-D volume can blow up the viewer)",
                  file=sys.stderr)

    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
