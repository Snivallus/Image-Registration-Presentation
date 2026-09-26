# Executable lecture slides (edtrace / CS336 style)

Slides written as a **Python program** that is executed to produce a trace, which a
browser viewer then steps through. The style is copied from Stanford CS336's
"executable lectures" (`stanford-cs336/lectures`), trimmed down to three example
lectures plus a CPU-only environment that runs offline.

This folder is the scaffold for a talk on **medical image registration**; the three
`lecture_*.py` files below are the templates to imitate.

---

## 1. What is here

| Path | What it is |
|---|---|
| `lecture_02.py` | Template A — **math + code**: tensors, `@inspect` on arrays, unit checks |
| `lecture_10.py` | Template B — **formulas**: SymPy symbols and shape algebra in slide text |
| `lecture_17.py` | Template C — **shortest complete lecture**: good skeleton to copy |
| `lecture_util.py` | `article_link` / `post_link` / `video_link` helpers |
| `gpu_util.py`, `facts.py` | `cuda_if_available` (falls back to CPU), H100 constants |
| `references.py` | Trimmed citation table (9 entries, was 111) |
| `run_lecture.py` | **Wrapper that applies three Windows fixes — use this to run** |
| `viewer.html` | The vendored edtrace browser viewer (relative asset paths) |
| `assets/` | Prebuilt viewer bundle (`index-*.js` / `.css`) |
| `images/` | Local images referenced by the lectures |
| `var/traces/` | Output: the generated `*.json` traces (**committed** — the viewer loads these) |
| `var/files/` | Download cache for remote images / arXiv pages (**git-ignored**, auto-populated) |

`index.html` is the original CS336 page for reference; it uses absolute
`/lectures/assets/...` paths, which only work when serving the **parent** directory.
`viewer.html` is the same page with relative paths and is the one to use.

### Why `var/files/` is ignored but `var/traces/` is committed

`var/files/` is pure build output: edtrace's `cached()` downloads each remote image and
arXiv abstract page on demand and reuses it on later runs. Nothing here is authored, so
it is ignored. To rebuild it from scratch, delete its contents and re-run the lectures:

```powershell
Remove-Item var\files\* -Recurse -Force
uv run python run_lecture.py lecture_17 lecture_02 lecture_10
```

A clean rebuild from the three kept lectures produces ~43 files / ~3.4 MB. Re-running
a lecture with a populated cache downloads nothing.

`var/traces/` is different: the traces *are* the slides as far as the browser is
concerned, and committing them lets someone open `viewer.html` and step through the
talk without a Python environment at all.

---

## 2. Environment

### One-time setup

Nothing to configure — `uv sync` just works from this folder:

```powershell
cd python_slides_example
uv sync          # creates .venv, 20 packages, ~120 MB torch (CPU build)
```

**Why this matters.** `uv`'s default cache is `%LOCALAPPDATA%\uv\cache`, which lives
outside the workspace sandbox, where reads are denied. Left alone, *every* `uv`
command fails with:

```
error: Failed to initialize cache at `C:\Users\...\uv\cache`
  Caused by: failed to open file `...\uv\cache\sdists-v9\.git`: 拒绝访问。 (os error 5)
```

`pyproject.toml` therefore pins the cache inside the workspace:

```toml
[tool.uv]
cache-dir = "D:\\笔记\\2026 秋\\医学影像分析与应用\\.uvcache"
link-mode = "copy"          # hardlinks may not work across filesystems
```

This is the **declarative** equivalent of `$env:UV_CACHE_DIR`. Two gotchas, both
learned the hard way:

- `uv` does **not** read `UV_CACHE_DIR` from a plain `.env` file in the working
  directory (that is a Docker Compose convention). An earlier version of this README
  claimed it did; it is wrong.
- `cache-dir` is resolved relative to the **current working directory**, not to
  `pyproject.toml`. A relative `"../.uvcache"` therefore breaks as soon as you run
  `uv --project <dir>` from anywhere else, which is why the path above is absolute.
  **If this project ever moves, update that path.**

`torch` is deliberately pinned to the **CPU** index in `pyproject.toml`. The default
PyPI `torch` pulls the whole CUDA stack (`nvidia-*` + `triton`, several GB) and
`triton` cannot even import on Windows. With the CPU index, `uv sync` installs 20
packages instead of the copied repo's 73.

### Added later, when the slides need them

`scipy`, `SimpleITK`, `matplotlib` are intentionally **not** yet installed — the three
kept example lectures do not import them. Add them when your own slides do:

```powershell
uv add scipy simpleitk matplotlib
```

---

## 3. Running a lecture

```powershell
cd python_slides_example
uv run python run_lecture.py lecture_17
```

This writes `var/traces/lecture_17.json`. No environment variables need to be set.

**Do not use bare `python -m edtrace.execute -m lecture_17` on Windows.** It fails, for
three reasons that `run_lecture.py` works around:

1. **Encoding.** `edtrace/execute.py` prints the current source line at every traced
   step *and* reads lecture files back with `open(path)` — no `encoding=` either time.
   On a cp936 box any non-ASCII source (`⇒`, `→`, `≈`, `∂`, CJK) therefore dies twice:
   `UnicodeEncodeError` while printing, and `UnicodeDecodeError: 'gbk' codec can't
   decode byte 0x92` while reading. `run_lecture.py` forces UTF-8 *and* patches
   `builtins.open` to default to UTF-8, because the failing read happens inside
   edtrace. Setting `$env:PYTHONUTF8=1` in your shell also fixes it, but the runner
   should not depend on that.
2. **Backslash paths.** Renderings are built with Windows separators
   (`var/files\image-....png`), and those strings become URLs in the browser. Fixed by
   normalizing to `/` after tracing.
3. **arXiv id regex.** Upstream `arxiv_util.py` matches `(\d+\.\d+)`, which truncates
   pre-2007 ids: `1608.03983` → `03983`, giving a wrong citation label and a dead
   link. Patched in-process.

---

## 4. Viewing the slides

`viewer.html` loads its own JS from `assets/` and fetches the trace over a **relative**
URL (`var/traces/...`), so any static server rooted at this folder works:

```powershell
cd python_slides_example
python -m http.server 8000 --bind 127.0.0.1
```

Then open, for example:

```
http://127.0.0.1:8000/viewer.html
```

and either append the trace, or type it into the box:

```
http://127.0.0.1:8000/viewer.html?trace=var/traces/lecture_17.json
```

The viewer also accepts a bare name (`lecture_17` expands to
`var/traces/lecture_17.json`).

### Viewer keys

| Key | Action |
|---|---|
| `→` / `←` | step forward / back (into functions) |
| `A` | animate: reveal content gradually as you step |
| `R` | raw mode: show the underlying code instead of renderings |
| `E` | toggle the variable (`env`) display |
| `N` | toggle notes |

Math is rendered by MathJax from a CDN, so **the talk machine needs internet for
formulas** (everything else is local).

---

## 5. Writing your own slides

### The API — 8 functions, imported from `edtrace`

```python
from edtrace import text, image, link, plot, note, video, system_text
```

| Call | Produces |
|---|---|
| `text("## Heading")` | a markdown slide body (Headings, **bold**, lists, `$math$`) |
| `text("...", verbatim=True)` | monospace block, one rendering per line |
| `image("images/foo.png", width=600)` | local file, or a remote URL (auto-cached) |
| `link(Reference)` / `link("https://…")` / `link(some_function)` | citation / URL / jump to code |
| `plot(vega_lite_spec)` | a Vega-Lite figure |
| `note("...")` | speaker note, hidden unless `N` is toggled |

### Line directives (comments, at the end of a line)

| Directive | Effect |
|---|---|
| `# @inspect x` | record and display `x` at this step |
| `# @inspect obj.attr` | attribute chains work |
| `# @clear x` | stop displaying `x` |
| `# @stepover` | do not trace *into* this line |
| `# @hide` | never show this line at all |

### The structure to copy

A lecture is a `main()` that calls section functions in order; each section is one
slide (or a few). Keep sections short — one idea per function.

```python
def main():
    text("## Lecture N: <title>")
    motivation()
    method()
    results()

def motivation():
    text("Why registration matters:")
    text("- ...")
    image("images/example.png", width=600)
```

### Two hard-won rules

**1. `@inspect` on a loop header does nothing.** `@stepover` only skips lines
*nested under* the marked line, so marking `for i in range(n):` leaves the body
traced. Put it on a **function or method call** instead — that is what CS336 does
(`x = layer(x)  # @stepover`). For heavy numerics, extract the loop into a helper and
mark the call site.

**2. Never `@inspect` a whole medical volume.** edtrace serializes arrays with
`dtype` and `shape` by calling `.tolist()`. A 512×512×288 volume is 42.5 M cells —
roughly **500 MB of JSON for a single line**, which will hang the browser. Inspect
slices, shapes, and downsampled fields only. `run_lecture.py` warns when a trace
exceeds 5 MB.

SimpleITK images are **not** handled natively (they would be stringified), so wrap
them in a small dataclass:

```python
@dataclass
class ImageMeta:
    shape: tuple; spacing: tuple; origin: tuple; dtype: str

meta = ImageMeta(...)  # @inspect meta
```

---

## 6. Where this came from

The surrounding folder was a full copy of the CS336 lecture repository. It has been
pruned to: the three `lecture_*.py` above, the helper modules they import, the viewer
assets, and the images. The other eight lectures (`lecture_01` … `lecture_16`, kept as
PDFs) and `modal_execute.py` were removed — they are GPU/cluster-oriented and
irrelevant to registration. The originals remain in git history.
