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
| `template/lecture_02.py` | Template A — **math + code**: tensors, `@inspect` on arrays, unit checks |
| `template/lecture_10.py` | Template B — **formulas**: SymPy symbols and shape algebra in slide text |
| `template/lecture_17.py` | Template C — **shortest complete lecture**: good skeleton to copy |
| `template/lecture_util.py` | `article_link` / `post_link` / `video_link` helpers |
| `template/gpu_util.py`, `template/facts.py` | `cuda_if_available` (falls back to CPU), H100 constants |
| `template/references.py` | Trimmed citation table (9 entries, was 111) |
| `run_lecture.py` | **Wrapper that applies the Windows fixes — use this to run** |
| `ffd_registration.py`, `test_ffd.py` | **Ours**: the FFD kernel the talk explains, plus its correctness checks |
| `assets/` | Prebuilt viewer bundle (`index-*.js` / `.css`) |
| `template/images/` | Local images referenced by the template lectures |
| `var/traces/` | Output: the generated `*.json` traces (**committed** — the viewer loads these) |
| `var/files/` | Download cache for remote images / arXiv pages (**git-ignored**, auto-populated) |
| `viewer.html` | Redirect stub, so an old `/viewer.html` bookmark still lands on the viewer |

`template/` holds the Stanford CS336 example lectures we imitate; nothing in it is part of
the talk. Everything else here is either ours (`ffd_registration.py`, `test_ffd.py`) or the
viewer infrastructure.

### Why this directory is named `lectures`

The vendored bundle hardcodes a React Router `basename` of `/lectures` and declares
exactly one route, `/`:

```js
<Router basename="/lectures"><Route path="/" element={...} /></Router>
```

`basename` is how React Router mounts an app under a sub-path: at `/lectures/` it strips
`/lectures` and matches the remainder (``) against `/`. There is **no catch-all route**,
so at any other URL it matches nothing and renders an empty page — a silent white screen.

That basename is compiled into the minified bundle, and we only have the built artifact
(no `frontend/` sources, no `package.json`), so it cannot be rebuilt. A directory name
and a router basename are independent things, so **renaming a directory does not change
the basename**: the viewer only works when the directory served at `/lectures/` is
literally named `lectures`.

So this directory is named `lectures/`, and it is served directly — no junctions, no
duplicate copies, no patched third-party code:

```
2026 秋/医学影像分析与应用/
├── lectures/               # this directory: author, run, and serve
│   ├── index.html          # viewer app shell (absolute /lectures/assets/... paths)
│   ├── ffd_registration.py # our FFD kernel: the code the talk explains
│   ├── template/           # CS336 example lectures + their images (imitate, not shipped)
│   ├── assets/  var/
│   └── ...
└── materials/              # course papers and notes
```

Hence `viewer.html` is only a redirect stub for old bookmarks (see §4).

### Why `var/files/` is ignored but `var/traces/` is committed

`var/files/` is pure build output: edtrace's `cached()` downloads each remote image and
arXiv abstract page on demand and reuses it on later runs. Nothing here is authored, so
it is ignored. To rebuild it from scratch, delete its contents and re-run the lectures:

```powershell
Remove-Item var\files\* -Recurse -Force
uv run python run_lecture.py template.lecture_17 template.lecture_02 template.lecture_10
```

A clean rebuild from the three kept lectures produces ~43 files / ~3.4 MB. Re-running
a lecture with a populated cache downloads nothing.

`var/traces/` is different: the traces *are* the slides as far as the browser is
concerned, and committing them lets someone open `/lectures/` and step through the
talk without a Python environment at all.

---

## 2. Environment

### One-time setup

Nothing to configure — `uv sync` just works from this folder:

```powershell
cd lectures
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
cd lectures
uv run python run_lecture.py template.lecture_17
```

This writes `var/traces/lecture_17.json` — the trace is named after the last component of the module name, so the URL does not change when sources move into a package. No environment variables need to be set.

**Do not use bare `python -m edtrace.execute -m template.lecture_17` on Windows.** It fails, for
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

Serve the **workspace root** (the parent of this folder), not this folder:

```powershell
cd "D:\笔记\2026 秋\医学影像分析与应用"
python -m http.server 8000 --bind 127.0.0.1
```

Then open:

```
http://127.0.0.1:8000/lectures/
```

**The trailing slash matters.** The bundle's router basename is `/lectures` with a
single route `/`, so a request for `/lectures` leaves `/lectures` unstripped, matches
nothing, and renders a blank page. In practice `python -m http.server` handles this for
you: it answers `/lectures` with a `301` to `/lectures/` (verified). Other static
servers may not, so use the trailing slash form.

To open a specific lecture, pass the trace as a query parameter:

```
http://127.0.0.1:8000/lectures/?trace=var/traces/lecture_17.json
http://127.0.0.1:8000/lectures/?trace=var/traces/lecture_02.json
http://127.0.0.1:8000/lectures/?trace=var/traces/lecture_10.json
```

The path is relative to `/lectures/`, and the viewer also accepts a bare name
(`lecture_17` expands to `var/traces/lecture_17.json`). With no `?trace=` at all it
shows an input box — type the name there.

### If the page is blank

A white screen means React rendered nothing. The most common cause by far is serving
from the wrong directory, so that `/lectures/` does not resolve — check the URL first.
`lectures/index.html` installs an error overlay that will tell you when the module
script failed to load or when React rendered nothing, instead of leaving you guessing.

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
| `image("template/images/foo.png", width=600)` | local file, path relative to the working directory (`lectures/`), or a remote URL (auto-cached) |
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
    image("template/images/example.png", width=600)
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
pruned to: the three example lectures under `template/`, the helper modules they import, their
images, and the viewer assets. The other eight lectures (`lecture_01` … `lecture_16`, kept as
PDFs) and `modal_execute.py` were removed — they are GPU/cluster-oriented and
irrelevant to registration. The originals remain in git history.
