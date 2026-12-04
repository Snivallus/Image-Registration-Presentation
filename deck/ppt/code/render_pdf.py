"""Render deck/ppt/index.html to a PDF: one screenshot per slide, then assemble.

Why not `--print-to-pdf`
------------------------
Chromium's print path gives vector text but a 27x15 inch page, and it embeds the
raster figures at their own pixel size while drawing them at layout size (e.g.
fig1_4_before_registration.png is 3612x1062 px, drawn 927 px wide).  Viewed at
100% the whole deck is therefore down-sampled and every figure looks soft next
to the browser at 1:1.  This script instead captures each slide exactly as the
browser shows it -- 1920x1080 CSS px at device scale N -- and puts each capture
on its own PDF page at the same page size (1920x1080 pt at 72 dpi), so on a
1080p screen the PDF at 100% zoom is pixel-for-pixel the live deck, and at N=2
there are 3840x2160 px per page to zoom into or print from.

How a slide is put into its final state
---------------------------------------
`runtime.js` is replaced by a small controller that, for the requested slide
only, adds `.is-active` and marks every `.build-step` as `.revealed` -- the same
end state the presenter reaches after pressing the reveal keys, reached
deterministically instead of by replaying 40 key presses.  `?jump=N` is read from
the URL by that controller, so each capture is one page load.

Usage
-----
    uv run --group pdf python deck/ppt/code/render_pdf.py                 # 2x, every slide
    uv run --group pdf python deck/ppt/code/render_pdf.py --scale 1       # 1x
    uv run --group pdf python deck/ppt/code/render_pdf.py --slides 12 20  # only 12..20 (test)

Needs the `pdf` dependency group (playwright, pypdf, pillow), plus Microsoft
Edge (launched through Playwright's `channel="msedge"`, because the bundled
chromium build is not necessarily downloaded).  Verify output with `--report`.
"""

import argparse
import os
import re
import shutil
import sys
import tempfile

from PIL import Image
from pypdf import PdfReader, PdfWriter

HERE = os.path.dirname(os.path.abspath(__file__))
PPT = os.path.dirname(HERE)                       # deck/ppt
ROOT = os.path.dirname(os.path.dirname(PPT))      # repo root
DECK = os.path.join(PPT, "index.html")
PPT_PER_PX = 72.0 / 96.0                          # CSS px -> PDF pt (96 dpi screen)

DESIGN_W, DESIGN_H = 1920, 1080

CONTROLLER = r"""<script>
(function () {
  var want = parseInt((/[?&]jump=(\d+)/.exec(location.search) || [])[1] || '1', 10);
  var DONE = false;
  function reveal() {
    if (DONE) return;
    var deck = document.querySelector('.deck');
    if (!deck) return;
    var slides = deck.querySelectorAll(':scope > .slide');
    if (!slides.length) return;
    DONE = true;
    for (var i = 0; i < slides.length; i++) {
      var s = slides[i];
      s.classList.toggle('is-active', i === want - 1);
      s.classList.remove('is-prev');
      /* every build step revealed: the state after the last reveal keypress */
      s.querySelectorAll('.build-step').forEach(function (b) {
        b.classList.add('revealed');
      });
    }
    document.body.setAttribute('data-dsh-shot', String(slides.length));
    /* The deck's own inline build script watches `.deck` with a MutationObserver
       and calls resetBuild() -- which strips `.revealed` -- on every class
       change, i.e. right after the loop above toggled `is-active`.  So the
       classes have to be re-applied once that callback has run; a double rAF
       puts this after the observer's microtask.  Coordinates are handed to the
       caller through __dshShot only at this point. */
    requestAnimationFrame(function () {
      requestAnimationFrame(function () {
        var again = 0;
        for (var i = 0; i < slides.length; i++) {
          slides[i].querySelectorAll('.build-step').forEach(function (b) {
            if (!b.classList.contains('revealed')) { b.classList.add('revealed'); again++; }
          });
        }
        var active = slides[want - 1];
        /* The footer counter is driven by these two attributes, not by text:
           runtime.js' go() sets them and style.css renders them with attr().
           Without this every PDF page carried the deck's initial "1 / N". */
        var num = document.querySelector('.slide-number');
        if (num) {
          num.setAttribute('data-current', String(want));
          num.setAttribute('data-total', String(slides.length));
        }
        var total = active ? active.querySelectorAll('.build-step').length : 0;
        var rev = active ? active.querySelectorAll('.build-step.revealed').length : 0;
        window.__dshShot = { total: slides.length, want: want, current: want,
                             reapplied: again, steps: total, revealed: rev,
                             ready: total === rev };
      });
    });
  }
  function whenTypeset() {
    if (window.MathJax && MathJax.startup && MathJax.startup.promise) {
      MathJax.startup.promise.then(function () { setTimeout(reveal, 0); }, reveal);
    } else {
      window.addEventListener('load', reveal);
    }
  }
  whenTypeset();
})();
</script>"""

# Only the requested slide is shown, and every .build-step is forced to its
# revealed opacity.  The forcing matters: `.build-step` is `opacity: 0` and is
# brought in by `.build-step.revealed`, but `style.css` also carries higher
# specificity/`!important` rules (e.g. the TOC column), so adding the class is
# not always enough on its own -- measured on page 2, the class was added and
# the computed opacity was still 0.
SHOT_CSS = r"""<style id="dsh-shot">
@media screen {
  .deck > .slide { opacity: 0 !important; transition: none !important; transform: none !important; }
  .deck > .slide.is-active { opacity: 1 !important; }
  .progress-bar, .key-hint, .notes-overlay, .overview { display: none !important; }
  .build-step, .build-step.revealed { opacity: 1 !important; }
}
</style>
"""


def count_slides():
    """Slides in index.html.

    This used to be the literal 66, in the default range and in the per-slide
    state check; after the three chapter decks were merged into one 101-page
    deck, a stale 66 silently truncated the render instead of failing.
    """
    with open(DECK, encoding="utf-8") as fh:
        html = fh.read()
    return len(re.findall(r'<section class="slide[\s">]', html))


def build_shot_html():
    work = os.path.join(tempfile.gettempdir(), ".dsh-shot-work")
    if os.path.exists(work):
        shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    shutil.copy2(os.path.join(PPT, "style.css"), os.path.join(work, "style.css"))
    shutil.copytree(os.path.join(PPT, "assets"), os.path.join(work, "assets"))
    html = open(DECK, encoding="utf-8").read()
    # a function replacement: the controller contains \d, which re.sub would
    # otherwise read as a backreference in the replacement string
    html, n = re.subn(r'<script src="assets/runtime\.js"></script>',
                      lambda m: CONTROLLER, html)
    if n != 1:
        raise SystemExit("expected exactly one runtime.js tag, found %d" % n)
    if "</head>" not in html:
        raise SystemExit("no </head>: cannot inject the slide-showing CSS")
    html = html.replace("</head>", SHOT_CSS + "</head>")
    out = os.path.join(work, "index.html")
    open(out, "w", encoding="utf-8").write(html)
    return work


MEASURE = r"""() => {
  const Q = (s) => Array.prototype.slice.call(document.querySelectorAll(s));
  const deck = document.querySelector('.deck');
  const slides = Q('.deck > .slide');
  const active = Q('.deck > .slide.is-active');
  const steps = slides.map((s) => {
    const all = s.querySelectorAll('.build-step');
    const rev = s.querySelectorAll('.build-step.revealed');
    return all.length + '/' + rev.length;
  });
  const want = window.__dshShot ? window.__dshShot.want : -1;
  const target = slides.slice().reverse().find(function (x) {
            return x.classList.contains('is-active');
          });
  /* index into `steps` must be the CURRENT page, not the URL's: style.css gives
     each slide `top: 72px`, so the 72 px-wide band of the previous slide stays
     inside the viewport and is the first `.is-active` element in the DOM. */
  const cur = slides.indexOf(target) + 1;
          const r = target ? target.getBoundingClientRect() : null;
          let inner = 0, past = 0;
          if (target) {
            target.querySelectorAll('*').forEach(function (e) {
              if (e.closest('mjx-container') && e.tagName !== 'MJX-CONTAINER') return;
              const q = e.getBoundingClientRect();
              if (q.width < 2 || q.height < 2) return;
              if (q.bottom > inner) inner = q.bottom;
            });
            past = Math.round(inner - (r.bottom - 48));
          }
          return {
            slides: slides.length,
            active: active.length,
            want: want,
            current: cur,
            steps: steps,
            /* only the slide being captured has to be fully revealed: the other
               65 keep their initial state, and on the contents page that means
               columns 2 and 3 stay hidden, exactly as in the live deck */
            unrevealed: (function () {
              const i = cur - 1;
              if (i < 0 || i >= steps.length) return -1;
              const a = steps[i].split('/');
              return a[0] === a[1] ? 0 : 1;
            })(),
            broken: Q('.deck img').filter(function (im) {
              return !im.complete || !im.naturalWidth;
            }).map(function (im) { return im.getAttribute('src'); }),
            mjx: deck.querySelectorAll('mjx-container').length,
            merror: deck.querySelectorAll('mjx-merror').length,
            rawtex: (function () {
              let n = 0;
              const w = document.createTreeWalker(deck, NodeFilter.SHOW_TEXT, null, false);
              let x;
              while ((x = w.nextNode())) {
                const p = x.parentElement;
                if (p && p.closest('mjx-container')) continue;
                if (p && (p.tagName === 'SCRIPT' || p.tagName === 'STYLE')) continue;
                if (/\\[a-zA-Z]+\s*[{(]/.test(x.nodeValue)) n++;
              }
              return n;
            })(),
            slideBox: r ? [Math.round(r.width), Math.round(r.height)] : null,
            pastPad: past,
            scroll: target ? Math.max(0, Math.round(target.scrollHeight - target.clientHeight)) : -1,
          };
        }"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scale", type=int, default=2, help="device pixel ratio (default 2)")
    ap.add_argument("--slides", nargs=2, type=int, metavar=("LO", "HI"),
                    help="only render this range (1-based, inclusive)")
    ap.add_argument("--out", help="output PDF path")
    args = ap.parse_args()

    total = count_slides()
    lo, hi = args.slides if args.slides else (1, total)
    scale = args.scale
    work = build_shot_html()
    tmp = os.path.join(tempfile.gettempdir(), ".dsh-shot-pngs")
    if os.path.exists(tmp):
        shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)

    target = (args.out or os.path.join(ROOT, "deck",
              "图像配准与自由形变_汇报%s.pdf" % ("" if scale == 1 else "@%dx" % scale)))

    from playwright.sync_api import sync_playwright

    url = "file:///" + os.path.join(work, "index.html").replace("\\", "/")
    shots, report = [], []
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, channel="msedge")
        page = browser.new_page(viewport={"width": DESIGN_W, "height": DESIGN_H},
                                device_scale_factor=scale)
        for n in range(lo, hi + 1):
            # 'load' waits for the MathJax CDN script as well; the deck is ready
            # once the controller has run, so wait for that instead.
            page.goto("%s?jump=%d" % (url, n), wait_until="domcontentloaded",
                      timeout=120000)
            page.wait_for_function(
                "() => window.__dshShot && window.__dshShot.ready", timeout=120000)
            page.evaluate("() => document.fonts.ready")
            page.wait_for_function(
                "() => Array.prototype.every.call(document.images, "
                "(i) => i.complete && i.naturalWidth > 0)", timeout=30000)
            page.wait_for_timeout(250)          # let the fade-in transition finish
            m = page.evaluate(MEASURE)
            if m["slides"] != total or m["active"] != 1:
                raise SystemExit("slide %d: bad deck state %r" % (n, m))
            if m["unrevealed"]:
                raise SystemExit("slide %d: %d slides still have unrevealed "
                                 "build steps" % (n, m["unrevealed"]))
            if m["broken"]:
                raise SystemExit("slide %d: broken images %r" % (n, m["broken"]))
            png = os.path.join(tmp, "page-%03d.png" % n)
            page.screenshot(path=png, animations="disabled")
            im = Image.open(png)
            if im.size != (DESIGN_W * scale, DESIGN_H * scale):
                raise SystemExit("slide %d: capture is %s, expected %s"
                                 % (n, im.size, (DESIGN_W * scale, DESIGN_H * scale)))
            shots.append(png)
            report.append("p%-3d img=%s steps=%s mjx=%d merror=%d rawtex=%d "
                          "pastPad=%d scroll=%d"
                          % (n, "x".join(str(x) for x in im.size),
                             m["steps"][n - 1], m["mjx"], m["merror"], m["rawtex"],
                             m["pastPad"], m["scroll"]))
            print(report[-1], flush=True)
        browser.close()

    pages = [Image.open(s).convert("RGB") for s in shots]
    # Pillow writes page pt = px * 72 / resolution, so the dpi has to be the one
    # that maps the capture onto the design canvas: a 1920x1080 px capture at
    # 96 dpi is 1440x810 pt, i.e. exactly DESIGN * PPT_PER_PX.  (72 * scale was
    # wrong: it asked for 1920 pt wide pages, and the /MediaBox fix-up below then
    # cropped a 4/3 strip off the right and top of every slide -- caught only
    # when the media box was finally compared against a rasterised page.)
    # The physical size is still not left to Pillow's multi-page path, which
    # re-infers a page size per frame from each frame's dpi tag; the pages are
    # written and then their /MediaBox is set to the design canvas, 1440x810 pt
    # for 1920x1080 px, while the raster inside stays at N x 1920 px.
    raw = target + ".raw"
    pages[0].save(raw, "PDF", resolution=96.0 * scale,
                  save_all=True, append_images=pages[1:])
    reader = PdfReader(raw)
    for pg in reader.pages:
        pg.mediabox.lower_left = (0, 0)
        pg.mediabox.upper_right = (DESIGN_W * PPT_PER_PX, DESIGN_H * PPT_PER_PX)
    writer = PdfWriter()
    for pg in reader.pages:
        writer.add_page(pg)
    with open(target, "wb") as fh:
        writer.write(fh)
    os.remove(raw)
    size_mb = os.path.getsize(target) / 1048576.0
    r = PdfReader(target)
    box = r.pages[0].mediabox
    print("\nwrote %s\n  %.1f MB, %d pages, %sx%s pt, %d x %d px per page"
          % (target, size_mb, len(r.pages), box.width, box.height,
             DESIGN_W * scale, DESIGN_H * scale))
    rep = os.path.join(ROOT, ".dsh-pdf-report.txt")
    open(rep, "w", encoding="utf-8").write("\n".join(report) + "\n")
    print("  per-slide report: %s" % rep)


if __name__ == "__main__":
    main()
