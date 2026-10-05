# Reference corpus verification report

Scope: the 7 paper markdown files in `materials/reference/`, checked against their PDFs.
Purpose: make the markdown a usable substitute for the PDF, so the PDF need not be opened.

## What was wrong

1. **Every image link was dead.** All 102 image references pointed at
   `cdn-mineru.openxlab.org.cn`. These return `403 AccessDenied` from Alibaba OSS when
   requested without a browser `User-Agent`; with a normal User-Agent they return `200`.
   The earlier conclusion that the bucket ACL had been revoked was **wrong** — it was the
   missing User-Agent on my first probe. All 102 images were therefore recoverable.
2. **11 `<eq>...</eq>` spans** in two files are MinerU's own container, not standard
   math markup, so their LaTeX rendered literally.
3. **Tables** carry good data as HTML `<table>` blocks, but `pdftotext` cannot read them
   (they are vector-drawn), which earlier made it look like the data was missing. It was
   not missing; the check was wrong.
4. **Fig. 1 of the 1999 Rueckert paper (the algorithm box) was extracted as plain text, not
   as an image.** The OCR did capture its content — the lines `initialize the control points
   $\Phi$`, `repeat`, `while $||\nabla C|| > \epsilon$ do`, `until finest level of resolution
   is reached.` are in the markdown — but the formulas are fragmented and unreadable in that
   form. The rendered figure is now inserted after the caption. So this was a rendering
   problem, not missing content.
5. **Fig. 8 (1999) has 4 panels (a)–(d) but the OCR supplied only 3 images** for it. Panel (d),
   the nonrigid MIP, was genuinely absent and has been recovered from the page render.
6. **Figures 4 and 5 (1999) are single grouped bar charts, not multi-panel figures.** Their
   x-axis tick labels are literally "(a)"–"(e)", standing for the five degrees of motion.
   The OCR split each chart into two images; the duplicates are now removed and both charts
   are single, correctly-labelled files.
7. **1999 Figs. 6 and 7 were mis-mapped.** The OCR's image order for this paper does not follow
   the printed order, so an order-based naming shifted the panels. All of Figs. 2–8 were
   re-derived by matching content against the page renders.

## Two corrections worth keeping in mind

Both were found by checking against the page instead of trusting an extractor.

- **A defect in the markdown may be a defect in the paper.** The malformed duplicate sentence in
  the 2006 Rueckert abstract (`...based on FFDs the proposed diffeomorphic non-rigid registration
  algorithm based on free-form deformations (FFDs) which are modelled by B-splines.`) is present
  in the **original paper** — confirmed by rendering page 1 and reading it. The markdown
  reproduces the paper faithfully. `pdftotext` is *less* faithful here: it splits `non- rigid`
  and drops the `[2,3]` citation. Do not "fix" that sentence.
- **Do not treat `pdftotext` output as the page.** It re-wraps lines, hyphenates differently,
  merges two-column text at headings, duplicates sentences, drops blocks, and renders formulas
  as noise. Every false alarm in the text screening below traces back to this. Where `pdftotext`
  and the rendered page disagree, the render is authoritative.

## What was done

- Downloaded all 102 images (throttled, ~0.7 s apart, normal User-Agent): **102/102, 0 failures**.
- Identified each image against the rendered PDF pages — figure number, and panel letter
  where the figure has panels — instead of inferring from position. Position inference does
  not work here: the markdown's reading order is scrambled (in Choi, `FIG. 9` appears before
  `FIG. 3`), and in the 1999 paper the OCR's image order does not follow the printed order.
- Re-derived the whole 1999 figure set from 200 dpi page renders, where the printed
  (a)(b)(c) labels are legible, and recovered the one genuinely absent panel (Fig. 8(d)).
- Installed to `materials/reference/image/<slug>/` and named
  `fig_NN[_panel]_description.{jpg,png}` (`fig_N.N_...` for the thesis).
- Cropped the two vector-drawn tables from the rendered pages and installed them as
  `table_*.png`, placed after their caption text.
- Rewrote every image link to a local relative path; converted the 11 `<eq>` spans to
  `$...$`; separated the `<table>` blocks so they render.

Result: **105 image references across the 7 papers, 105 files on disk, 0 broken links,
0 remote URLs remaining, 0 orphaned files.**

## Naming scheme

```text
materials/reference/image/<paper-slug>/
    fig_02a_before_motion.png          # fig_<NN><panel>_<description>
    fig_03_s2_regions_schematic.jpg    # panel letter omitted when the figure is single
    fig_3_3_myocardium_segmentation_problems.jpg   # thesis numbering
    table_01_02_registration_error_and_radiologist_ranking.png
```

The figure number always matches the number used in the body text ("see Fig. 3"), so a
reference in the notes resolves directly to a filename.

### How the 1999 panel geometry was pinned down

Cutting that paper's panels from the page renders took three attempts, and the first two were
wrong. Guessed row bands produced a cut that mixed $45^\circ$ text with panels and a Fig. 3
whose two rows were swapped. What finally worked was to stop guessing coordinates and read the
printed panel letters out of the PDF as text (`pdftotext -bbox`): a label sits centred under its
panel, so the labels give both the panel centres and the band boundaries. Measured label centres
at 200 dpi are x = 439 / 830 / 1220 for the three-column figures and x = 580 / 1087 for the
two-column one.

Two independent checks then confirmed the result: reading each page band visually, and a labelled
contact sheet of the finished set. The 1999 set is now cut entirely from 200 dpi page renders
rather than from the OCR's images, because the OCR's order does not follow the printed order.

## Verification status and its limits

### Text: what was actually established

Sentence-level text fidelity **was** checked, in both directions, and the result is positive.
Two complementary screens were built after several earlier attempts failed:

**Reverse screen (hallucination check) — 0 hits.** For every markdown prose sentence, test whether
its content words occur anywhere in the PDF. The PDF-side vocabulary is a *union* of three
independent extractions, because any single extractor silently drops content, and a dropped word
is indistinguishable from an absent word if only one source is used. Math is excluded, since the
LaTeX normaliser rewrites formula tokens. Result across all 7 papers:

```text
1999_Rueckert   prose=124  flagged=0     2003_Kybic     prose=179  flagged=0
2000_Choi       prose= 71  flagged=0     2006_Rueckert  prose= 67  flagged=0
2001_Schnabel   prose= 81  flagged=0     2013_Paragios  prose=689  flagged=1
                                         庄吓海博士论文  prose= 99  flagged=0
```

The single flag is a false positive: an IEEE download watermark ("...October 04,2026 at
09:42:24 UTC from IEEE Xplore") pasted into the text. So **the OCR invented no content** — every
content word of every markdown prose sentence exists in its PDF.

This direction is trustworthy precisely because the extractors' known defects (duplicated
sentences, merged columns, dropped blocks) all *add* tokens. They can never hide a word the PDF
contains, so a zero count here is not an artefact of the extraction.

**Forward screen (dropped/reworded check) — 162 flags of ~2400 prose sentences, all reviewed and
all false alarms.** The flagged sentences were checked against the PDF text directly. Three
causes, each confirmed:

- a page break or running head landing inside the sentence, e.g. the PDF reads
  `Then the Jacobian |J( f2)| vanishes  [422 CHOI AND LEE]  for the point (u0, u0) at which the
  function g2 has the maximum value K2.` — the sentence is intact, the extractor inserted a page
  header mid-sentence;
- inline math splitting the token run, because formulas are rendered differently on the two sides;
- reference-list entries, which the markdown keeps and the PDF extraction interleaves.

So the forward screen's raw count must **not** be read as a defect count. It gives a review list,
and reviewing it found no missing or altered prose.

### Text: what remains unproven

- **Word-level correctness inside formulas.** Math was excluded from both screens by necessity.
  A transcription error in a formula would not be caught by either. The formulas are present and
  syntactically valid LaTeX (e.g. 40 well-formed display blocks in the Choi paper), but their
  agreement with the printed equations was not verified symbol by symbol.
- A small number of sentences sit inside math-heavy passages where the prose and the formulas
  interleave too tightly for either screen; those were read by hand in the 2006 paper and the
  Choi lemma, and were correct.
- Numerals inside inline math (`$256 \times 256 \times 64$`) appear in the markdown inside the
  math span; neither screen checks them against the page.

### Figures

**Verified by rendering the page and looking:** which figure and panel every one of the 102
originally-extracted images is; the number of numbered figures per paper; the exact captions of
the 2006 figures; that the 2006 abstract defect is in the paper; that the 2013 survey contains
exactly 3 figures and no tables; that Figs. 4 and 5 of the 1999 paper are single charts; and
which panels the 1999 figures have.

**A note on method.** Four naming errors were found only because the identifications were checked
against rendered pages instead of trusted: a swapped Figure 1 / Figure 2 labelling in the 2006
paper, a shifted panel mapping in the 1999 paper, two wrong Fig. 3 row bands in the 1999 paper,
and a page-header stripe bleeding into several crops. For this corpus, content matching against
the page is reliable; position, order, or coordinate inference is not.

## Follow-ups you may want

1. **Formula accuracy is not verified.** If it matters, a pass that renders each equation and
   compares it against the markdown is the next step; neither screen above covers it.
2. **Image resolution varies by source.** The OCR-sourced figures have a median long side of
   ~410 px — readable on screen, soft if enlarged. The 1999 figures were taken at 200 dpi and
   can be re-cut sharper on demand, since the page renders are reproducible with
   `pdftoppm -r 300`. The two bar charts in 1999 (Figs. 4 and 5) are the highest-resolution
   images in the corpus, at ~1150 px, and need no action.
3. **Figure coverage is complete for all 7 papers.** Every numbered figure the papers print has
   at least one image in the markdown, checked by comparing the printed figure captions against
   the installed figures:

   | paper | printed figures | figures in markdown |
   |---|---|---|
   | 1999 Rueckert | 8 | 25 (multi-panel, one file per panel) |
   | 2000 Choi | 9 | 13 |
   | 2001 Schnabel | 6 | 16 |
   | 2003 Kybic | 21 | 35 |
   | 2006 Rueckert | 3 | 7 |
   | 2013 Paragios | 3 | 3 |
   | 庄吓海博士论文 | 4 | 4 |

   Counts exceed the figure count where a figure has lettered panels. So the PDFs remain the
   source only for the formulas (item 1); the figures no longer need to be consulted there.
