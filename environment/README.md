# Environments

Each file is `conda env export --no-builds` from an environment that was built
and then used to run the analysis named below. Each was then rebuilt from the
exported file and the check re-run (Linux x86_64; 2026-10-20, and 2026-11-29
for `finals.yml`).

| file | analysis | check run in it |
|---|---|---|
| `centromere.yml` | `centromere/` (Fig. 5a, 5c, 5d) | steps 1-7 (48-row outlier table identical, 4,551 haplotypes, 821 minor) |
| `figures.yml` | `vendored/` + `hg002/` (Fig. 1b), Fig. 3, `benchmarks/figS6/plot_figS6.py` (Extended Data (ED) Fig. 6), and the ED Fig. 4 panel scripts | renders compared with the original code and the published files |
| `benchmarks-r.yml` | `benchmarks/fig2/`, `benchmarks/edfig5/` (R) | ED Fig. 5 and Fig. 2 re-rendered |
| `d4z4.yml` | `d4z4/` (Fig. 4, ED Fig. 8, Supplementary Fig. 2) | `make_figures.py` (SVGs identical to the HPRC-D4Z4 `77e804b` render) |
| `finals.yml` | the Nature final figures drawn on the cluster in rounds 7 to 11 (see below) | Fig. 1, Fig. 4, ED Fig. 8, Supp. Fig. 2, the ED Fig. 2 export and ED Fig. 7 identical to the installed finals |

`centromere.yml` pins the versions that produced the published centromere
counts: Python 3.12.13, numpy 2.4.3, pandas 3.0.1, scipy 1.17.1,
scikit-learn 1.8.0, and matplotlib 3.10.8. With other scipy or scikit-learn
versions, the number of minor haplotypes changes (we observed 833 instead of 821).

Run Python with `PYTHONNOUSERSITE=1`, so that packages in `~/.local` do not
shadow the environment, and run R with `R_LIBS_USER` unset or pointing nowhere.

`figures.yml` and `finals.yml` install `karyoplot` from
`git+https://github.com/barthel-lab/KaryoScope-plotlib.git@f59c5fd`.
`figures.yml` includes htslib, so `tabix` and `bgzip` (ROB staging step 2 d,
and Extended Data Fig. 7 d) come with the environment.

The revision analyses (`revision/`) and the benchmark drivers call the
KaryoScope command-line tool (v2.3.0) and HKS 0.4.0. Install those from their
own repositories (`barthel-lab/KaryoScope`, and `jnalanko/HKS` at `04bbc52`).

## `finals.yml`: the environment that drew the Nature final figures

`finals.yml` is exported from the environment in which every cluster-drawn figure of rounds 7 to 11
(2026-11-24 to 2026-11-29) was rendered. That environment was made from `d4z4.yml`, then
`mamba install -c conda-forge pymupdf mscorefonts poppler`, then `pip install pymupdf==1.26.5`. The
main versions: Python 3.11.17, matplotlib 3.11.2, PyMuPDF 1.26.5 (MuPDF 1.26.10), cairosvg 2.9.1,
fontTools 4.66.1, drawsvg 2.4.2, numpy 2.4.6, pandas 3.0.6, scipy 1.17.1, Pillow 12.3.0, karyoplot
`f59c5fd`, htslib/samtools 1.24, bedtools 2.31.1, poppler 26.11.0, and Arial from mscorefonts 0.0.1.
The conda `mupdf` package in the file is a leftover of the conda PyMuPDF that pip replaced; no script
imports it.

`finals.yml` pins PyMuPDF 1.27.2, the version of the Mac exports (below), and not the 1.26.5 of the
environment of rounds 7 to 11. Only `compose_fig1.py` and `check_fig1.py` of the cluster-drawn figures
import PyMuPDF. With 1.27.2 in place of 1.26.5 (the same environment otherwise, checked 2026-11-30):

- Fig. 4, ED Fig. 8, Supp. Fig. 2, and the SVGs of ED Figs. 4 and 7 are byte-identical (the PDFs written
  by cairo differ only in their creation date).
- Fig. 1: the PNG and SVGs are byte-identical, and `check_fig1.py` passes. The PDF has the same 600 ppi
  raster and the same words at the same positions; it differs in three objects that draw nothing: a
  `/Producer (MuPDF 1.27.2)` entry, and a subset tag on the name of the bold Arial
  (`YNAFJQ+Arial#20Bold`).
- The Illustrator exports (Fig. 5, ED Figs. 1, 2, 3 and 9, Supp. Fig. 1) set every word at the position
  of the submitted Mac export (0.000 pt difference; under 1.26.5, up to 5.56 pt).

The table below was measured with 1.26.5.

Rebuilt from the file (`mamba env create -p <prefix> -f finals.yml`, 5 min), the environment has the
same 201 packages as the original, with the same versions and builds, and it reproduces:

| figure | compared with | result |
|---|---|---|
| Fig. 1 | round 9 final (`Fig1.pdf`, `Fig1.png`, panel c and tree SVGs) | SVGs and PNG byte-identical; PDF identical except its random trailer `/ID` |
| Fig. 4, ED Fig. 8, Supp. Fig. 2 | round 10 finals (`fig4`, `figS9`, `figS10`) | SVGs, PNGs and `figure_data.tsv` byte-identical; PDFs identical except the creation date |
| ED Fig. 2 (and Supp. Fig. 1) | round 5 cluster export | TIFF byte-identical; PDF identical except its trailer `/ID` |
| ED Fig. 7 | round 10 final `figure5_assembled.svg` | byte-identical |

### Which environment drew which figure, rounds 7 to 11

| figure | rounds | drawn in | PDF / PNG / TIFF |
|---|---|---|---|
| Fig. 1 | 7 and 8 (trials), 9 (installed), 11 (trial) | `finals.yml`: conductor, `draw_fig1_trees.py`, `compose_fig1.py`, `check_fig1.py` | `compose_fig1.py` (PyMuPDF 1.26.5, cairosvg 2.9.1) |
| Fig. 3 | 8 (trial), 9, 10 (installed) | `finals.yml`: conductor, `fig3_headroom.py`, `fig3_nature_layout.py` | `rsvg-convert` 2.62.2 |
| Fig. 4, ED Fig. 8, Supp. Fig. 2 | 8 (trial), 9, 10 (installed), 11 (trial) | `finals.yml`: `d4z4/make_figures.py` | written by `make_figures.py`; TIFFs from the PNGs with Pillow 12.3.0 |
| ED Fig. 4 | 8 (trial), 9, 10 (installed) | `finals.yml`: `make_build_panels_ab.py`, `make_build_figure.py` | `rsvg-convert` 2.62.2; TIFF with Pillow |
| ED Fig. 7 | 8 (trial), 9, 10 (installed), 11 (trial) | `finals.yml` (SLURM job): `breakpoint_density_stacked.py`, `figure5_assemble.py` | `rsvg-convert` 2.62.2; TIFF with Pillow |

`rsvg-convert` is not in `finals.yml`. The rounds took it from another environment on the cluster
(librsvg 2.62.2 with cairo 1.18.4); `figures.yml` pins the same librsvg version.

The ED Fig. 2 and 3 and Supp. Fig. 1 exports were last made on the cluster in round 5 (2026-11-24),
also in this environment. The Illustrator exports that were submitted (Fig. 5, ED Figs. 1, 2, 3 and 9,
and Supp. Fig. 1) were made on the Mac with `illustrator/nature_ai_export.py`, PyMuPDF 1.27.2 and the
macOS Arial (`/System/Library/Fonts/Supplemental`). The text the script sets moves with the PyMuPDF
version (up to 5.56 pt between 1.26.5 and 1.27.2). With 1.27.2, as pinned in `finals.yml`, a Linux export
sets every word at the position of the Mac export; the Arial of `mscorefonts` (version 2.82) has the
advance widths of the macOS Arial (version 5.01), and only the glyph outlines differ. Fig. 5 and
ED Fig. 9 are then raster-identical to the Mac exports, and the others differ only in those outlines.

Fig. 2, ED Figs. 5 and 6, and the Fig. 5 data panels were not redrawn in rounds 7 to 11.

## Arial

Every figure sets its text in Arial. None of the environments except `finals.yml` installs it.

- **Font files.** `finals.yml` installs conda-forge `mscorefonts`, which puts `arial.ttf`,
  `arialbd.ttf`, `ariali.ttf` and `arialbi.ttf` (ArialMT and its styles) in `$CONDA_PREFIX/fonts/`.
  The environment's fontconfig reads that folder. In another environment, add the same package
  (`mamba install -c conda-forge mscorefonts`) or use the system's Arial.
- **Fontconfig mapping.** Some SVGs name `sans-serif` (the Fig. 1c karyotype) or Helvetica (the D4Z4
  track views), and fontconfig resolves `sans-serif` to DejaVu Sans even when Arial is installed.
  The finals were drawn with this file as `FONTCONFIG_FILE`:

  ```xml
  <?xml version="1.0"?>
  <!DOCTYPE fontconfig SYSTEM "fonts.dtd">
  <fontconfig>
    <include ignore_missing="no">CONDA_PREFIX/etc/fonts/fonts.conf</include>
    <match target="pattern"><test qual="any" name="family"><string>sans-serif</string></test>
      <edit name="family" mode="prepend" binding="strong"><string>Arial</string></edit></match>
    <match target="pattern"><test qual="any" name="family"><string>Helvetica</string></test>
      <edit name="family" mode="prepend" binding="strong"><string>Arial</string></edit></match>
  </fontconfig>
  ```

  Replace `CONDA_PREFIX` with the environment's path. `fc-match sans-serif` must then print `arial.ttf`.
  matplotlib caches its font list in `MPLCONFIGDIR`: use a new `MPLCONFIGDIR` after installing Arial.
- **Font paths.** `illustrator/nature_ai_export.py` and `illustrator/ed_fig9_panels.py` read the font
  files from `ARIAL_DIR` (default: the macOS folder, file names `Arial.ttf`, `Arial Bold.ttf`, ...), or
  from `ARIAL`, `ARIAL_BOLD`, `ARIAL_ITALIC` and `ARIAL_BOLD_ITALIC` one by one. With `finals.yml`:
  `export ARIAL=$CONDA_PREFIX/fonts/arial.ttf ARIAL_BOLD=$CONDA_PREFIX/fonts/arialbd.ttf
  ARIAL_ITALIC=$CONDA_PREFIX/fonts/ariali.ttf ARIAL_BOLD_ITALIC=$CONDA_PREFIX/fonts/arialbi.ttf`.
  `hg002/scripts/compose_fig1.py` takes the bold face as `--arial-bold $CONDA_PREFIX/fonts/arialbd.ttf`.

What each script does when Arial is absent (tested 2026-11-29 in `finals.yml` with a fontconfig
that sees no Arial and `ARIAL_*` unset):

| script | without Arial |
|---|---|
| `hg002/scripts/draw_fig1_trees.py` (Fig. 1b), `vendored/KaryoScope-ISCN/KaryoScope_assembly_figure.py` (Fig. 1c key) | measure text with the face `fc-match Arial` returns, which is then another font (DejaVu Sans): the layout changes (both SVGs differ from the finals) and the scripts exit 0 |
| `hg002/scripts/compose_fig1.py` | stops (exit 1, `non-Arial fonts in the PDF`) if cairosvg set any text in another face; also stops if the `--arial-bold` file is missing. The PDF written before the check stays on disk; the PNG is not written |
| `hg002/scripts/check_fig1.py` | reads only the fonts embedded in the PDF; it fails any figure whose fonts are not all Arial |
| `robs/scripts/breakpoint_density_stacked.py` (ED Fig. 7) | measures labels with the face `fc-match Arial` returns, as above, and exits 0 (read from the code; not rerun without Arial) |
| `d4z4/make_figures.py` (matplotlib, cairosvg) | exits 0 without a warning: its font lists end in DejaVu Sans, so matplotlib and cairosvg fall back to it silently. The legend layout changes (all three SVGs differ from the finals) and the PDFs embed only DejaVu Sans. `--font-dir` adds a metric-compatible face (e.g. Liberation Sans) |
| cairosvg, `rsvg-convert` (Fig. 3, ED Figs. 4 and 7 PDFs and PNGs) | set the text in the fontconfig default (DejaVu Sans) and exit 0 |
| `illustrator/nature_ai_export.py` | stops (exit 1, `cannot open .../Arial Bold.ttf`) when the font files are not found, with or without `--arial`: it always sets the panel letters in Arial Bold. `illustrator/ed_fig9_panels.py` reads `ARIAL_BOLD` the same way (from the code) |
| R, `benchmarks/fig2/*.nature.R` and `benchmarks/edfig5/*.nature.R` | on Linux the `cairo_pdf` device sets the text in DejaVu Sans and exits 0 (tested in `benchmarks-r.yml`); on macOS the Quartz device uses the system Arial |
