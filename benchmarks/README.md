# Benchmarks

| directory | manuscript item | source |
|---|---|---|
| `tableS1/` | Supplementary Table 1 (runtime and memory by backend) | cluster job directory `ks_slurm/tableS1_cold/` (in no repository before this one), job 38434006, 2026-10-14 |
| `figS6/` | Extended Data Fig. 6 (thread scaling) | cluster job directory `ks_slurm/threadsweep_cold/`, job 38373939, 2026-10-12, and `plot_figS6.py` (the Nature-size version, PR #35) and its two TSVs from `barthel-lab/KaryoScope-paper` `main` `605aa7f`, `figures/fig3/data/` |
| `a1-comparator-runtimes/` | Extended Data Table 1 (comparator tools) | `barthel-lab/KaryoScope-revisions` `b7d2092` |
| `fig2/` | Fig. 2 (concordance with RepeatMasker and CenSat, HG002) | KaryoScope-archive working tree, see below |
| `edfig5/` | Extended Data Fig. 5 (CHM13 self-benchmark) | KaryoScope-archive working tree, see below |

## Table S1 and Extended Data Fig. 6

Both used the same protocol: one job on one Intel Xeon Gold 6342 node (Ice
Lake, 2.80 GHz), points in a fixed random order (`manifest.tsv`, with seeds
20261013 and 20261012), and before each point the database, input, binaries,
and source evicted from the page cache (`evict.py`, checked with `resident.sh`),
then a cold run and a warm run. We report the warm runs, with n = 3 per cell.

- `run_tableS1.sh`, `run_sweep.sh`: the SLURM drivers as run. They call
  KaryoScope v2.3.0 (tag commit `124f84a`) with `hks` 0.4.0 (HKS commit
  `04bbc52`) and `get_featureIDs` from v2.3.0. Those two binaries are not
  included. Build them from the tagged sources.
- `runs/`: the per-run logs and `runs/index.tsv`. Cluster paths inside the logs
  are replaced by the variables in the repository README.
- `extract_tableS1.py` reads `runs/` and writes `tableS1_runs.tsv` and
  `tableS1_summary.tsv`. Re-running it on the shipped logs reproduces both
  files.
- `extract_phases.sh {warm,cold}` reads `runs/` and prints the per-phase
  timings. Its output equals `figS6_phase_timings.{warm,cold}.tsv`.
  `figS6_phase_timings.tsv` (the file the paper repository plots) is the warm
  table.
- `plot_figS6.py --tsv figS6_phase_timings.tsv --out <file>.svg --summary-tsv <file>.tsv --show-runs`
  draws the figure (`environment/figures.yml`) as `<file>.svg`, `.pdf` and `.png`.
  It needs Arial visible to matplotlib, which finds fonts through `fc-list`;
  without it the text falls back to DejaVu Sans with only a log message. The summary it writes equals
  `figS6_summary.tsv`, and the SVG has the same elements as
  `figures/fig3/repeat_speedup_icelake.svg` at KaryoScope-paper `605aa7f`, the
  submitted Extended Data Fig. 6: 113 `path`, 3 `rect`, 180 `use`, and 60 `text` elements.
  With Arial, the SVG equals that file apart from matplotlib's random element ids,
  and the PDF rasterises to the same pixels as
  `figures/fig3/repeat_speedup_icelake.pdf`. The submitted TIFF is that PDF
  rasterised at 300 ppi (2162 x 1654 px, RGB, LZW) by `pdf_to_tiff.py` (PyMuPDF; the
  round-1 Nature export script, recovered; run it in `environment/d4z4.yml`, which has PyMuPDF):
  `python figS6/pdf_to_tiff.py <file>.pdf ED_Fig6.tif --letters a,b,c` gives the submitted
  `ED_Fig6.tif` with 0 differing pixels.
  `--show-runs` draws each of the three runs of a point as a small open circle over its mean,
  1.5 pt apart on the page. It was added for the final submission (2026-12-01), so the
  comparisons with KaryoScope-paper `605aa7f` in this paragraph hold for the command without
  `--show-runs`, and the final Extended Data Fig. 6 is the same figure with the circles added.
  The means, error bars, and `figS6_summary.tsv` are the same with and without the option.
- `STATUS.md` and `HANDOFF-*.md` are the job notes written at the time.

## Fig. 2 and Extended Data Fig. 5

The original R scripts (`.R`, `_old.R`) were run from a working tree of the
KaryoScope-archive Snakemake pipeline at commit `7c976e04`, where they were never
committed. The `.nature.R` versions, which draw the submitted figures, come from
KaryoScope-paper `scripts/`:

| file | sha256 (as copied) | note |
|---|---|---|
| `fig2/figure2_benchmarking.R` | `19f39bd6…34d28346` | rule `figure2_benchmarking` |
| `edfig5/supplementary_CHM13_benchmarking.nature.R` | `2cc0fc3b…e394be83e`[^q] | draws the submitted ED Fig. 5: `supplementary_CHM13_benchmarking.R` with Nature styling (Arial, 5–7 pt text, 8 pt lowercase panel letters, 183 × 160 mm, legend and tile-label layout, no overall title), Quartz PDF device. Plotted data identical to the unmodified script |
| `fig2/figure2_benchmarking.nature.R` | `bfac6415…85d1a451` | draws the submitted Fig. 2: `figure2_benchmarking.R` at 180 x 168 mm (the journal's main-figure limit is 180 x 170 mm), Arial, the published layout and lettering (bars in a and c, matrices in b and d), cells in percent, 5 pt bracket labels, Quartz PDF device. From KaryoScope-paper `main` (`5c11d87`) `scripts/` |
| `edfig5/supplementary_CHM13_benchmarking.R` | `587d359c…6b49b3bc` | the working-tree script, with the `tandem_repeat` category |
| `edfig5/supplementary_CHM13_benchmarking_old.R` | `66069e78…582c6c87` | the earlier version, without `tandem_repeat`, that drew the first-submission figure |
| `fig2/benchmark.smk` | `b41cf884…1a55aa90` as run | the working-tree rules file (uncommitted changes); the copy here differs only in the script paths, which point at the copies in this repository |

Inputs are the six `*.contrast.tsv` tables in `fig2/data/` (HG002 hap1 and hap2,
RepeatMasker and CenSat) and `edfig5/data/` (CHM13), each directory with a
`SHA256SUMS`, and the hierarchy
`vendored/KaryoScope-archive-resources/resources/databases/KS_human_CHM13_v2/KS_human_CHM13_v2.hierarchy.txt`.
The tables are copies of the pipeline outputs in
`$KS_PROJECTS/KaryoScope/results/{HG002,CHM13}/assembly/hap*/KaryoScope/KS_human_CHM13_v2/`
(rule `contrast_HG002` and its CenSat and CHM13 counterparts in `fig2/benchmark.smk`).
The Python scripts those rules call (`process_repeatmasker.py`, `priority_merge.py`,
`find_n_regions.py`, `fill_gaps.py`, `process_censat.py`, `fill_gaps_censat.py`,
`trim_bed_ends.py`, `contrast_HG002.py`) are in
`vendored/KaryoScope-archive/workflow/scripts/`, copied byte for byte from the
KaryoScope-archive working tree at `7c976e04`, where five of them were uncommitted;
`PROVENANCE.md` there gives the source and sha256 of each. `fig2/benchmark.smk` calls
these copies. The rules file resolves `resources/` and `results/` from the directory of the Snakefile that
includes it: write a one-line `Snakefile` (`include: "<repository>/benchmarks/fig2/benchmark.smk"`) in a
directory that holds both, and run `snakemake --cores 8 <the six *.contrast.tsv targets>` there (38 jobs,
about 10 min). The truth inputs are in `$KS_SOFTWARE/github/barthel/KaryoScope-archive/resources/`
(`KS_human_HG002/`: the RepeatMasker and CenSat `.bb` downloads and the assembly `.fai`;
`KS_human_CHM13/`: `CHM13_rep.bed`, `CHM13_reg.bed`, `CHM13.fasta.gz.fai`). All of them are
public downloads or are made from public downloads by rules in `fig2/benchmark.smk`: the HG002
`.bb` files by the `get_*_HG002` rules (T2T HG002 annotation bucket), the HG002 `.fai` files are
byte-identical to the public `hg002v1.1.{pat,mat}.fasta.gz.fai` of
`https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/`, and `CHM13_rep.bed`,
`CHM13_reg.bed`, and `CHM13.fasta.gz.fai` by the rules `get_fasta_CHM13` to
`get_region_featureset_CHM13` (CHM13 analysis set, UCSC `chm13v2.0_rmsk.bb`, CenSatData
`chm13v2.0.cenSatv2.1.bed`; byte-identical, checked 2026-11-30). The HG002
assemblies for `find_n_regions.py` are `$KS_REFERENCES/HG002/hg002v1.1_{PATERNAL,MATERNAL}.fasta.gz`,
and the KaryoScope annotations (`{repeat,region}.{presmoothed,smoothed}.features.bed.gz`, made
2026-04-09, commands in the next section) were moved to
`$KS_PROJECTS/KaryoScope/results/_archive_40thread/{HG002,CHM13}/hap*/`.
Checked 2026-11-29 with the vendored scripts only (`environment/d4z4.yml` for Python 3.11 and
bedtools 2.31.1; `bigBedToBed` from UCSC tools): every intermediate rule output is
byte-identical to the one on disk (12 per HG002 haplotype, 2 for CHM13), each
`bedtools unionbedg` output is byte-identical to the April one, and the six tables are
byte-identical to the committed ones (`SHA256SUMS` above).
`revision/concordance/ks_concord.sh` runs the same chain (`fill_gaps.py`,
`bedtools unionbedg`, `contrast_HG002.py`, the vendored copies) on any annotation BED.

### The KaryoScope annotations

The annotations were made on 2026-04-09 by the KaryoScope-archive Snakemake pipeline at
commit `7c976e04` (public in `barthel-lab/KaryoScope-museum`), run from
`$KS_PROJECTS/KaryoScope`. Its `.snakemake/metadata` records each command. The rules and
scripts are the committed `7c976e04` versions (the later working-tree edits of the rules and of
`smooth_features.py` date from 2026-04-22), and the check below reproduces the outputs with
them. Per haplotype, two steps
(rules `get_featureIDs_assembly` and `smooth_features_assembly`, 40 threads each), each
output then compressed with `bgzip -@ 40`:

```bash
# get_featureIDs: KaryoScope v1.1.0 native/get_featureIDs (make). Its source differs from the
# pipeline's workflow/scripts/get_featureIDs.cpp only in the #include paths and whitespace.
# DB: KS_human_CHM13_v2 (KMC, doi:10.5281/zenodo.20217996); its index/features.kmc_{pre,suf}
# and hierarchy.tsv are byte-identical to the pipeline's copies, and features.tsv differs only
# in the name of the first column.
get_featureIDs -d $DB/index/features.kmc_pre -i HG002.hap1.fasta.gz -t 40 -o features \
    -p HG002.hap1.KS_human_CHM13_v2
bgzip -@ 40 features/HG002.hap1.KS_human_CHM13_v2.combined.presmoothed.featureIDs.bed
# smooth_features.py: KaryoScope-archive 7c976e04 workflow/scripts/ (Python standard library only)
for fs in repeat region; do
  python smooth_features.py -i features/HG002.hap1.KS_human_CHM13_v2.combined.presmoothed.featureIDs.bed.gz \
      --phylogeny $DB/hierarchy.tsv --features $DB/features.tsv --feature_set $fs -t 40 -o KaryoScope
done
bgzip -@ 40 KaryoScope/*.features.bed
```

`smooth_features.py` writes both `<prefix>.<set>.presmoothed.features.bed` and
`<prefix>.<set>.smoothed.features.bed`; there is no scaffold or bin step. KaryoScope v1.1.0
(tag `4c09ce5`) gives the same files in one command (default smoothing; the outputs are named
`<input>.<db>.<set>.{presmoothed,smoothed}.bed.gz`, without `.features`):

```bash
export KARYOSCOPE_GET_FEATUREIDS=<KaryoScope v1.1.0>/native/get_featureIDs/build/get_featureIDs
karyoscope annotate -i HG002.hap1.fasta.gz -o <outdir> --db KS_human_CHM13_v2 \
    --feature-set repeat --feature-set region -t 40
``` The inputs, with
the names the pipeline gave them: `HG002.hap1.fasta.gz` and `HG002.hap2.fasta.gz` are
`$KS_REFERENCES/HG002/hg002v1.1_{PATERNAL,MATERNAL}.fasta.gz` (contigs `chr1_PATERNAL`, ...;
their `.fai` files equal the public `hg002v1.1.{pat,mat}.fasta.gz.fai` above), and
`CHM13.hap1.fasta.gz` is `$KS_REFERENCES/CHM13v2/chm13v2.0.fasta.gz`.

Checked 2026-11-30 on HG002 hap1 (SLURM, 40 threads): the combined featureIDs BED
(128,518,074 lines) and the four `{repeat,region}.{presmoothed,smoothed}.features.bed.gz`
equal the April files, decompressed content byte for byte, and the bgzip files are also
byte-identical. `get_featureIDs` took 5 min 11 s and 37.8 GB peak RSS, `smooth_features.py`
about 2.5 min and 8.5 GB per feature set. The v1.1.0 `karyoscope annotate` command above gives
the same four files, also byte for byte as bgzip files (8 min 50 s, 37.8 GB).

The scripts set `base_family = "Arial"`. Arial must be installed and visible to
fontconfig; otherwise R substitutes another font (DejaVu Sans in a bare conda
environment) without an error. Run from `benchmarks/`, in
`environment/benchmarks-r.yml`, with `R_LIBS_USER` unset (the scripts prepend
`R_LIBS_USER` to the library path):

```bash
H=../vendored/KaryoScope-archive-resources/resources/databases/KS_human_CHM13_v2/KS_human_CHM13_v2.hierarchy.txt
env -u R_LIBS_USER Rscript edfig5/supplementary_CHM13_benchmarking.nature.R \
    --rm edfig5/data/CHM13.hap1.KS_human_CHM13_v2.repeatmasker.vs.presmoothed.vs.smoothed.contrast.tsv \
    --cs edfig5/data/CHM13.hap1.KS_human_CHM13_v2.censat.vs.presmoothed.vs.smoothed.contrast.tsv \
    --hierarchy $H --outdir out/edfig5 --display-names --outlines
D=fig2/data/HG002
env -u R_LIBS_USER Rscript fig2/figure2_benchmarking.nature.R \
    --rm_hap1 $D.hap1.KS_human_CHM13_v2.repeatmasker.vs.presmoothed.vs.smoothed.contrast.tsv \
    --rm_hap2 $D.hap2.KS_human_CHM13_v2.repeatmasker.vs.presmoothed.vs.smoothed.contrast.tsv \
    --cs_hap1 $D.hap1.KS_human_CHM13_v2.censat.vs.presmoothed.vs.smoothed.contrast.tsv \
    --cs_hap2 $D.hap2.KS_human_CHM13_v2.censat.vs.presmoothed.vs.smoothed.contrast.tsv \
    --hierarchy $H --outdir out/fig2 --display-names --paired
```

With `--display-names` both scripts print the feature labels by their display names
(`common/display_names.py`, vocabulary `v2`): the bar rows, the matrix rows and columns, and the
Fig. 2 hierarchy-bracket labels, for example `active_hor` as "active HOR", `mixedAlpha` as
"mixed aSat", `Class_I_Retrotransposition` as "Class I Retrotransposition". R reads the table as
`common/display_names.v2.tsv`, which `python common/display_names.py --tsv v2` writes (regenerate
it after changing `display_names.py`). The two hierarchy parents that have no entry in the table,
`repeat` and `RNA`, print as they are, and the script lists them at the end of its log. In Fig. 2
the option also sets bracket labels of one bracket row that would overlap (`Class I
Retrotransposition` and `Class II DNA Transposition`) on successive lines under that row. The
bracket panels are therefore taller, and the row of matrices has relative height 1.75 instead of
1.45 (bar charts 1), so that the matrix cells keep about their size. The plotted data, the cell labels,
the page size and the text sizes are unchanged. Without the option the scripts draw the figures as
before (checked on Linux: the same PNG bytes, and the same PDF text, positions and sizes).

The final figures also use `--paired` (Fig. 2) and `--outlines` (ED Fig. 5), as in the commands above:

- **Order.** The repeat classes are in hierarchy order in the bars and in the matrix rows (with or
  without the options). Before, the bars of both figures and the matrix rows of ED Fig. 5 followed a
  hand-written list, so the ED Fig. 5 matrix had no diagonal.
- **`--paired` (Fig. 2).** One bar panel per feature set with two bars per class, the paternal haplotype
  above the maternal one, marked `pat` and `mat` beside the first class. No hierarchy brackets. The
  panels are arranged as in ED Fig. 5 (bars in the left column, the wider matrices in the right), and
  the page is 180 x 160 mm.
- **Outlines (`--paired`, `--outlines`).** A matrix cell that prints a number is outlined in the
  Equivalent colour of the bars when the KaryoScope label is the class itself, and in the Compatible
  colour when it is a parent of the class (the `compatibility` column of the contrast tables). Cells
  without an outline disagree.
- **Titles.** The bar panels are titled "Repeat feature set (RepeatMasker)" and "Region feature set
  (CenSat)". The matrices have no title, and their axes read "RepeatMasker annotation" or "CenSat
  annotation" and "KaryoScope annotation". The colour bar reads "% of class".

Drop the three options to draw the figures of the first final set (2026-11-21), apart from the order of
the repeat classes.

Check (without `--display-names`): `pdftotext -raw` of the two PDFs gives the same words as the submitted
`Fig2.pdf` (583) and `ED_Fig5.pdf` (495). On Linux the positions differ by the
`cairo_pdf` glyph spacing described below.

Checked 2026-10-20: the `_old.R` render reproduces every number printed in the
first-submission PDF. The `.nature.R` render plots the same data as the
unmodified `.R` (271 cells). Compared with `_old.R`, it adds the `tandem_repeat` bar
(panel a) and row and column (panel b), and every shared cell keeps its printed
label.
Both `.nature.R` scripts write PDFs with the macOS Quartz device, which places
glyphs at the font's true widths. `cairo_pdf` rounds advances to whole points,
which spaces 5–7 pt labels unevenly. Where Quartz is not available (e.g. Linux) they fall
back to `cairo_pdf` with a warning. Checked 2026-10-20 on Linux: the fallback Fig. 2
has the same text tokens as the submitted PDF, differing only in spacing. The
per-base concordance numbers themselves are reproduced by
`revision/concordance/ks_concord.sh`.

[^q]: Full sha256 `2cc0fc3b0552bba15a3ec3698247e16c165c5c3eac0d3162348add6e394be83e`, from KaryoScope-paper PR #42 (`f8f87db`, merged into `main` as `f208768`) `scripts/`: the panels are lettered across rows as in Fig. 2 (RepeatMasker bars and matrix in a and b, CenSat bars and matrix in c and d). Earlier versions differed only in the output device and the lettering.
