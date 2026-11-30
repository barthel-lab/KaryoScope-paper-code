# Vendored code

Only the files that the Fig. 1b and Fig. 3 code paths import are copied. The
set was found by running both figures with an import tracer (every module file
loaded by the conductor process and by the figure script it launches). Each
Python file starts with a header naming its source repository, commit, and
authors.

## KaryoScope-ISCN (`barthel-lab/KaryoScope-ISCN` at `68a9816`, PR #87)

| file | used by |
|---|---|
| `KaryoScope_assembly_contig_zoom_plot.py` | Fig. 3 (stacked zoom plot, `--panel-letters --hide-scale-bars --no-refine --zoom-levels 5000000,500000,100000`) |
| `KaryoScope_assembly_figure.py` | Fig. 1b (and the three-row render with the hierarchy trees) |
| `KaryoScope_assembly_genome_plot.py` | imported by `KaryoScope_assembly_figure.py` |
| `plot_featureset_tree_bars.py` | imported by `KaryoScope_assembly_figure.py` (hierarchy trees) |

`68a9816` is the head of KaryoScope-ISCN PR #87 (`fig3/lowercase-panel-letters`,
not merged), branched from `main` (`4eb7128`). Its only change to these files is
in `KaryoScope_assembly_contig_zoom_plot.py`: `--panel-letters` draws lowercase
a, b, c (it drew A, B, C), as in the revised manuscript. The other three files
are unchanged from `4e42a98`, the commit the first Fig. 3 render used
(2026-08-28), to `68a9816`. KaryoScope-ISCN is
GPL-3.0-or-later, and its `LICENSE` is included.

Changes:

- 2026-11-25: `KaryoScope_assembly_figure.py`, `KaryoScope_assembly_contig_zoom_plot.py` and
  `plot_featureset_tree_bars.py` (style `label_name`, `multigroup_suffix`, `parent_bar_frac`) can print
  the display names of `../common/display_names.py` (`--display-names`; off by default, output unchanged).
  The contig zoom plot's own `noncentromeric_specific` -> "rDNA" override is removed; the table prints it.
  With `--display-names` the contig zoom plot lists each legend section in hierarchy order
  (`display_sort_key` of the section's feature set), the catch-all and "novel" entries last.

- `plot_featureset_tree_bars.py` reads its resource directory from
  `$KS_RESOURCES` when set (the original fixes it to a directory under `$HOME`).
  Set it to `vendored/KaryoScope-archive-resources/resources`. Its `draw_panel` takes an
  optional `style` (text sizes in the figure's units, bar length, Arial widths), used by
  `hg002/scripts/draw_fig1_trees.py` for Fig. 1b; `tick_exponents` and `min_bar_w_for_ticks`
  give the shortest bar at which the axis tick labels do not touch. Without `style` the drawing
  is unchanged.
- `KaryoScope_assembly_figure.py` has the options that draw Fig. 1b at its final
  size: `--chroms-per-row`, `--no-trees`, `--justify-rows`, `--legend-in-row`,
  `--colour-key` (with `--key-pt`, `--key-header-pt`, `--key-centre-on`,
  `--key-merge-colours`, `--key-label`, `--legend-with-key`), `--no-legend-colons`, `--chrom-gap`, `--margin`, and `--width-mm` with `--chrom-pt`, `--hap-pt`, `--size-pt`, and
  `--legend-pt` (see `hg002/README.md`). Without them its output is byte-identical
  to that of the original (grid and packed layouts checked).

## karyoscope_conductor (`barthel-lab/KaryoScope-conductor` at `0732e96`)

The YAML runner (`python -m karyoscope_conductor --config <yaml>`), at the
commit that KaryoScope-HG002 and KaryoScope-ROBs pin. Copied: the package
`__init__`, `__main__`, `common`, `config`, `pipeline`, `tsv_generator`, and the
two steps the figures use, `steps/iscn/assembly_figure.py` and
`steps/iscn/assembly_contig_zoom_plot_stacked.py`. Steps are imported by name
from the config's `pipeline:` list, so a config that names any other step
fails here. These files are unmodified.

## KaryoScope-archive-resources

Colour palettes, per-feature k-mer counts (`*.database.info.txt`), priority
files, and the v2 hierarchy for the `KS_human_CHM13` (v1) and
`KS_human_CHM13_v2` databases, from the KaryoScope-archive pipeline at commit
`7c976e04` (`resources/`), the commit the HG002 and ROB setups pinned. Later
commits of that repository add an MIT licence (`LICENSE.MIT`).

The figure scripts also import `karyoplot`
(`barthel-lab/KaryoScope-plotlib`, public, GPL-3.0), installed by
`environment/figures.yml` at commit `f59c5fd`.

## Check

On the same inputs, the vendored copy and the original repositories at the
commits above give identical SVG and PNG output, for Fig. 3 and for the
HG002 figure.

## KaryoScope-archive `bin_features.py` (`barthel-lab/KaryoScope-archive` at `4434885`)

| file | used by |
|---|---|
| `KaryoScope-archive/bin_features.py` | binning of the pangenome annotations into the 100 bp (D4Z4) and 100 kb (centromere) windows that `d4z4/` and `centromere/` read |

The script assigns each bin the feature with the largest overlap, ties going to
the first feature seen. It is unchanged below its header. KaryoScope v1.1.0
`karyoscope bin` uses a different rule (a bin is novel only above 50 % novel,
and ties are broken alphabetically), so it does not reproduce these windows.
`revision/a2-k-sensitivity/step4/scripts/v1-region-rebuild/bin_features_feb2026.py`
is the same code under a different header.

## KaryoScope-archive Fig. 1c scripts (`KaryoScope-archive/7c976e04/`, at `7c976e04`)

| file | used by |
|---|---|
| `KaryoScope-archive/7c976e04/bin_features.py` | binning of the per-haplotype HG002 annotations (1 Mb, leaf features only, `--hierarchy`) and of the scaffolded files (100 bp, 100 kb, 1 Mb) that Fig. 1c reads |
| `KaryoScope-archive/7c976e04/scaffold_stats.py` | chromosome assignment and orientation of the HG002 contigs |
| `KaryoScope-archive/7c976e04/scaffold_features_cli.py` | writes the scaffolded HG002 BEDs from that table |

From `workflow/scripts/` of the pipeline checkout at `7c976e04` (public in
`barthel-lab/KaryoScope-museum`), the commands in `hg002/README.md`. Each file is unchanged
below its header. This `bin_features.py` is not the `4434885` one above: it calls a bin novel only
when novel covers more than half of it, and has `--hierarchy`/`--feature-set`.
`KaryoScope-archive/7c976e04/PROVENANCE.md` lists the sha256 values and the differences.


## KaryoScope-archive centromere interval scripts (`barthel-lab/KaryoScope-archive`)

| file | commit | used by |
|---|---|---|
| `KaryoScope-archive/get_centromeres.py` | `5752434` | `centromere/inputs/make_inputs.py`, step 1: per-sample centromere intervals |
| `KaryoScope-archive/pangenome_T2T_chromosome_centromere2.py` | `ea5c2fe` | `centromere/inputs/make_inputs.py`, step 2: the 24 per-chromosome BEDs |

Both are unchanged below their headers. `get_centromeres.py` is the version that wrote the
intervals (2026-02-11); later versions were changed for the v2 database, whose labels have no
`_multigroup1` suffix, and on v1 annotations they treat `arm_multigroup1` as centromeric and give
different intervals. `pangenome_T2T_chromosome_centromere2.py` at `ea5c2fe`
differs from the 2026-02-11 commit only by reading gzipped BEDs.

## KaryoScope-ISCN analysis modules (`KaryoScope-ISCN/src/`, at `5507369`)

The A6 Robertsonian parameter sweep and the A2 step 3 k-sweep import
`karyoscope_iscn.core.{bedio,cumulative,detect,refine}` and `karyoscope_iscn.reference`.
`KaryoScope-ISCN/src/karyoscope_iscn/` contains those modules, the modules they import in
turn, and the `chm13v2.0` reference tables, unmodified, from commit `5507369` (branch
`feat/refine-pivot-and-k-sweep`, merged into `main` as `fd2aab0`). This is a different commit
from the four figure files above. Point `$KS_ISCN_SRC` at `KaryoScope-ISCN/src` to use them.
Each file's sha256, the authors, and the reason the commit is pinned are listed
in `KaryoScope-ISCN/src/PROVENANCE.md`.

## KaryoScope-archive benchmark scripts (`KaryoScope-archive/workflow/scripts/`)

The eleven Python scripts that the rules of `benchmarks/fig2/benchmark.smk` call: the truth
processing for the Fig. 2 and Extended Data Fig. 5 contrast tables (`process_repeatmasker.py`,
`priority_merge.py`, `find_n_regions.py`, `fill_gaps.py`, `process_censat.py`,
`fill_gaps_censat.py`, `trim_bed_ends.py`, and `get_repeat_featureset.py` and
`get_region_featureset.py`, which make the CHM13 truth sets `CHM13_rep.bed` and `CHM13_reg.bed`), the per-base classification (`contrast_HG002.py`),
and the runtime aggregation (`aggregate_assembly_benchmarks.py`). They are copied unmodified (one path in a docstring of the last is written with `$KS_PROJECTS`)
from the pipeline checkout at `7c976e04` (the commit named above for the resources), five of
them from its working tree, where they were never committed. `PROVENANCE.md` there lists each
file's source and sha256. `revision/concordance/ks_concord.sh` also uses `fill_gaps.py` and
`contrast_HG002.py` from here.
