# HG002 assembly figure (Fig. 1b)

`conf/` and `scripts/check_data.sh` are from `barthel-lab/KaryoScope-HG002` at
commit `27885ba`. `requirements.txt` is the original pin list and is kept for
the record. Use `../environment/finals.yml` instead (see Run). Changes from that commit:

- `conf/hg002.yaml` runs only the `iscn.assembly_figure` step, points
  `scripts.iscn` at `../vendored/KaryoScope-ISCN`, and has a placeholder for
  `colors_dir`. It has a second analysis, the Fig. 1b render (see Fig. 1).
- `scripts/setup.sh` and `scripts/sync_data.sh` are not copied. They cloned
  private repositories and copied data from the TGen cluster over SSH.

The figure is drawn by `vendored/KaryoScope-ISCN/KaryoScope_assembly_figure.py`,
called through the vendored `karyoscope_conductor`. The first analysis in
`conf/hg002.yaml` draws the karyotype in three rows of eight chromosomes, plus the
chromosome, region, and subtelomeric hierarchy trees (the render behind the first
submission's Fig. 1b-e). The second draws Fig. 1b.

## Inputs

`data/KS_human_CHM13_v2/` must hold the KaryoScope annotation of the HG002
v1.1 diploid assembly with the `KS_human_CHM13_v2` database:

- `HG002.assembly.KS_human_CHM13_v2.<featureset>.presmoothed.scaffolded.binned{100,100000,1000000}.features.bed.gz`
  for `chromosome region repeat gene acrocentric subtelomeric`.
- the centromere BED named in `conf/hg002.yaml`
  (`...centromeres_v1coords.bed`: v1 centromere coordinates mapped onto the v2
  scaffold names). It is committed here, in
  `data/KS_human_CHM13_v2/` (see Centromere windows).

`scripts/check_data.sh` lists what is missing. On the TGen cluster the BEDs were
under `$KS_PROJECTS/KaryoScope/results/HG002/assembly/combined/KaryoScope/`.

The figure reads three of them: `chromosome...binned1000000` (the genome tracks),
`region...binned100000` (the centromere zooms), and `subtelomeric...binned100` (the
telomere zooms). The others are checked by `check_data.sh` but not read.

### How the BEDs were made

On 2026-04-09, by the KaryoScope-archive Snakemake pipeline at commit `7c976e04` (public in
`barthel-lab/KaryoScope-museum`), run from `$KS_PROJECTS/KaryoScope` (commands from its
`.snakemake/metadata`). The diploid assembly was not annotated as one file: each haplotype
was annotated, then the two were scaffolded together, and only presmoothed annotations
were used.

1. Annotate each haplotype, `HG002.hap1.fasta.gz` = `$KS_REFERENCES/HG002/hg002v1.1_PATERNAL.fasta.gz`
   and `HG002.hap2.fasta.gz` = `...MATERNAL.fasta.gz`, with `KS_human_CHM13_v2` (KMC): the two
   commands in `../benchmarks/README.md` ("The KaryoScope annotations"), for the feature sets
   `chromosome`, `region`, and `subtelomeric`. These are the same April files as the Fig. 2
   inputs, in `$KS_PROJECTS/KaryoScope/results/_archive_40thread/HG002/hap{1,2}/`.
2. Scaffold and bin, with `bin_features.py`, `scaffold_stats.py`, and `scaffold_features_cli.py`
   from `workflow/scripts/` at `7c976e04`, vendored in
   `../vendored/KaryoScope-archive/7c976e04/` (Python standard library only; this
   `bin_features.py` is not the `4434885` copy in `../vendored/KaryoScope-archive/`; the
   differences are in `../vendored/KaryoScope-archive/7c976e04/PROVENANCE.md`), `seqtk` 1.5,
   `bgzip`, and the database's `hierarchy.tsv` (`$DB`). `$REPO` is this repository's checkout. Python 3.12 or later is needed
   (`scaffold_features_cli.py` does not parse under 3.11): `../environment/figures.yml` has
   Python 3.12.13 and `bgzip`, not `seqtk`; `finals.yml` has Python 3.11.

```bash
D=KS_human_CHM13_v2
S=$REPO/vendored/KaryoScope-archive/7c976e04
for h in hap1 hap2; do
  seqtk telo HG002.$h.fasta.gz > HG002.$h.telo
  for fs in chromosome region; do
    python $S/bin_features.py -b 1000000 --hierarchy $DB/hierarchy.tsv --feature-set $fs \
        -i HG002.$h.$D.$fs.presmoothed.features.bed.gz -o - \
      | bgzip -c > HG002.$h.$D.$fs.presmoothed.unscaffolded.binned1000000.specific.features.bed.gz
  done
done
python $S/scaffold_stats.py \
    --chromosome_bed HG002.hap{1,2}.$D.chromosome.presmoothed.unscaffolded.binned1000000.specific.features.bed.gz \
    --region_bed HG002.hap{1,2}.$D.region.presmoothed.unscaffolded.binned1000000.specific.features.bed.gz \
    --telo HG002.hap1.telo HG002.hap2.telo \
    --output HG002.$D.presmoothed.scaffold_stats.tsv --min_scaffold_length 5000000
for fs in chromosome region repeat gene acrocentric subtelomeric; do
  out=HG002.assembly.$D.$fs.presmoothed.scaffolded.features.bed
  python $S/scaffold_features_cli.py --stats HG002.$D.presmoothed.scaffold_stats.tsv \
      --bed HG002.hap{1,2}.$D.$fs.presmoothed.features.bed.gz --output $out
  bgzip -@ 40 $out
  for b in 100 100000 1000000; do
    python $S/bin_features.py -b $b -i $out.gz -o - \
      | bgzip -c > HG002.assembly.$D.$fs.presmoothed.scaffolded.binned$b.features.bed.gz
  done
done
```

Checked 2026-11-30 (SLURM) from the April per-haplotype presmoothed BEDs, with the vendored
scripts in `figures.yml` (Python 3.12.13, its `bgzip`) and `seqtk` 1.5: the two `.telo` files, the
four unscaffolded 1 Mb BEDs, `scaffold_stats.tsv`, the three scaffolded BEDs (`chromosome`,
`region`, `subtelomeric`), and the three binned files the figure reads equal the files on the
cluster, as decompressed content and as file bytes (bgzip files included). The `4434885`
`bin_features.py` on the same scaffolded BEDs gives different binned files: 3.0 Mb of the
`chromosome` 1 Mb file, 1.2 Mb of the `region` 100 kb file, and 0.69 Mb of the `subtelomeric`
100 bp file (of 6.0 Gb each) are `novel` there and a named feature here. "Run" below, with
`data/KS_human_CHM13_v2/` holding only these three remade files and the committed window
file, gives both SVGs byte-identical to the final ones. The annotation step itself was
checked on hap1 (see `../benchmarks/README.md`).

## Run

Run it in `../environment/finals.yml`, the environment the final Fig. 1 was drawn in, with
Arial set up as in "Fig. 1" below:

```bash
conda env create -f ../environment/finals.yml && conda activate ks-paper-finals
export PYTHONNOUSERSITE=1
export KS_RESOURCES=$PWD/../vendored/KaryoScope-archive-resources/resources
sed "s|<KS_RESOURCES>|$KS_RESOURCES|" conf/hg002.yaml > conf/hg002.run.yaml
PYTHONPATH=../vendored/KaryoScope-conductor python -m karyoscope_conductor --config conf/hg002.run.yaml
```

Output: `results/assembly_figure/HG002_figure_v2_v1cen_grid.svg` and
`results/assembly_figure/HG002_fig1b_two_rows.svg`. `finals.yml` has no `rsvg-convert`, so
the conductor writes no PNG there and gives no message about it (in an environment with
`rsvg-convert` it also writes a `.png` next to each SVG). Fig. 1 is composed from the SVG.
In `figures.yml` the same commands run, but the SVG is not byte-identical to the final: with
the fontconfig of "Fig. 1" the colour key and scale legend of panel c move by up to 0.004 mm,
and without it (no Arial in that environment) by up to 3 mm.

## Fig. 1

Fig. 1 has three panels at the Nature main-figure size (180 mm wide, at most 170 mm
tall): a, the FISH and KaryoScope schematic; b, the hierarchy of the region feature set
(the tree of Extended Data Fig. 2b), which shows what a feature-set hierarchy is; and c,
the HG002 karyotype with its colour key. The other hierarchy trees of the first
submission's Fig. 1c-e are Extended Data Figs. 1b and 3b.

Panel c (called panel b below and in `conf/hg002.yaml`, where it was drawn first) is the second analysis in `conf/hg002.yaml`, which runs
`KaryoScope_assembly_figure.py` with these options, added in this repository
(without them the output is unchanged):

| option | effect |
|---|---|
| `--chroms-per-row 12` | two rows: chr1 to chr12, then chr13 to chr22, X, and Y |
| `--no-trees` | no hierarchy trees (the scale legend goes below the last row) |
| `--justify-rows` | each row spread from the left margin to the right margin, with equal gaps between chromosomes |
| `--legend-in-row` | the scale legend in the free space of the last row (under chr17 to chr21, left of chrX) instead of a band below it; the script stops if it does not fit |
| `--colour-key region,subtelomeric` | a swatch key of the labels drawn in the centromere zooms (region feature set) and subtelomere zooms (subtelomeric feature set), plus novel, with the colours of the same colour files as the tracks, in the free space of the first row it fits in (under chr8 to chr12); entries 5 pt (`--key-pt`), headers 6 pt bold (`--key-header-pt`); the script stops if it does not fit |
| `--key-centre-on chr9` | the key placed so the gap between its two headers is centred under chr9's lowest Mb labels |
| `--key-merge-colours`, `--key-label OLD=NEW` | one key entry per colour within a group, the labels joined with ' / ', and an entry renamed |
| `--legend-with-key` | the scale legend in the key's row, left of the key, its last line on the key's last baseline |
| `--no-legend-colons` | legend rows read Genome, Centromere, and Subtelomere, without colons |
| `--width-mm 180` | page written 180 mm wide, with text sized in printed points: chromosome names 6.5 pt (`--chrom-pt`), h1 and h2 5.5 pt (`--hap-pt`), Mb labels 5 pt (`--size-pt`), and legend 6 pt (`--legend-pt`) |
| `--margin 6` | 6-unit page margin |
| `--scale 1.76` | genome tracks at 1.76 px/Mb (1.4 in the first submission): taller chromosomes, to fill the 170 mm page |

The zoom factors do not depend on the arrangement or on `--scale`: the legend prints
4.9x for the centromere windows and 2158x for the 25 kb telomere windows, as in the
first submission. The inputs and the centromere window file are the same.

`scripts/draw_fig1_trees.py` draws panel b, the region tree, with
`plot_featureset_tree_bars.draw_panel` (the function that drew the Extended Data trees, given
text sizes in printed points): labels 5.8 pt, k-mer counts and axis ticks 5 pt, 72 mm wide (the
k-mer bars are lengthened to that width; they are never shorter than what keeps the axis tick
labels 1 pt apart). The bold root label ("region") is left out (`--no-header`; the figure legend
names the feature set), and the k-mer axis is titled "Number of *k*-mers" (5.8 pt, *k* in italic)
on the tick-label row, ending just left of the first tick (`--axis-title`, `--axis-title-pt`).

`scripts/compose_fig1.py --compact-a --tree tree_region.svg` places panel a top left with short
arrows (its four columns are placed individually and each arrow is cut from the .ai: head and
the end of its shaft), the tree top right, and the karyotype below, and letters them a, b, c.
`--hap-labels pat mat` prints the haplotype headers of the karyotype (`h1`, `h2`) as `pat` and `mat`
(hap1 is the paternal haplotype of HG002, hap2 the maternal); each keeps its centre, size and font,
and the relabelled panel SVG is written as `Fig1_panel_b.svg` next to the output. Without the option
the headers read `h1` and `h2`.
Without `--compact-a` and `--tree` it writes the two-panel figure (panel a centred). Panel
a is cropped from the published Illustrator file
(`illustrator/sources/HG002_figure_v2_v1cen_grid.ai`, PDF-compatible, not
modified) as vector artwork. Everything below panel a is deleted from the copy
first. Panel a is scaled so its smallest text prints at 5.05 pt (141 x 57 mm), and
its row labels FISH and KaryoScope are set again in Arial Bold at 7 pt. Panel
letters are 8 pt bold lowercase Arial.

`compose_fig1.py` and `check_fig1.py` need PyMuPDF, which `figures.yml` does not
have. Run them in `../environment/finals.yml` (PyMuPDF 1.27.2, cairosvg 2.9.1, Arial
from `mscorefonts`). The final Fig. 1 was drawn with PyMuPDF 1.26.5; in `finals.yml`
every step of this section and of "Run" above reproduces it (PNG and SVGs byte for byte,
PDF with the same raster and words, apart from the trailer `/ID`, a `/Producer` entry and
the subset tag of the bold Arial; see `../environment/README.md`). `d4z4.yml` has PyMuPDF 1.28.2 and also runs both
scripts, but there the text of the composed PDF moves by less than 0.01 pt. See
`../environment/README.md` ("Arial") for the font setup.

```bash
conda activate ks-paper-finals; export PYTHONNOUSERSITE=1
# fontconfig must return Arial for "sans-serif" (cairosvg converts the SVG text)
python scripts/draw_fig1_trees.py --featuresets region --label-pt 5.8 --width-mm 72 \
    --no-header --axis-title "Number of *k*-mers" --axis-title-pt 5.8 \
    --display-names --no-multigroup --out-dir results/fig1_trees
python scripts/compose_fig1.py \
    --ai ../illustrator/sources/HG002_figure_v2_v1cen_grid.ai \
    --panel-b results/assembly_figure/HG002_fig1b_two_rows.svg \
    --arial-bold $CONDA_PREFIX/fonts/arialbd.ttf --compact-a --tree results/fig1_trees/tree_region.svg \
    --hap-labels pat mat --out results/Fig1
python scripts/check_fig1.py results/Fig1.pdf --no-header --axis-title "Number of *k*-mers" \
    --display-names --no-multigroup
```

Output: `results/Fig1.pdf` (vector, fonts embedded) and `results/Fig1.png` (300
ppi), 180 x 169.8 mm, text 5.0 to 7.0 pt; panel a 103 x 56.6 mm with 8.3 mm
between its columns (21.4 mm in the two-panel figure). The script stops if the PDF
holds a font other than Arial or if the page is taller than 170 mm.
`scripts/check_fig1.py` checks the page, text sizes, fonts and panel letters, compares
each tree row by row (label, k-mer count, colour) with the generator's tree and its
colours with the colour files, checks the axis title and the missing header (`--axis-title`,
`--no-header`; a tree without its header is identified by its labels), and finds overlapping text; `--reference` compares the
karyotype labels with an earlier Fig. 1, `--ed-tree` the region tree with ED Fig. 2b.

Labels print as display names (`../common/display_names.py`, 2026-11-25): `display_names: true` in
`conf/hg002.yaml` (the colour key; the merged red entry is renamed with
`--key-label "aSat / aSat HOR / active HOR=aSat / active HOR"`), and `--display-names` on
`draw_fig1_trees.py` and `check_fig1.py`. The tree prints no text after a parent row's count
(`--no-multigroup`); `--parent-bars thin` draws parent rows' bars thinner instead, and without
`--no-multigroup` a parent row's count is followed by "(multigroup)".

## Centromere windows (Fig. 1b)

The Fig. 1b zoom windows are the rows of
`data/KS_human_CHM13_v2/HG002.assembly.KS_human_CHM13_v2.region.presmoothed.scaffolded.centromeres_v1coords.bed`
(46 rows, sha256 `b7390b9381d49a6c3f0f4e4e4583f8813aefc2c00c1fe97da1af7b2a33d29080`).
The original file was not found. This one was rebuilt with
`scripts/make_centromeres_v1coords.py` from the two scaffolded centromere BEDs
of the same assembly:

| input | database | sha256 |
|---|---|---|
| `HG002.assembly.KS_human_CHM13.region.presmoothed.scaffolded.centromeres.bed` | `KS_human_CHM13` (v1) | `151b0a121cbfd92c08fa0ee8397707828dcef7a162ae41856c0963e798502754` |
| `HG002.assembly.KS_human_CHM13_v2.region.presmoothed.scaffolded.centromeres.bed.gz` | `KS_human_CHM13_v2` | `8243e6bd036cd27474f56cc9a2de878458e3f58ecefe634d9c3ac6855c6eac64` (uncompressed `0e9a7c26def1d979024bbf0a4e391874c7f0fd88d19a8fbb625b8f0cdf18fb63`) |

```bash
python3 scripts/make_centromeres_v1coords.py <v1 centromeres.bed> <v2 centromeres.bed.gz> \
    > data/KS_human_CHM13_v2/HG002.assembly.KS_human_CHM13_v2.region.presmoothed.scaffolded.centromeres_v1coords.bed
```

The two inputs list the same 46 chromosomes in the same order. Each output row
takes the v2 scaffold name (`chr1_hap1_chr1_PATERNAL`) and the v1 coordinates
(row of `chr1_hap1_chr1_hap1`). All 46 window lengths equal the 46 zoom-window
lengths printed in Fig. 1b.

## Status

The first submission's Fig. 1 is an Illustrator composition built on the
three-row render. It was exported with `illustrator/nature_ai_export.py --relabel C=E,E=C`, so panel c is the chromosome tree and panel e the subtelomeric tree. The
render committed in KaryoScope-HG002 was made with KaryoScope-ISCN `4d1b086`.
Run with the standard
`HG002.assembly.KS_human_CHM13_v2.region.presmoothed.scaffolded.centromeres.bed.gz`
instead of the window file, the vendored code produces output identical
to that of the un-vendored KaryoScope-ISCN `4e42a98` and conductor `0732e96` (the
Fig. 1 files are unchanged from `4e42a98` to the vendored `68a9816`).
