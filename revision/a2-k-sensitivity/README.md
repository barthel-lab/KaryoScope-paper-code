# A2: sensitivity to *k*

This directory contains Steps 0-4 of the *k* sweep.

- `scripts/run_step01.sh`: Step 0 (pre-flight) and Step 1, the k-mer uniqueness
  sweep on the `repeat` feature set (`hks node-stats`).
- `scripts/run_a2_step2.sh`, `run_a2_step2_k11.sh`: Step 2, annotation of each
  assembly at each *k* on the HKS backend, with per-base leaf, internal-node, and
  novel fractions per feature set.
- `scripts/run_a2_concord.sh`: Step 2b, per-base concordance of each *k* compared
  with *k* = 31, in both directions.
- `step4/`: novel fraction, divergence, the D4Z4 array calls, and the centromere
  clustering as a function of *k*. Read `step4/RESULTS.md`.

- `step3/`: the Robertsonian breakpoint re-derived at every *k*. The scripts
  read every per-sample scaffold name and coordinate from the Robertsonian
  translocation (ROB) configuration (`$ROBS_CONFIG`, see `../../robs/README.md`),
  and need dbGaP access to the ROB assemblies. The result table contains ROB
  coordinates and is withheld. The manuscript states the result: across
  *k* = 21-61 the breakpoint moves by at most 900 bp. Read `step3/README.md`.
- `build-specs/`: the build specs of the six databases
  `HKS_human_CHM13_v2_k{11,21,31,41,51,61}` that Steps 1-4 read, and the rules
  that make their source feature sets from public downloads. See below.

## Database build specs

The A2 databases were built on 2026-08-03 with `karyoscope build` from one spec per
*k*. The spec files and databases under `$KS_WORK/ks_build_sources/chm13v2_ksweep/`
were removed in the 2026-11-27 purge of the scratch file system.

- `build-specs/make_spec.sh K [EXTERNAL_MEMORY_DIR]` writes `build.k<K>.yaml`. It is the
  generator that wrote the A2 specs, recovered from a 2026-09-03 session transcript
  that printed it in full together with the first 60 of the 74 lines of
  `build.k31.yaml`; those 60 lines equal the generator's output. The specs differ
  from each other only in the header comment, `id:` and `kmer: s:`. Changes from the
  original: the three absolute paths are read from `$KS_CHM13_FEATURESETS`,
  `$KS_V2_COLORS` and `$KS_REFERENCES`, and an optional second argument adds
  `build: external_memory:`. With the default paths and no second argument the
  output is byte-identical to the original generator's, for all six *k*.
- `build-specs/build_ksweep.sh`: the SLURM build script
  (`sbatch --export=ALL,K=31[,EXTMEM=1] --mem=96G build_ksweep.sh`). It writes the spec
  and builds into `$KS_WORK/ks_build_sources/chm13v2_ksweep/db`, the `--db-root` that
  the A2 scripts read.

Inputs of the spec:

| input | source | sha256 |
|---|---|---|
| genome | `$KS_REFERENCES/CHM13v2/chm13v2.0.fasta` (T2T CHM13v2.0 analysis set) | |
| `CHM13_chr.bed`, `.priority.txt` (25 rows) | `build-specs/featuresets/make_chr_gen.sh` | `7aff5643…`, `d03aa84d…` |
| `CHM13_reg.bed`, `.priority.txt` (3,453 rows) | `benchmarks/fig2/benchmark.smk`, rules `get_censat_CHM13`, `process_censat_CHM13`, `get_region_featureset_CHM13` | `86a785e2…`, `a395b21a…` |
| `CHM13_rep.bed`, `.priority.txt` (4,423,198 rows) | `benchmarks/fig2/benchmark.smk`, rules `get_repeatmasker_CHM13`, `process_repeatmasker_CHM13`, `sort_repeatmasker_CHM13`, `merge_repeatmasker_CHM13`, `get_repeat_featureset_CHM13` | `0e4e3971…`, `d1eb213e…` |
| `CHM13_gen.bed`, `.priority.txt` (612,909 rows) | `build-specs/featuresets/make_chr_gen.sh` | `994257d5…`, `239c5ed7…` |
| `CHM13_acro.bed`, `.priority.txt` (168 rows) | `build-specs/featuresets/make_acro_subtelo.sh` | `bfb42a69…`, `5219699c…` |
| `CHM13_subtelo.bed`, `.priority.txt` (2,604 rows) | same | `6b7f96cb…`, `146d3ed3…` |
| `colors.tsv` | `HKS_human_CHM13_v2/colors.tsv` of the Zenodo deposit ([doi:10.5281/zenodo.21150216](https://doi.org/10.5281/zenodo.21150216), `HKS_human_CHM13_v2.tar.gz`); default of `build_ksweep.sh` | `12e8bc6a…` |

The six BED and priority files are the ones the shipped `HKS_human_CHM13_v2` was
built from. They sit in the working tree of the KaryoScope-archive checkout
(`$KS_SOFTWARE/github/barthel/KaryoScope-archive`) and are not committed there
(`make_spec.sh` reads them from there by default). All six are remade byte for byte
from public downloads by the rules of KaryoScope-archive `workflow/rules/resources.smk`
(commit `7c976e04`):

- `region`, `repeat`: the rules `get_censat_CHM13` to `get_region_featureset_CHM13` and
  `get_repeatmasker_CHM13` to `get_repeat_featureset_CHM13` of
  `benchmarks/fig2/benchmark.smk` (with `get_fasta_CHM13` and `index_CHM13`), which
  make these two files as truth sets for the CHM13 self-benchmark; checked byte for
  byte on 2026-11-30 (`vendored/KaryoScope-archive/workflow/scripts/PROVENANCE.md`).
- `chromosome`, `gene`: `build-specs/featuresets/make_chr_gen.sh`. It runs the rules
  `get_fasta_CHM13`, `index_CHM13`, `get_chromosome_featureset_CHM13`, `get_gtf_CHM13`
  and `get_gene_featureset_CHM13` with the scripts copied into `build-specs/featuresets/`.
  The gene set comes from NCBI RefSeq annotation release `GCF_009914755.1-RS_2025_08`
  (GTF md5 `93449ecc8a1b2c67148a9ab40956089a`). The rule `get_gtf_CHM13` downloads the
  GTF from the NCBI assembly directory, which holds only the newest release; by
  2026-11-30 NCBI had replaced RS_2025_08 there with RS_2026_11 (annotation date
  2026-11-07), which gives a different `CHM13_gen.bed` (613,487 rows). The script reads RS_2025_08 from the NCBI
  `annotation_releases` archive instead. On 2026-11-30 the FASTA (decompressed), its
  `.fai`, the GTF and all four outputs were byte-identical to the archive files (7 of 7
  files compared with `cmp`).
- `acrocentric`, `subtelomeric`: `build-specs/featuresets/make_acro_subtelo.sh`. It runs
  the rules of KaryoScope-archive `workflow/rules/resources.smk` (commit `7c976e04`) with
  the scripts copied into `build-specs/featuresets/` and the `priority_merge.py` of
  `vendored/KaryoScope-archive/workflow/scripts/`. It downloads the CHM13v2.0 FASTA and
  the T2T RepeatMasker 4.1.2p1 2022Apr14 BED (md5 `a08290b83c8b2b20ff1b5e820bfa90e5`).
  On 2026-11-30 every intermediate and all four outputs were byte-identical to the
  archive files (14 of 14 files compared with `cmp`).

`acrocentric` starts from `andrea.fixed.plus.PHR.bed` (81 rows: SST1 7, PJ 5, PHR 59,
DJ 5, rDNA 5), a curated file that no rule makes. It was never committed to
KaryoScope-archive and is copied here from that checkout's working tree.
Origin: from Andrea Guarracino, then curated by hand; details to follow.

Files in `build-specs/featuresets/`, copied byte for byte from KaryoScope-archive
`workflow/scripts/` at `7c976e04` (the same blobs as at `e444420`; `7c976e04` is public
through barthel-lab/KaryoScope-museum, see `../../vendored/KaryoScope-archive/workflow/scripts/PROVENANCE.md`):

| file | sha256 |
|---|---|
| `canonical_noncanonical_telo_bed.py` | `813f972813cded1a42d914ec34f910044de81783d0aac63d00ffe2bd74b37541` |
| `distance_merge.py` | `e756c6a6d1ac60e69867bc563176f765b0d0424ec40eb1beaebb9f8e21e24e98` |
| `get_acrocentric_featureset.py` | `4703a703af68bc76f846550d43b89ee0c1b38329cfd91b9c441bcee9a30003e2` |
| `get_subtelomeric_featureset.py` | `784acc6ceca27815c68c9767d086df81ad4f8592d9f70e3cc766f57128f32386` |
| `TTAGGG_repeatmasker.R` | `cf54df77a25ee66ba18090aaca082f968b7b242a4b7d2dc76684e66800a5f253` |
| `get_chromosome_featureset.py` | `37c5a91bcca792b084c61688da4d4d4ef18223211e8a1f6b4c4ca3dc3d189b8f` |
| `get_gene_featureset.py` | `35c45ad42bfa7e277ad73231f6e55bb41a68a2312762ccfcf925e36cbf6fd014` |
| `andrea.fixed.plus.PHR.bed` (working tree, untracked) | `2f095e340e0ac7ded37ff79f34962901bd167b008e80ffd92f33b863ec7987cb` |

The colours file is `HKS_human_CHM13_v2/colors.tsv` of the Zenodo deposit of
`HKS_human_CHM13_v2` (doi:10.5281/zenodo.21150216, `HKS_human_CHM13_v2.tar.gz`, md5
`2cd17dc51d2002fbf96b20a65909c86c`), sha256
`12e8bc6a93fc22ba822f78e4ffd3ee70ee19c4276c24f0489f3ad1169d5d7a5e`. `build_ksweep.sh`
uses it by default: unless `$KS_V2_COLORS` is set, it takes `colors.tsv` (or
`colors.tsv.bak.20261104`) from `HKS_human_CHM13_v2` in the database registry and stops
if the sha256 differs. The registry copy on the cluster gained four `strand` rows on
2026-11-04, one of which gives `categorized` a second colour; the deposited file is
`colors.tsv.bak.20261104` next to it.

**Check (2026-11-30).** One rebuild at *k* = 31 with `build_ksweep.sh` and
`EXTMEM=1` (karyoscope 2.3.0, hks 0.4.0, 16 threads): 29 min 51 s, peak RSS 32.3 GB
(`/usr/bin/time -v`), 22.0 GB on disk. Its `hierarchy.tsv` and `colors.tsv` hold the
same rows as those of the deposited `HKS_human_CHM13_v2` in a different order. HG002
hap1 (`hg002v1.1_hap1.fasta.gz`), annotated with `-t 16 --no-bgzip` against the rebuild
and against the installed `HKS_human_CHM13_v2`, gives byte-identical BEDs for all six
feature sets, presmoothed and smoothed, genome-wide (12 of 12 files) and on
`chr21_hap1`. `step4/scripts/job1-novel/novel_stats.py` on the rebuild's BEDs (N
regions of `HG002.hap1.n_regions.bed` renamed `_PATERNAL` to `_hap1`) reproduces the
12 `hg002hap1`, *k* = 31 rows of `step4/results/novel_by_k.tsv` in every field
(75,396,753 novel of 2,940,260,101 evaluated bp before smoothing).
