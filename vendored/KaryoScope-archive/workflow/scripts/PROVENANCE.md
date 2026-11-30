# Provenance: vendored/KaryoScope-archive/workflow/scripts

The scripts that the rules of `benchmarks/fig2/benchmark.smk` call to make the six
`*.contrast.tsv` tables of Fig. 2 and Extended Data Fig. 5, and the CHM13 truth sets `CHM13_rep.bed`
and `CHM13_reg.bed` that the CHM13 tables are compared with (and the runtime aggregation rule in
the same file). They are copied byte for byte from the KaryoScope-archive Snakemake pipeline
checkout at `$KS_SOFTWARE/github/barthel/KaryoScope-archive` (HEAD `7c976e04`), the checkout
the tables were made from on 2026-04-21. No header was added, so each file's sha256 equals that
of its source. The one exception is `aggregate_assembly_benchmarks.py`, where the results directory
in the usage example of the docstring is written with `$KS_PROJECTS` (both sha256 values are in the table).

Commit `7c976e04` and its parent `48fb59f` are in the private
`barthel-lab/KaryoScope-archive-copy` (its `main` is `a1ab164`, which adds the MIT licence and
priority files and changes none of these scripts). They are not in the public
`barthel-lab/KaryoScope-archive`, whose `main` (`4434885`) has a different history: there
`fill_gaps.py`, `process_repeatmasker.py`, `process_censat.py` and `priority_merge.py` differ
from the copies below, `get_repeat_featureset.py` and `get_region_featureset.py` are older versions,
and the other five files do not exist. Commit `7c976e04` is also in the public
`barthel-lab/KaryoScope-museum`, where both `get_*_featureset.py` files have the same git blobs as the
copies here.

Five of the eleven files were never committed: three were modified in the working tree and two
were untracked. For those the source is "working tree" and the sha256 is the identity. Each
modification time precedes the end time that Snakemake recorded for the rule that ran it
(`.snakemake/metadata` of `$KS_PROJECTS/KaryoScope`), and every rebuilt intermediate is
byte-identical to the one on disk (see Check).

| file | source | sha256 | working-tree mtime | rules |
|---|---|---|---|---|
| `process_repeatmasker.py` | committed, `7c976e04` (unchanged in the working tree) | `669a71bf86d338c4c4258e35e8f77e7936d3acc9bd256d7c7036cd9cd0d2c7ed` | | `process_repeatmasker_HG002` |
| `priority_merge.py` | committed, `7c976e04` (unchanged) | `2ab1fbf15611a04c93e862cbc1236a99782d237cc4aa23b114542cfc131887cb` | | `merge_repeatmasker_HG002` |
| `process_censat.py` | committed, `7c976e04` (unchanged) | `f8a117ce8b2ae94db014fd108aa3a643cb486e7d183297f44e2b9b0a5cd9e302` | | `process_censat_HG002` |
| `find_n_regions.py` | working tree, untracked | `c473b07af37b83d9d460297c5687798dd7844f93c9fdc2724f2a46c0fe8a25ee` | 2025-12-01 12:17 | `find_n_regions_HG002` (ran 2026-04-21 14:22) |
| `fill_gaps.py` | working tree, modified from `7c976e04` (committed blob `002be29`) | `5dd2a4a63c8c67c7fc31f2a6697bfce76bef2ccab9fb6a796025f0f0c1f621bb` | 2026-04-21 14:25 | `fill_gaps_HG002` (ran 14:30) |
| `fill_gaps_censat.py` | working tree, modified from `7c976e04` (committed blob `f200837`) | `3954371e93cf31496c31f367dd4321a7c0e7b7a55ab2fd18eb770e8254a1959c` | 2026-04-21 14:26 | `fill_gaps_censat_HG002` (ran 14:30) |
| `trim_bed_ends.py` | working tree, untracked | `0c61a7f8f02444cc82b5c39613ff40cf64b1bb9f6139d1d5cd98fc4e7192509d` | 2026-04-21 09:12 | `trim_repeat_CHM13`, `trim_region_CHM13` (ran 09:25-09:27) |
| `contrast_HG002.py` | working tree, modified from `7c976e04` (committed blob `dcbad11`) | `70b2b69596fa5fe942b78a31a565c90660087d5ec7d35c1ee0499aee52e1560a` | 2026-04-21 11:21 | `contrast_HG002`, `contrast_censat_HG002`, `contrast_CHM13`, `contrast_censat_CHM13` (ran 10:29-14:36) |
| `get_repeat_featureset.py` | committed, `7c976e04` (unchanged in the working tree) | `90fb607f38dc548a3191050ffcb25b5caf89d90b640ff20c732989e7f623f551` | | `get_repeat_featureset_CHM13` (makes `CHM13_rep.bed`) |
| `get_region_featureset.py` | committed, `7c976e04` (unchanged in the working tree) | `03f3c3193848db16786161fdc600b46f794733477c7fe9f83bd56cf9b75d7764` | | `get_region_featureset_CHM13` (makes `CHM13_reg.bed`) |
| `aggregate_assembly_benchmarks.py` | working tree, untracked; the results directory in the usage example of the docstring is written as `$KS_PROJECTS/KaryoScope/results` (source sha256 `b01b31cd13926ec78b100b42cbd79c412a8d2300c3626f28379a96abea771e38`) | `67b2a4afa2cfe2c72ba1541af60550420dfbff284b2e4d24d157b614463f68ce` | 2026-04-22 09:55 | `aggregate_assembly_benchmarks` (runtime tables, not the contrast tables; needs pandas) |

What the three modifications do:

- `fill_gaps.py`: `--kmer-size K` ends each contig K - 1 bases early (KaryoScope annotates
  n - K + 1 positions), and `--gaps` labels the N runs from `find_n_regions.py` `exclude`, each
  run extended K - 1 bases to the left.
- `fill_gaps_censat.py`: the same two options, for the CenSat truth.
- `contrast_HG002.py`: `--merge 'a,b,c:name'` scores several labels as one (the repeat tables
  use `Simple_repeat,Satellite,Low_complexity,Noninterspersed:tandem_repeat`). Without
  `--merge` its output is that of the committed version.

`contrast_censat_CHM13` ended at 10:29, before the last change to `contrast_HG002.py` (11:21).
That change only adds `--merge`, which the rule does not use, and the rebuilt CHM13 CenSat table
is byte-identical to the committed one.

`benchmarks/fig2/benchmark.smk` is the working-tree rules file (sha256
`b41cf884bdf384754d16ab2ba2f815f16ba06204abdee0ac6ed7de0c1a55aa90`, modified from `7c976e04`)
with only the script paths changed: Python scripts point here, the two R scripts to
`benchmarks/fig2/figure2_benchmarking.R` and `benchmarks/edfig5/supplementary_CHM13_benchmarking.R`
(both byte-identical to their untracked working-tree sources, sha256 in `benchmarks/README.md`).

The scripts use only the Python standard library, except `aggregate_assembly_benchmarks.py`
(pandas). Authors (`git log` of the committed versions): Rhyker Ranallo-Benavidez (also
committing as tbenavi1, same e-mail address). Licence: MIT, added to the pipeline repository in `a1ab164`; a copy
is `vendored/KaryoScope-archive-resources/LICENSE.MIT`.

## Check

Checked 2026-11-29, running the shell command of each rule in `benchmarks/fig2/benchmark.smk`
with these copies only (Python 3.11.17 and bedtools 2.31.1 from `environment/d4z4.yml`;
`bigBedToBed` from UCSC tools for the two `.bb` conversions):

- truth chain: from the RepeatMasker and CenSat `.bb` downloads and the HG002 v1.1 assemblies
  (`bigBedToBed`, `process_repeatmasker.py`, `bedtools sort`, `priority_merge.py`,
  `find_n_regions.py`, `fill_gaps.py`; `grep`, `bedtools sort`, `process_censat.py`,
  `fill_gaps_censat.py`), all 12 outputs per haplotype are byte-identical to the April files in
  the pipeline's `resources/KS_human_HG002/`. For CHM13, `trim_bed_ends.py` reproduces
  `CHM13_rep.trimmed.bed` and `CHM13_reg.trimmed.bed`.
- comparison: `bedtools unionbedg` of the rebuilt truth and the April annotation BEDs
  (`results/_archive_40thread/`) is byte-identical to the April `*.vs.presmoothed.vs.smoothed.bed`
  for all six comparisons, and `contrast_HG002.py` on it gives the six committed tables
  (`benchmarks/fig2/data/SHA256SUMS`, `benchmarks/edfig5/data/SHA256SUMS`) byte for byte.
- CHM13 truth sets (checked 2026-11-30): from fresh downloads of the CHM13 analysis set, the UCSC
  `chm13v2.0_rmsk.bb`, and CenSatData `chm13v2.0.cenSatv2.1.bed`, the rules `get_fasta_CHM13` to
  `get_region_featureset_CHM13` reproduce the pipeline's `CHM13.fasta.gz.fai`,
  `CHM13.RepeatMasker{,.processed,.processed.sorted,.processed.sorted.merged}.bed`,
  `CHM13.censat.processed.bed`, `CHM13_rep.bed` (sha256 `0e4e3971…d97385`),
  `CHM13_reg.bed` (sha256 `86a785e2…5dda87`) and both priority files byte for byte, and
  `trim_bed_ends.py` on them gives the April `CHM13_rep.trimmed.bed` and `CHM13_reg.trimmed.bed`
  that `compare_CHM13` and `compare_censat_CHM13` read.
