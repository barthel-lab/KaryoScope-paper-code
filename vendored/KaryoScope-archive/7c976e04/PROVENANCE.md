# Provenance: vendored/KaryoScope-archive/7c976e04

The three scripts that scaffold and bin the HG002 annotations read by Fig. 1c
(`../../../hg002/README.md`, "How the BEDs were made"). They are copied from
`workflow/scripts/` of the KaryoScope-archive pipeline at commit `7c976e04`, the checkout the
pipeline ran from (`$KS_SOFTWARE/github/barthel/KaryoScope-archive`). `7c976e04` is public in
`barthel-lab/KaryoScope-museum`; the upstream sha256 values below are those of the files served
by that repository at that commit. Each copy has a header of four or five comment lines (source,
commit, author, use) and is unmodified below it. They use only the Python standard library.
Author (`git log`): Rhyker Ranallo-Benavidez. Licence: MIT, added to the pipeline repository in
`a1ab164`; a copy is `../../KaryoScope-archive-resources/LICENSE.MIT`.

| file | last change at or before `7c976e04` | upstream sha256 | vendored sha256 (with header) |
|---|---|---|---|
| `bin_features.py` | `f15c29b` (2026-04-09 15:11) | `d18932b598bb01d0719f788d489a44017e7f8048c065631921b805919dfdc651` | `a7c9996c4ae139ee6043353d348341ebb57650c74577f2f49d51e3ed0d4738e6` |
| `scaffold_stats.py` | `6d94b36` (2026-04-16) | `8c2b1614f057209222c74abae96f935c65928e8a13c1b1dc8c56a6de79fdbc02` | `322c6b8a8057117180e1f230b72fc66ef3fbfdc38210ecf62e7f9a4ccd6269d1` |
| `scaffold_features_cli.py` | `6f417a7` (2025-11-21) | `544e5736646de9198d876ef72267a0c1e63bc34d5ad8268dc04f67ae5df6e75c` | `899b09ead6e0390c9760f7856ec2d7185a2279d23fa653be8c2da8f5d0bfafee` |

The HG002 files were made on 2026-04-09 (rules ended 16:37-16:52). `scaffold_stats.py` was
committed again afterwards, in `6d94b36` (2026-04-16): a contig with telomeres at both ends is
flipped when its p-arm centroid lies after its q-arm centroid (before: when its first half has
more q-arm than its second half), and the internal node `arm` no longer counts as q-arm. The
stored `scaffold_stats.tsv` (written 2026-04-09 16:37) is the output of the `7c976e04` version,
byte for byte. The version committed before the run (`f15c29b`) gives a different file: it
reverses hap1 chrY (`chrY_hap1_chrY_PATERNAL_rc`, `TQCQCPT`, instead of
`chrY_hap1_chrY_PATERNAL`, `TPCQCQT`; the other 45 rows are the same). So the change was in the
checkout's working tree when the pipeline ran and was committed a week later; the copy here is the
`7c976e04` one.

`scaffold_features_cli.py` writes an f-string with a backslash inside an expression (line 110 of
the original), which Python accepts only from 3.12 on: use `../../../environment/figures.yml`
(Python 3.12.13), not `finals.yml` or `d4z4.yml` (3.11.17, `SyntaxError`).

## `bin_features.py`: this copy and `../bin_features.py` (`4434885`)

`../bin_features.py` (public `barthel-lab/KaryoScope-archive` `main`, `4434885`; upstream sha256
`154fdf9422b6cbbf9f84a7f463372f9b40dc942db950d805288738781323b64e`) makes the D4Z4 and centromere
windows. This copy differs from it in three ways (`ea5c2fe`, 2026-03-23, and `f15c29b`,
2026-04-09); the rest of the diff removes comments:

- **Novel only above half a bin.** `get_best_feature` gives a bin `novel` only when `novel` covers
  more than `binsize / 2` bp of it; otherwise the non-novel feature with the largest overlap wins.
  A novel/non-novel tie goes to the non-novel feature. `4434885` gives the bin whichever feature
  has the largest overlap, novel included, ties to the first feature seen. Affects every output of
  a binning without `--specific` or `--hierarchy`: here the three scaffolded `binned{100,100000,1000000}`
  files of each feature set (Fig. 1c reads `chromosome...binned1000000`, `region...binned100000`,
  `subtelomeric...binned100`). Only bins in which `novel` has the largest overlap (or ties for it
  and was seen first) but covers at most half the bin size can change; the threshold is half the
  full bin size also for the shorter last bin of a contig.
- **`--hierarchy` and `--feature-set` (new).** Read the database's `hierarchy.tsv`; only leaf
  features of that feature set (children that are never parents) compete in a bin when any is
  present, otherwise all features do, with the rule above. Used only for the per-haplotype
  `unscaffolded.binned1000000.specific` files that `scaffold_stats.py` reads; `4434885` cannot
  make these (its `--specific` selects features ending in `_specific`, which the v2 database does
  not have).
- **`--specific` (marked deprecated).** Still selects the `_specific` features, now through the
  same rule, so when a bin has no `_specific` feature the fallback over all features also applies the
  novel rule (`4434885`: plain maximum). Not used for any output of this repository.

Comment lines removed and the `prioritize_specific` argument renamed to `leaf_set` change no output.
For the number of bins the first difference changes in the three Fig. 1c files, see Check.

## Check

Checked 2026-11-30 (SLURM), running the commands in `../../../hg002/README.md` with these copies
(Python 3.12.13 and `bgzip` from `figures.yml`, `seqtk` 1.5) from the stored April
per-haplotype presmoothed BEDs: the `.telo` files, the four unscaffolded 1 Mb BEDs,
`scaffold_stats.tsv`, the scaffolded `chromosome`, `region` and `subtelomeric` BEDs, and the three
binned files Fig. 1c reads are byte-identical to the pipeline's files (decompressed and as files).

`../bin_features.py` (`4434885`) run on the same three scaffolded BEDs, per bp of the
5,999,406,768 bp each file covers:

| file | lines (`7c976e04` / `4434885`) | bp labelled differently | change (`4434885` -> `7c976e04`) |
|---|---|---|---|
| `chromosome...binned1000000` | 184 / 187 | 3,000,000 (0.050 %) | novel -> autosome (3 bins) |
| `region...binned100000` | 1,329 / 1,333 | 1,200,000 (0.020 %) | novel -> mon, HSat3, p_arm, aSat, q_arm, rDNA, ct (12 bins) |
| `subtelomeric...binned100` | 451,129 / 462,539 | 685,500 (0.011 %) | novel -> nonsubtelomeric 676,100 bp; TAR1, telomere classes, ITS 9,400 bp |

Every difference is a bin that `4434885` calls `novel` and this copy gives a named feature, as
the novel rule predicts.
