# KS_human_CHM13 (v1) database: metadata files

The `KS_human_CHM13` database (v1, KMC backend, *k* = 31) made the annotations behind
Fig. 3, Fig. 4, Fig. 5, ED Figs. 7 and 8, and Supp. Fig. 2. It is not in the KaryoScope
database registry, so `karyoscope download` does not install it. Its k-mer index is in
Zenodo record 17873678 (doi:10.5281/zenodo.17873678), which holds only the two KMC files.
The four other files of the installed database are here:

| file | sha256 (uncompressed) |
|---|---|
| `manifest.yaml` | `f1358d3c86cfed4e55e39ffe23202054e661b11c4dac88b3877d69211b20bc1f` |
| `hierarchy.tsv` | `0f211cfa8ed5e9be108036571655af72007277a05e7025a7cc34664b51f27e29` |
| `colors.tsv` | `e42744191a1d4497c61fc98412c15c903bd4c9941b1e5a4d67a7b38e5b4ad714` |
| `features.tsv.gz` (gunzip to `features.tsv`) | `534589c14c24e11db17341eff5bc30c2f0ec53c2b778acc9e77f337b927da5dc` |

They are copies of the database installed on the TGen cluster
(`$KS_SOFTWARE/github/barthel/KaryoScope/resources/registry/KS_human_CHM13/`). Below their
header lines, `features.tsv` and `hierarchy.tsv` are identical to
`resources/databases/KS_human_CHM13/KS_human_CHM13.features.txt` and `KS_human_CHM13.phylogeny.txt`
in the public `barthel-lab/KaryoScope-archive`.

To install the database under `<root>`:

```bash
D=<root>/KS_human_CHM13; mkdir -p $D/index
cp manifest.yaml hierarchy.tsv colors.tsv $D/
gunzip -c features.tsv.gz > $D/features.tsv
curl -L -o $D/index/features.kmc_pre "https://zenodo.org/records/17873678/files/KS_human_CHM13.kmc_pre?download=1"
curl -L -o $D/index/features.kmc_suf "https://zenodo.org/records/17873678/files/KS_human_CHM13.kmc_suf?download=1"   # 17.6 GB
md5sum $D/index/features.kmc_pre $D/index/features.kmc_suf
# cdc3f04b6256ef847c4ce420f24e48ed  features.kmc_pre
# ff4a75d919fda4f1e120c1603fc86832  features.kmc_suf
```

Then pass `--db KS_human_CHM13 --db-root <root>`. The `kmc_pre` md5 of the installed copy equals the
Zenodo value (checked 2026-11-30).
