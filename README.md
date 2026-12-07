# Locus2Cell (L2C): locus-to-cell-type assignment

Locus2Cell (L2C) assigns each GWAS risk locus to the brain cell type in which its regulatory signal is best supported,
and tests whether the assignment is specific and reproducible. For each locus and cell type it combines two layers of
evidence. The chromatin score C is the sum of the posterior inclusion probabilities (PIP) of credible-set variants that
lie in a peak open in the cell type, each weighted by the peak's specificity for that type. The colocalisation score E
is the largest PP.H4 of a cell-type eQTL colocalisation whose top SNP lies in the locus window, counted when it reaches
a threshold (0.5 by default).

The two scores are added (A = C + E), and each locus gets a share per cell type (A divided by the sum of A across
types). The locus is assigned to the type with the largest share and classed as specific when that share is at least
0.5, shared when it is lower, and unassigned when there is no evidence in any type.

Locus2Cell starts from the outputs of standard upstream steps and does not run them: fine-mapping (for example SuSiE),
colocalisation (for example coloc) and peak calling. [docs/inputs.md](docs/inputs.md) describes every input table.

## Install

Python 3.10 or later.

```
git clone https://github.com/Mansoor-Research/locus2cell.git
cd locus2cell
pip install -r requirements.txt   # the exact versions used for the study (optional)
pip install .
l2c --version
```

The command is `l2c`; `locus2cell` is the same command under its long name.

## Commands

| Command | What it does |
|---|---|
| `l2c assign` | C, E, A, shares, assigned type and class per locus, for four maps: combined, chromatin only, colocalisation only and equal scale |
| `l2c compare` | between-trait permutation test of the mean cell-type share, with a Fisher test on hard assignments and bootstrap intervals |
| `l2c null` | locus-level matched null: each credible set is moved as a block to SNPs matched on TSS distance, allele frequency and open-chromatin share |
| `l2c replicate intervals` | agreement with an independent interval set from another assay (for example cell-type H3K27ac) |
| `l2c replicate snatac` | agreement with a reassignment using another snATAC data set (Cohen's kappa) |
| `l2c replicate bootstrap` | stability of each locus's assignment when donors are resampled |
| `l2c tables` | per-locus evidence table that brings the above together |

`l2c <command> --help` lists every option. Permutation and bootstrap tests use numpy's `default_rng` with the seed
in the settings (42), so results are reproducible.

## Quick start

```
l2c assign --trait AD --loci loci.csv --finemap finemap.csv --credible-sets credible_sets.parquet \
    --coloc coloc.parquet --peaks peaks.parquet --out out/assignment_AD.csv --counts out/counts_AD.csv

l2c compare --assignment AD=out/assignment_AD.csv --assignment Height=out/assignment_Height.csv \
    --contrast a:AD:Height:Microglia --out-dir out/compare

l2c null --trait AD --assignment out/assignment_AD.csv --credible-sets credible_sets.parquet \
    --peaks peaks.parquet --anchors gwas_snps_AD.parquet --tss gencode_transcripts.parquet --out-dir out/null

l2c replicate intervals --trait AD --assignment out/assignment_AD.csv --credible-sets credible_sets.parquet \
    --intervals h3k27ac_intervals.parquet --position-column pos_hg19 --out-dir out/replicate

l2c tables --trait AD --assignment out/assignment_AD.csv --coloc coloc.parquet --genes genes.parquet \
    --intervals out/replicate/intervals_per_locus_AD.csv --out out/table_AD.csv
```

Tables can be CSV, TSV or Parquet; the format follows the file extension.

## Outputs

- `assign`: one row per locus with `C_<type>`, `E_<type>`, `A_<type>`, `share_<type>` (combined score), and for each map
  `assigned_<map>`, `class_<map>`, `top_share_<map>` and `tie_<map>` (ties for the largest share are resolved by the
  order of `cell_types`); `primary` marks loci outside the MHC and APOE regions with a converged fine-mapping. The
  optional counts table gives the number of primary loci per map, class and type.
- `compare`: `compare_contrasts.csv` (difference in mean share, permutation null, one-sided p, BH q),
  `compare_fisher.csv`, `compare_mean_shares.csv` (95% bootstrap intervals), `compare_loci_used.csv`.
- `null`: `null_summary_<trait>.csv` (observed statistic, null mean and 95th percentile, one-sided p),
  `null_draws_<trait>.parquet`, and `null_failed_<trait>.csv` for loci without matched draws.
- `replicate`: `<test>_summary_<trait>.csv` and `<test>_per_locus_<trait>.csv`.
- `tables`: one row per locus; `support` counts the independent checks that agree with the assignment.

## Settings

The defaults are the values used in the study: the seven cell types and their order, the PP.H4 threshold, the class
cut-off, the excluded regions, the number of permutations and draws, the seed and the type mappings for the external
data sets. To change them, write a YAML file with only the keys to replace and pass it before the command:

```
l2c --config my_settings.yaml assign ...
```

The full list, with comments, is in [src/locus2cell/default_config.yaml](src/locus2cell/default_config.yaml).

## How the study used Locus2Cell

The accompanying study (citation below) assigned genome-wide significant loci of Alzheimer's disease (Bellenguez 2022, Wightman 2021, Uffelmann
2026), schizophrenia (Trubetskoy 2022) and two control traits (height, inflammatory bowel disease) to seven brain cell
types:

- chromatin from paired single-nucleus RNA and ATAC data of the dorsolateral prefrontal cortex of 16 neurotypical donors
  (GSE261983), with brainSCOPE cell-type labels;
- colocalisation with the Bryois 2022 cell-type eQTL;
- an independent assay: Nott 2019 H3K27ac intervals;
- an independent cohort: Morabito 2021 snATAC peaks.

The package reimplements the study's analysis scripts. Its outputs were checked against the study's for AD
(Bellenguez 2022):

| Step | Result |
|---|---|
| `assign` | output file byte-identical to the study's |
| `compare` (contrasts AD and SCZ against height and each other) | identical differences, null summaries, p, q and Fisher tests |
| `null` | all 1,000 null draws and the summary identical |
| `replicate intervals` (Nott H3K27ac) | identical for all three maps |
| `replicate snatac` (Morabito control donors) | identical labels, kappa and p |
| `replicate bootstrap` | identical stability for every locus |
| `tables` | identical values for all 51 primary loci |

The study ran some permutation tests for several traits from one shared random generator. Running one trait at a time,
as the commands do, reproduces those p-values exactly for the first trait the study ran (AD Bellenguez 2022); for other
traits the permutation p-values of `replicate intervals` and `replicate snatac` can differ in the last digits.

## Tests

```
pip install ".[test]"
pytest
```

The tests use small synthetic data. `tests/test_reproduce_study.py` reproduces the study's AD Bellenguez 2022
assignment byte for byte; it runs only when the study inputs are available (see the test's header) and is skipped
otherwise.

## Citation

Software: Jan SM, Wei D. Locus2Cell (L2C): locus-to-cell-type assignment. Zenodo.
https://doi.org/10.5281/zenodo.24930107 (all versions; version 1.0.0: https://doi.org/10.5281/zenodo.24930108).

The accompanying article will be added on publication. `CITATION.cff` gives the software citation; the study's
supplementary data are deposited separately on Zenodo (https://doi.org/10.5281/zenodo.24934798; the files are
available on the article's publication).

## Licence

MIT; see [LICENSE](LICENSE).
