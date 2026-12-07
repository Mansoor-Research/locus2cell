# Input tables

Positions are GRCh38 unless stated. Chromosomes can be written `1` or `chr1`. Extra columns are ignored. Cell-type names
follow `cell_types` in the settings; the defaults are Astrocytes, Endothelial, Excitatory_Neurons, Inhibitory_Neurons,
Microglia, Oligodendrocytes and Pericytes.

## Loci (`assign --loci`)

One row per locus.

| Column | Meaning |
|---|---|
| `locus_id` | unique identifier |
| `chr`, `lead_snp`, `lead_pos_hg38` | lead variant |
| `window_start`, `window_end` | locus window; colocalisation counts for a locus when its top SNP lies in this window |
| `tier` (optional) | for example `gws`; `--tier gws` keeps only these loci |
| `trait`, `lead_p` (optional) | copied to the output |
| `mhc`, `apoe_region` (optional) | flags; if absent, set from `excluded_regions` in the settings (window overlaps the region) |

The study defined loci by 1 Mb clumping of genome-wide significant leads, with a window of the lead plus or minus 500 kb.

## Fine-mapping flags (`assign --finemap`, optional)

| Column | Meaning |
|---|---|
| `locus_id` | as in the loci table |
| `converged` | whether fine-mapping converged; only converged loci are primary |
| `ld_mismatch`, `n_cs`, `s_hat` (optional) | copied to the output |

Without this table every locus counts as converged.

## Credible sets (`--credible-sets`)

One row per variant and credible set, from a fine-mapping method such as SuSiE (the study: `susieR::susie_rss`, L = 10,
95% credible sets, minimum absolute correlation 0.5).

| Column | Meaning |
|---|---|
| `locus_id`, `chr`, `pos_hg38` | variant |
| `pip` | posterior inclusion probability |
| `cs_id` | credible set number; 0 for variants in no credible set (these are ignored) |
| `pos_hg19` (optional) | for `replicate intervals` with intervals in GRCh37 (`--position-column pos_hg19`) |

## Colocalisation (`--coloc`)

One row per trait, gene and cell type, from a colocalisation method such as `coloc.abf`. Several files can be given.

| Column | Meaning |
|---|---|
| `trait` | must match `--trait` |
| `cell_type` | eQTL cell type; mapped to the settings' cell types by `coloc_cell_types` |
| `chr`, `top_snp_pos_hg38` | position of the SNP with the largest posterior for a shared variant |
| `PP_H4` | posterior probability of one shared causal variant |
| `gene_symbol` (optional) | shown by `l2c tables` |

## Peaks (`--peaks`, `replicate snatac --external-peaks`)

One row per peak; peaks must not overlap. A variant is in a peak when start < position <= end.

| Column | Meaning |
|---|---|
| `chr`, `start`, `end` | peak |
| `open_<type>` | true if the peak is open in the cell type |
| `spec_score_<type>` | cell-type specificity, between 0 and 1 |
| `peak_id`, `summit_celltype` | needed only by `replicate bootstrap` |

In the study, a peak was open in a type when the data authors called its summit in that type, or when its CPM was at
least 2 in at least 25% of donors; specificity was the peak's CPM in the type divided by the sum over the seven types.
For `replicate snatac` the external table needs these columns for the types in `replicate.snatac_types`.

## Interval set (`replicate intervals --intervals`)

| Column | Meaning |
|---|---|
| `chr`, `start`, `end` | interval |
| `cell_type` | interval type; assigned types are mapped to these by `replicate.interval_types` |

## Donor pseudobulk (`replicate bootstrap --pseudobulk`)

Counts per peak: a `peak_id` column, then one column per cell type and donor named `<cell type>|<donor>`. CPM is computed
per column over all peaks in the table. The study kept donor and type pairs with at least 10 nuclei.

## Anchor SNPs (`null --anchors`)

The SNPs of the trait's GWAS summary statistics, used as random positions for the matched null.

| Column | Meaning |
|---|---|
| `chr` (or `chr_num`) | chromosome; only autosomes are used |
| `pos_hg38` | position |
| `maf` (or `MAF`) | minor allele frequency |

## TSS (`null --tss`)

Either `chr` and `tss`, or transcripts with `chr`, `strand`, `txStart` (0-based) and `txEnd`, from which the TSS is
txStart + 1 on the plus strand and txEnd on the minus strand. The study used all GENCODE v46 transcripts.

## Genes (`tables --genes`)

`gene`, `chr`, `tss`, and optionally `gene_type` (only `protein_coding` rows are used when it is present). Used for the
nearest gene to the lead variant.

## Paired loci (`tables --paired NAME=PATH`)

`locus_id` and `assigned`: the type assigned to the matching locus in another GWAS of the same trait.
