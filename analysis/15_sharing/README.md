# Cross-tissue analyses

Run each QTL class separately. The mashr fit adapts the original project code.
The remaining scripts reconstruct steps described in the methods. Use R,
data.table, mashr 0.2.79 and PLINK 1.9. All tables are tab-delimited with
headers unless noted. Examples assume the repository root.

## Cis signals and mashr

```bash
s=analysis/15_sharing
bash "$s/01_prune.sh" genotypes leads.tsv work/sharing
Rscript "$s/01b_prepare_z.R" work/sharing/strongid.all.uniq.txt manifest.tsv work/strong.tsv
Rscript "$s/01b_prepare_z.R" random_ids.tsv manifest.tsv work/random.tsv
Rscript "$s/02_fit_mash.R" work/strong.tsv work/random.tsv 0 work/fit
Rscript figures/prepare/export_mash_lfsr_binary_matrix.R work/fit/lfsr_m.s.RDS work/activity.tsv
```

* Pool per-tissue permutation winners into `leads.tsv`. Its first three columns
  are `phenotype_id`, `variant_id` and `qval`. Match genotype variant IDs to the
  summary tables. Use chromosome-position IDs such as `chr1_123`. Retain
  q < 0.05 and LD-prune sites with a 500-kb window, step 1 and r² threshold 0.1.
* `manifest.tsv` contains `tissue` and `file` for liver, muscle, splenic,
  intestine, kidney, brain, skin and gill. Each file contains all tested cis
  pairs with `phenotype_id`, `variant_id`, `slope` and `slope_se`. Harmonize
  effect alleles across tissues first. Use the unfiltered nominal results.
  The ID lists have one column `pair_id` formed as phenotype ID, underscore,
  variant ID. Supply an independently sampled random set of tested pairs to
  fit the mixture. The original random ID list is unavailable.
* The fit accepts TSV or RDS tables with one `id` or `pair_id` and eight
  tissue columns. It explicitly removes the identifier from the numeric matrix.
  With dropna 0, missing Z scores receive 0 and SE 1e6. Observed SEs equal 1.
  With dropna 1, incomplete strong rows are dropped. The implementation keeps
  standardized scores at alpha 0 to preserve the large SE for missing cells.
  This differs from the original alpha 1 call on a zero-filled matrix.
  Covariances are refitted on every run. The exported activity cutoff is
  LFSR < 0.05.

## Tissue similarity and sharing

```bash
Rscript "$s/03_similarity.R" medians.tsv - work/expression.tsv
Rscript "$s/03_similarity.R" effects.tsv active.tsv work/qtl.tsv
Rscript "$s/04_rand_index.R" profiles.tsv work/rand.tsv
Rscript "$s/06_effect_correlations.R" effects_long.tsv work/afc
Rscript "$s/07_sharing_regression.R" work/activity.tsv features.tsv work/models
```

* Similarity inputs have one unique feature column followed by tissues. For
  expression, PSI and PDUI, supply tissue medians. For LD-pruned QTLs, supply
  effect sizes and a matched binary activity matrix. Combine gene and SNP
  columns into one ID on both sides. Spearman correlations use features
  nonzero or active in at least one of the two tissues.
* `profiles.tsv` contains `name` and `file` for each similarity matrix, with
  identical tissue IDs. K-means clusters tissues and reports median unadjusted
  Rand agreement. The methods list k from 2 to 20. Eight tissues allow at
  most seven nontrivial clusters, so the script caps k by tissue count minus
  one and distinct profiles. It requires complete, finite matrices.
* `effects_long.tsv` contains `gene`, `snp`, `tissue`, `afc`, `phenotype` and
  `lfsr`. Supply signed aFC and mean tissue TPM, PSI or PDUI. Keep complete
  eight-tissue pairs active in at least one tissue. Spearman coefficients
  above 0.3 or below −0.3 define positive or negative covariation. The output
  retains the historical `Mean_TPM` column name for all three modalities.
* `features.tsv` contains one row per gene and SNP with `gene`, `snp`,
  `maf`, `distance` (bp) and `afc`. Supply the chosen pair-level estimates.
  Linear models report a joint regression of tissue count on features and
  marginal feature trends against tissue count as in Fig. 5g–i. The original
  rule for reducing tissue-specific effects to one estimate was unavailable.
  P values are given on a log10 scale to avoid underflow.

## Human–croaker expression comparison

```bash
Rscript "$s/05_human_expression.R" orthologs.tsv lyc.tsv lyc_map.tsv human.tsv human_map.tsv work/expression
```

Supply high-confidence one-to-one InParanoid reciprocal best hits with `LYC`,
`Human`, `identity_pct` and `coverage_pct`. The thresholds are 70% and 80%.
Each expression matrix starts with gene ID followed by sample TPM columns.
Each map contains `sample` and `tissue`. Use the study tissue names for Fig. 1d.
The analysis takes the tissue median after log2(TPM + 1), computes Pearson
correlations and saves Ward.D2 ordering. Supply a validated tissue map for
12 croaker and 49 human tissues. The script rejects mismatched dimensions.
