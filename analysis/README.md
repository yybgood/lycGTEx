# Analysis workflow

Run the numbered modules in dependency order. Use Bash on Linux, R and Python 3.10+. Each script takes positional inputs listed at the top or in the module guide. Create working directories under work/ and use distinct output prefixes per tissue, trait and molecular phenotype. Supply matching sample and variant identifiers throughout. Tables are tab-delimited with headers unless noted. Matrices have row IDs in column one and samples in columns. BED intervals are zero-based, half-open. TSS and variant positions are one-based.

The code combines refactored study scripts with reconstructions following the manuscript. It replaces scheduler jobs and single-tissue runs with parameterized commands. External tools and intermediate data must be supplied separately. Numbers indicate dependencies, not a command to run every file in sequence.

| Stage | Inputs and operations |
|---|---|
| [01 Reads](01_reads) | Run DNA and RNA alignment separately. Supply indexed GCA_003711585.2, ADAPTERS for DNA and the HISAT2 prefix for RNA. Merge StringTie transcripts. Set NR_BLAST, provide a two-column transcript-to-gene map without a header, redirect 03 to a peptide FASTA and search NR and Swiss-Prot. |
| [02 Variants](02_variants) | Call per sample, joint genotype per chromosome and impute with BEAGLE_JAR. Use a phased 836-individual WGS panel for RNA imputation. Keep the 27 validation individuals separate. Merge chromosome VCFs before tissue filtering. Use unique variant IDs, consistent chromosome names and DS dosages. |
| [03 Molecular phenotypes](03_phenotypes) | Run featureCounts, LeafCutter or DaPars2 for each tissue. Set LEAFCUTTER and DAPARS. Supply annotated UTR BED and chromosome names. Redirect 03b to a PDUI matrix. Use 04 with expression, psi (LeafCutter numerator/denominator counts) or pdui. Supply sample for expression filtering per Supplementary Methods. The optional gene mode implements the earlier gene prevalence filter. PCA uses combined matrices. |
| [04 Covariates](04_covariates) | Estimate PEER factors from INT values. Choose the retained count per tissue and modality using variance explained. Include sex when available. Build GCTA matrices. Run 03 once per chromosome with its leave-one-chromosome-out GRM. Supply a feature map with id, gene, chr and tss. Run 04 separately on INT values for fastGWA. |
| [05 Cis mapping](05_cis) | Assemble residual BEDs, run TensorQTL with optional groups for PSI and PDUI. The mapping wrapper calls 03. Filter nominal parquet files with 04. For sex interactions, use 05b with an interaction file, group map and replicate count, then 06 on best.tsv. Refit selected pairs within each sex. Use 07 for Fig. 2a–c. |
| [06 Trans mapping](06_trans) | Use GEM tracks converted to bedGraph, fastGWA on INT traits and PEER/sex covariates, then filter, clump and correct across features. Supply per-feature SNP annotations (SNP, map75, gene_map, crossmap), cross-mapping flags within 1 Mb and GEC effective test counts. Use 05 for matched cis comparisons. |
| [07 Effects](07_effects) | Set AFC to the aFC script and PHASER to the phASER checkout. Run 02 per sample, 03 per tissue. Provide phase-compatible IDs and a low-mappability blacklist. Assemble confidence limits and heterozygote counts for 04. Replication uses independent spleen P-values. Compute variance contributions for independent signals with 05. |
| [08 Fine-mapping](08_finemap) | Run 02 once per independent signal. It calls 01 with a lead-by-sample dosage matrix. Redirect 03 to a TSV and run 04. As in the source implementation, normalize likelihoods within the r² ≥ 0.3 set and retain the smallest 95% set. |
| [09 Annotation](09_annotation) | Run [SnpEff](09_annotation/snpeff), ATAC-seq and motif scans separately. Convert associations with gene IDs using 02b on stdin. Supply TORUS variant and gene maps. |
| [10 Regulatory analyses](10_regulatory) | Project annotations, compare matched intervals, group regulatory loci and evaluate TAD enrichment. |
| [11 GWAS](11_gwas) | Use trait-specific PLINK files and sex covariates in sample order. Start from genotypes before the xQTL MAF filter. GEMMA uses MAF ≥ 0.01. Clump separately per trait. |
| [12 Enrichment](12_enrichment) | Use the complete genotyped universe and physical chromosome lengths for 200-block jackknife. For QTLEnrich set QTLENRICH to its src directory, combine per-chromosome tables with one header, and run each trait. Pool each method and modality separately, then export for Fig. 4a. |
| [13 Colocalization](13_colocalization) | Harmonize alleles and signed LD. Supply snp, pos, beta1, se1, maf1, n1 and matching fields ending in 2. Use conditional statistics for independent signals. Run eCAVIAR separately with lead r2 and both LD matrices. Combine results by chr, pos, p, method, pp4 and clpp. Use 03 and 06 for association counts and Fig. 4b, 04 for tissue contributions and 05 for cis–trans mediation. |
| [14 Candidate genes](14_candidates) | Test coexpression and GO Biological Process enrichment using a species-specific term-to-gene table. |
| [15 Tissue sharing](15_sharing) | Fit mashr, compare tissue profiles and analyze one-to-one human orthologues. |
| [16 Comparative analyses](16_evolution) | Infer divergence times, transfer coordinates, evaluate conservation and compare expression and regulatory effects. |

## Example

From the repository root, with one tissue's expression matrix, sample covariates and GRMs ready:

~~~bash
mkdir -p work/cis
for c in {1..24}; do
  Rscript analysis/04_covariates/03_residuals.R work/expression.int.tsv work/map.tsv \
    work/expression.cov.tsv work/grm.$c "$c" work/cis/$c.bed
done
bash analysis/05_cis/01_assemble.sh work/cis/traits work/cis/{1..24}.bed
bash analysis/05_cis/02_map.sh work/genotypes work/cis/traits.bed.gz work/cis/expression
~~~

## Software and reconstruction notes

Study versions include GATK 4.1.9, Beagle 4.1, featureCounts 2.0.3, LeafCutter 0.2.9, DaPars2 2.2.1, PEER 1.3, [TensorQTL 1.0.10](https://github.com/broadinstitute/tensorqtl/tree/v1.0.10), GCTA fastGWA 1.93, [phASER](https://github.com/secastel/phaser), aFC 0.3, TORUS 1.1.0, GEMMA 0.98.5, QTLEnrich v2, coloc 5 and [eCAVIAR 2.2](https://github.com/fhormoz/caviar). Use PLINK 1.9 and PLINK 2 with clumping support. Install the read and annotation tools named by each shell script. Python dependencies include NumPy, pandas, pyarrow and Biopython. R dependencies include edgeR, impute, peer, qvalue, coloc, susieR, lme4, clusterProfiler, data.table and mashr. See modules 09, 10, 15 and 16 for additional requirements.

Reconstructed steps include read processing, variant calling, eigenbasis REML residualization, interaction permutations, selected annotations, GWAS integration and comparative analyses. The INT uses the [RankNorm](https://cran.rstudio.org/web/packages/RNOmni/RNOmni.pdf) offset of 3/8. Cis thresholds use the largest beta-approximated P passing tissue-wide BH FDR < 0.05. Fit interaction beta distributions to permuted gene minima. Check GRM sparsity, permutation counts, sample maps, transcript-to-gene assignments, conditional statistics and LD inputs against the study design before use. The figure inputs include study-specific summaries beyond the outputs produced directly by these modules.
