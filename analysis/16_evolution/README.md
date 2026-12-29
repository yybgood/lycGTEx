# Comparative analyses

Use separate clean working directories for dating, mapping and conservation.
Set $EV to the absolute path of this directory before changing directory.
The code expects Bash on Linux, Python 3.10+ with NumPy, and R with qvalue.
Provide data locally. No sequences, variants, sample lists or fitted models are bundled.

## 1. Species tree and orthologues

The 13-species pipeline uses OrthoFinder 3.1.5, DIAMOND, MAFFT, PAL2NAL,
Perl, Gblocks, IQ-TREE 3 and PAML 4.10.10. Put executables on PATH and
set PAL2NAL, GBLOCKS and MATRIX to absolute paths for pal2nal.pl, Gblocks
and jones.dat. Review CPU settings before running on a shared host.

Prepare inputs.all13.tsv with columns species, protein and cds. Use the
taxon identifiers in tree_utils.py and matching representative FASTA
headers of the form Species_name|gene. Run the numbered shell scripts
01 through 06 in order, including 03_run_alignment.sh. Inspect codon
QC, partitioned topology and likelihood convergence before continuing.

```bash
d="$EV/01_phylogeny"
bash "$d/07_prepare_chains.sh"
for stage in prior posterior; do
    for chain in 1 2; do
        STAGE="$stage" CHAIN="$chain" bash "$d/08_run_mcmctree.sh"
    done
    bash "$d/09_check_chains.sh" "$stage" || exit 1
done
bash "$d/10_export_time_tree.sh"
python3 "$d/11_extract_crocea_divergence.py"
```

The main profile retains the project's TimeTree soft bounds in Myr and
the salmonid outgroup split. Inspect final_results/main and chain
diagnostics. Keep the full MCMC output for each run in its own directory.
After OrthoFinder, 12_one_to_one.py takes four arguments, the pairwise TSV,
the focal and partner column names, and an output TSV. Supply gene-level
identifiers and reconcile species prefixes with each QTL input before joining.

## 2. Tissue SNP mapping

Prepare crocea_chr/chr1.fa through chr24.fa with Corrected_scaffold_1
through Corrected_scaffold_24 headers and a target FASTA per species in
targets/ named albiflora.fa, polyactis.fa, mykiss.fa or salar.fa.
Provide tissues.tsv with tissue and pvar columns for spleen, muscle,
liver, brain, intestine, kidney, gill and skin. PVAR or VCF must include
a #CHROM header. The alignment wrapper combines the archived LAST 1654
training, per-chromosome alignment and genome-wide reciprocal filters.

```bash
set -e
d="$EV/02_liftover"
python3 "$d/02_map_tissues.py" prepare --manifest tissues.tsv
for species in albiflora polyactis mykiss salar; do
    bash "$d/01_align.sh" "$species"
    for chr in {1..24}; do
        python3 "$d/02_map_tissues.py" map --target "$species" --chrom "$chr"
    done
    python3 "$d/02_map_tissues.py" summarize --target "$species"
done
python3 "$d/02_map_tissues.py" combine
```

Inspect mapped/all_targets_tissue_conversion_rates.tsv and mapped/targets/.
The denominator counts unique eligible SNP positions. Coordinates on
both assemblies are one-based and reported on the forward strand.

## 3. Conservation and overlap

These scripts reconstruct selected stages from the recorded methods.
External preparation is required for chromosome partitions, neutral sites,
element projection, and joining genotype, variant and orthologue tables.
Use the same genome build throughout. Inspect the reconstructed filters
against the original input tables before interpreting results.

1. Prepare a Cactus sequence file per chromosome from repeat-masked
   genome partitions, with the two-species guide tree and matched FASTAs.
   Run 01_align_partition.sh SEQFILE REFERENCE NEW_DIRECTORY. Validate
   the export and supply sorted, single-copy MAF with forward reference.
2. Pool vetted fourfold sites from complete nonoverlapping CDS models.
   Run 02_fit_neutral.sh TREE FOURFOLD_FASTA PREFIX once for both species.
3. Run 03_score_elements.sh MAF PREFIX.mod CHROMOSOME NEW_DIRECTORY
   REFERENCE TARGET using PHAST and matching species identifiers.
   Supply the posterior WIG as single-base BED4. Run 04_filter_elements.sh
   DIRECTORY POSTERIOR_BED REPEAT_BED with BEDTools. The filter retains
   whole elements of at least 20 bp with 95% callable coverage, at most
   20% repeat coverage, complete scores and mean posterior at least 0.8.
4. For each tissue, run 05_pair_sites.py PAIRS.tsv SITES.tsv OUTPUT.tsv
   and Rscript 06_compare.R OUTPUT.tsv. Use one row per one-to-one pair
   in PAIRS with LYC_gene, YD_gene, body_group and eGene_group. Use
   both, neither or mixed for overlap of gene bodies with elements
   and for eGene status. Restrict eGene tests to pairs with finite
   gene-level statistics in both species. Mark ineligible groups as NA.
5. Group SITES rows by LYC_gene and YD_gene. Additional columns are
   species (LYC or YD), variant, afc_log2, in_element, both_elements,
   slope, ref, alt, YD_chr and YD_pos. Use 1/0 flags for conservation
   in the native genome and both genomes. Supply QC-passing cis sites,
   one-based positions mapped to the 24 primary YD chromosomes for LYC,
   and native YD positions for YD. Set both_elements to 0 for unmapped
   sites. Overlap percentages use distinct positions per species and
   give NA for an empty denominator. Use [p-1,p) for BED intersections.

## 4. Cross-species statistics

Each numbered script accepts INPUT_DIRECTORY and OUTPUT_DIRECTORY.
The first three retain the original statistical calculations and random
seeds. The fourth follows the final matched pval_beta analysis. Each
directory contains TSVs for liver and muscle. Target codes are polyactis,
YD, OM and SAAL, plus SO for liver expression only.

- 01_expression.R reads mean/LYC_CODE.one_to_one.mean_TPM_log2.tsv and
  variance/TISSUE/LYC_CODE.TISSUE.one_to_one.PEER.tsv. The archived
  calculation excludes pairs if either mean log2(TPM+1) exceeds 15,
  including for PEER-adjusted variance. It checks input inclusion flags.
- 02_effect_sizes.R reads liver/{all_one_to_one,both_egenes}, muscle,
  and conserved_liver/{all_one_to_one,both_egenes}. Use the file names
  and columns specified in read_comparison. The statistic is the per-gene
  mean of absolute finite log2 aFC values, weighted equally per variant.
- 03_lead_associations.py reads LYC_CODE.all_one_to_one.lead_neglog10p.tsv
  with LYC_TISSUE_logp and CODE_TISSUE_logp columns. Supply already
  transformed negative log10 lead nominal P values. Error bars use
  bootstrap SD over 10,000 resamples of orthologue pairs.
- 04_non_null_fraction.R reads LYC_CODE.TISSUE.pval_beta.union.txt
  with LYC_gene, target_gene, LYC_pval_beta and target_pval_beta.
  The qvalue smoother is fitted separately on each side of the matched
  finite pairs. Keep each species pair and tissue separate.

Use short input paths on Windows for long conserved-site filenames.
