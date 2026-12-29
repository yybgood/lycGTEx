# Regulatory analyses

These are independent reconstructions based on the study methods and figure
input formats. Examples below assume this folder as the working directory.
Input coordinates must refer to a common assembly. Keep raw data and sample
identifiers outside the repository.

## Transfer and region enrichment

Use repeat-masked FASTA for croaker and one source genome at a time (zebrafish
GRCz11 or the assembly used for the human CTCF peaks). Use LASTZ and the UCSC
chain/net utilities. The LASTZ scores follow the methods. The chain gap model
is set to medium because the original cost file was unavailable.

```bash
bash projection/01_align.sh lyc.masked.fa source.masked.fa work/aln
python3 projection/02_transfer.py work/aln/aligned.maf peaks.bed > work/lyc.bed
python3 01_region_enrichment.py work/aln/lyc.sizes work/lyc.bed sites.tsv work/nominal_PCGsAndLncRNAalleqtl active_enhancer brain
```

The projection uses 0-based half-open BED intervals and keeps aligned bases
only. It splits at gaps, accounts for reverse strands and permits multiple hits.
Provide a region set for each annotation and tissue. In-species intervals can
go directly to the enrichment script. Annotation combinations used to define
chromatin states must be supplied separately.

`sites.tsv` has no header and one row per tested site with chromosome, 1-based
position and a 0/1 significance flag. In each tissue and modality, collapse
duplicate sites before counting. Each site counts once per interval set.
Draw 0 contains the real regions. Each of 100 background sets samples an
eligible chromosome uniformly and a valid start uniformly for every original
length, excluding overlaps with any real region. The output matches Fig. 3b,
including the ratio of observed to simulated odds in the `od` column. A zero
cell stops the calculation. No pseudocount is added.

## Co-regulation

```bash
python3 02_coregulation.py manifest.tsv work/clumps --kb "$CLUMP_WINDOW_KB"
```

The TSV manifest has columns `tissue`, `bfile` and `pairs`. Supply the PLINK 1.9
genotype prefix and significant cis pairs for each tissue. Use the columns
`phenotype_id`, `variant_id` and `pval_nominal`, with phenotype IDs at gene
level. Each site uses the lowest nominal P value for ordering and retains all
target genes. The LD threshold is 0.5. Supply the clumping window explicitly
as it was unspecified in the methods. The output `coregulated.tsv` lists unique
gene counts per locus, one column per tissue as in Fig. 3e. Rows across
tissues do not imply matched loci.

## Muscle TADs

```bash
bash tad/01_call_domains.sh indexed.fa read1.fq.gz read2.fq.gz "$CORRECTION" work/hic
Rscript 03_tad_enrichment.R work/hic/muscle_domains.bed pairs.tsv work/tad
```

Start with paired FASTQs in matching read order, a BWA-indexed reference,
SAMtools and HiCExplorer 3.7.3. Supply the hicFindTADs multiple-testing choice
through `CORRECTION`. Mate-wise BWA MEM mapping, primary alignments and ICE
correction are implementation choices. Review the matrix QC before using
the called domains. A precomputed, non-overlapping domain BED also works.

The R script takes all tested pairs in a TSV containing `gene`, `chr`, `pos`,
`tss` and `status` (1 for eQTL, 0 for control). Position and TSS are 1-based.
Use one TSS per gene. Signed distance is position minus TSS. Within ±1 Mb
and each 200-kb bin, match controls by gene, retaining cases with at least one
eligible control. Sampling a binary same-domain indicator from the empirical
control frequency is equivalent to drawing one matched control with replacement.
The test uses one matched draw, with 1,000 bootstrap replicates for percentile
intervals. The headered Fig. 3h input contains same-domain pairs only.
`tad_enrichment.tsv` reports conditional probabilities using the full set.
The figure's distance distribution and the conditional analysis have different
denominators.
