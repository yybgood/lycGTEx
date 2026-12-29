# lycGTEx

<p align="center">
  <img src="assets/fig1a.png" width="760" alt="LycGTEx Fig. 1a. Large yellow croaker showing the sampled tissues and RNA-seq library counts.">
</p>

LycGTEx is a multi-tissue regulatory variant atlas for large yellow croaker (*Larimichthys crocea*).

We generated 1,605 RNA-seq libraries from seven tissues across three cohorts (3.69 Tb) and incorporated 127 public RNA-seq datasets. Transcriptome clustering covered 12 tissues. We mapped molecular QTLs in eight tissues with more than 40 samples each: liver, spleen, muscle, intestine, kidney, brain, gill and skin. Cis-regulatory variants were associated with expression, splicing or alternative polyadenylation of 17,947 protein-coding genes.

We analyzed 215 economically important traits, including 38 morphological traits, 25 slaughter traits, four disease-resistance traits, 143 muscle fatty acid traits and five feed-efficiency traits under fishmeal-free diets. Colocalization prioritized candidate genes for 768 of 1,170 GWAS associations (65.64%). Each distinct lead variant and GWAS P-value combination was counted once across methods.

## Code

- [Analysis workflow](analysis/README.md) covers sequence processing, xQTL discovery, regulatory and trait analyses, tissue sharing and comparative genomics.
- [Figure guide](figures/README.md) covers six main figures, ten Extended Data figures and ten supplementary figures. [Panel scripts](figures/panels) and [assembly scripts](figures/assemble) are separate.
- [Figure inputs](figures/inputs.tsv) lists local paths and dependencies by script.

The repository includes the analysis code and Fig. 1a. For the Fig. 1a panel, copy [the illustration](assets/fig1a.png) to `data/assets/Fig1a/anew_91_414.png`. Supply sequencing data, sample maps, reference files, summary tables and other image assets locally. Several steps were reconstructed from the study methods where original scripts were incomplete. The workflow has not been rerun end to end. Use the module notes to check inputs and assumptions.

Run the small analysis checks from the repository root with `Rscript --vanilla tests/check.R`.
