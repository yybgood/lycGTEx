# Variant consequences

Reconstructed from Supplementary Methods, the TORUS converter and Fig. 1h.
Use SnpEff 4.3, Java, Bash, gzip and Python 3. Run once for each input call set.

```bash
export SNPEFF_JAR=tools/snpEff/snpEff.jar
bash analysis/09_annotation/snpeff/01_annotate.sh reference.fa refined.gff3 sorted.vcf.gz tools/snpEff/snpEff.config work/effects
```

Supply uncompressed FASTA and GFF3 on the same assembly with matching sequence IDs.
The build has no separate CDS or protein FASTA for validation. Inspect the database
build report before interpreting results. The VCF must be coordinate sorted with one
record per position. Use separate output folders for the atlas-wide set and the
variants tested for QTLs. Keep genotype-bearing VCFs local.

* `lyc.snpeff.INFO.txt` contains chromosome, position, REF, ALT and all distinct
  consequences per site joined with `&`, without a header. Use it as the TORUS
  converter input. Its site keys are chromosome and position.
* `sneff_count.txt` counts individual effect terms across ANN records, including
  repeated consequences in different transcripts. Fig. 1h reads this table under
  `data/figures/variant_annotation/`.

The original transcript aggregation rule was unavailable. These two counting
rules are explicit reconstruction choices. Check totals against the archived
summary before comparing versions. For an existing ANN VCF, run only
`python3 analysis/09_annotation/snpeff/02_effects.py annotated.vcf.gz work/effects`.

Convert the QTL call set with
`python3 analysis/09_annotation/snpeff/03_torus_matrix.py work/effects/lyc.snpeff.INFO.txt work/torus`.
Each numbered gzip table contains SNP and binding_d for one consequence.
Use `mapping.txt` to identify terms. Pass one table at a time as the fourth
argument of `analysis/09_annotation/03_torus.sh`.
