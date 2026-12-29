# LycGTEx figures

Run from the repository root in a UTF-8 locale. Supply input tables and image assets locally under `data/`. Generated output goes to `fig/`. Repeating a run replaces outputs with the same names.

```sh
Rscript --vanilla figures/run.R --list
Rscript --vanilla figures/run.R F1 ED9 S10
Rscript --vanilla figures/run.R all
```

Each figure uses a separate R process. The runner stops at the first error. Use `PYTHON` to select the Python executable for ED9. Without it the runner uses `python3` on Unix or `python` on Windows. Set `FIGURES_ASSEMBLE_ONLY=1` for F and ED figures to reuse previously generated panel objects from the same release. Supplementary figures build their panels in memory on each run.

| Figure IDs | Panel code | Assembly code | Final output |
| --- | --- | --- | --- |
| F1–F6 | `panels/main/` | `assemble/F1.R` through `F6.R` | `fig/mainfig/` |
| ED1–ED10 | `panels/extended/` | `assemble/ED1.R` through `ED10.R` | `fig/extfig/` |
| S1–S10 | `panels/supplementary/` | `assemble/S1_6.R`, `assemble/S7_10.R` | `fig/supfig/` |

Panel names identify the source objects. For instance, `F6bcfg.R` builds four panels together. The assembly scripts determine final lettering and positions. Shared themes, labels, statistics and export functions are in `common/`. Panel objects are stored in `fig/figure_objects/`, intermediate images in `fig/panels/` and supplementary statistics in `fig/statistics/`.

## Requirements and inputs

[R packages](R_packages.txt) lists direct non-base dependencies across the scripts, including Bioconductor packages. Use an R build with Cairo, the system libraries required by the packages and Arial for the intended typography. ED9a requires Python 3, NumPy, pandas and Matplotlib.

[Input index](inputs.tsv) lists files or path prefixes and packages referenced directly by each script. Also check the corresponding common files and any sourced panels. Paths are repository-relative. Where names depend on tissue, phenotype or signal, the panel script constructs the remaining suffix. Some panels require precomputed summaries or licensed illustration assets. Those inputs are separate from this code.

| Input | Required structure |
| --- | --- |
| F1a, F6a, ED5h | Local illustration PNGs, fish photos and TAD image. F6a also reads a dated Newick tree and node ages. |
| F1h | `data/figures/variant_annotation/sneff_count.txt` with a header and three tab-separated columns for effect, count and percent. |
| F3c | `data/figures/cisQTL_finemap_overlap/credible_set_sizes.tsv` with QTL_Type, Tissue, Phenotype_ID, Signal_ID and Set_size. |
| F3h | `data/figures/tad/5.TADbootstarp_plot_sametad_all.txt` with a header and ten tab-separated columns. Column 5 contains TSS distances and column 8 contains eQTL status coded 0/1. |
| F4d, ED10a | Association tables with chr, rs, ps and p_wald. Locus panels also need matched GWAS and QTL tracks. |
| F6, S7–S10 | `data/mainfig/Fig6/` and `data/evolution/`. Put expression, aFC and lead_logp inputs in the respective `cross_species/<metric>/inputs/` folders under `data/evolution/`. Use repository-relative data_path entries in YD_source_paths.tsv. S10 also uses `data/evolution/pooled/results.tsv`. |
| ED9a, ED9b | `data/figures/ED9/mashR_direction.txt` with org1, org2, total, Same direction and Different direction. Provide `muscle_splenic.forplot.txt` with three headerless columns for pair ID, muscle effect and spleen effect. |

### Preparing selected inputs

```sh
python3 figures/prepare/summarize_credible_sets.py --root path/to/sets --output data/figures/cisQTL_finemap_overlap/credible_set_sizes.tsv
Rscript figures/prepare/export_mash_lfsr_binary_matrix.R path/to/lfsr.rds path/to/binary.tsv
Rscript figures/prepare/extract_mash_lfsr_for_extfig9.R path/to/lfsr.rds path/to/effects.tsv data/figures/ED9
```

The first helper expects already filtered 95% credible sets for all tissue and QTL groups. The ED9 helper expects a numeric LFSR matrix with unique gene–variant row names and eight tissue columns. The signed effect table needs a header, gene and variant in columns 1–2 and the matching tissue columns. Harmonize effect alleles across tissues before use. Verify the QTL class and pair filters against the intended analysis before replacing existing summaries. The ED9 runner generates the intermediate PNG before importing it into R.

### Study-specific summary values

Several source panels use previously calculated display statistics. Supply these in `data/figures/values.tsv` as a two-column tab-separated table with header `key` and `value`. Put one value per row and keep the order within each key. Each panel reads only the keys it needs. Use the same dataset for the panel and its display statistics.

| Key | Values in order |
| --- | --- |
| `n_8`, `genes` | Eight sample counts or expressed-gene counts in spleen, muscle, liver, brain, intestine, kidney, gill, skin order. |
| `n_12` | Counts in spleen, muscle, liver, brain, intestine, kidney, sequenced skin, gill, downloaded skin, olfactory epithelium, gonad, heart order. |
| `prop_eqtl_f`, `prop_sqtl_f`, `prop_3aqtl_f` | Eight fractions for sharing in one through eight tissues for each QTL class. |
| `pp_F4f`, `pp_ED7b`, `pp_ED10d` | One colocalization posterior probability per key. |
| `cor_F5g`, `cor_F5h`, `cor_F5i`, `cor_ED9c` through `cor_ED9h` | Correlation coefficient followed by the P value for each panel. Retain scientific notation as text to preserve very small values. |
