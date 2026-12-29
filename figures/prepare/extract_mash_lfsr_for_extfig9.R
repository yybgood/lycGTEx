#!/usr/bin/env Rscript
# Usage: Rscript extract_mash_lfsr_for_extfig9.R lfsr_m.s.RDS effects.tsv output_dir
# effects.tsv: header required; gene, SNP, then eight signed tissue effects.
# Direction is taken from this supplied matrix, not from mash posterior means.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Usage: extract_mash_lfsr_for_extfig9.R lfsr_m.s.RDS effects.tsv output_dir")
threshold <- 0.05
out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
canonical <- function(x) {
  x <- tolower(trimws(x))
  x[x == "spleen"] <- "splenic"
  x
}
tissues <- c("liver","muscle","splenic","intestine","kidney","brain","skin","gill")
lfsr <- readRDS(args[1])
if (!is.matrix(lfsr) || !is.numeric(lfsr)) stop("RDS must contain the get_lfsr(m.s) numeric matrix.")
ids <- rownames(lfsr)
if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
  stop("LFSR requires unique, nonempty gene-SNP row names; do not infer row alignment.")
if (is.null(colnames(lfsr))) stop("LFSR tissue column names are missing.")
colnames(lfsr) <- canonical(colnames(lfsr))
if (anyDuplicated(colnames(lfsr)) || !setequal(colnames(lfsr),tissues))
  stop("Expected eight tissue columns in LFSR: ",paste(tissues,collapse=", "))
lfsr <- lfsr[,tissues,drop=FALSE]
if (any(!is.na(lfsr) & (!is.finite(lfsr) | lfsr<0 | lfsr>1))) stop("Invalid LFSR values.")
tab <- fread(args[2],header=TRUE)
if (ncol(tab) != 10L) stop("Expected gene, SNP, and eight tissue columns with a header.")
setnames(tab,1:2,c("gene","snp"))
setnames(tab,3:10,canonical(names(tab)[3:10]))
if (anyDuplicated(names(tab)) || !setequal(names(tab)[3:10],tissues))
  stop("Effect matrix tissue names do not match LFSR columns.")
if (anyNA(tab$gene) || anyNA(tab$snp)) stop("Missing gene/SNP IDs.")
matrix_ids <- paste(tab$gene,tab$snp,sep="_")
if (anyDuplicated(matrix_ids)) stop("Duplicate gene-SNP pairs in effect matrix.")
if (!all(vapply(tab[,..tissues],is.numeric,logical(1))))
  stop("Tissue effects must be numeric signed values, not absolute values or P values.")
sig <- !is.na(lfsr) & lfsr<threshold
keep <- rowSums(sig)>0L
selected_ids <- ids[keep]
idx <- match(selected_ids,matrix_ids)
if (anyNA(idx)) {
  fwrite(data.table(pair_id=selected_ids[is.na(idx)]),file.path(out,"unmatched_ids.tsv"),sep="\t")
  stop("Some significant LFSR IDs are absent from the matrix. Check ID formatting; see unmatched_ids.tsv.")
}
selected <- tab[idx,c("gene","snp",tissues),with=FALSE]
effects <- as.matrix(selected[,..tissues])
sig <- sig[keep,,drop=FALSE]
fwrite(data.table(pair_id=selected_ids),file.path(out,"ids_any_tissue_lfsr_lt_0.05.txt"),
       col.names=FALSE,sep="\t")
fwrite(selected,file.path(out,"effects_any_tissue_lfsr_lt_0.05.tsv"),sep="\t",na="NA")
fwrite(cbind(data.table(pair_id=selected_ids),as.data.table(lfsr[keep,,drop=FALSE])),
       file.path(out,"lfsr_selected.tsv"),sep="\t",na="NA")
for (t in tissues) fwrite(data.table(pair_id=selected_ids[sig[,t]]),
  file.path(out,paste0(t,".ids_lfsr_lt_0.05.txt")),sep="\t",col.names=FALSE)
pairs <- combn(tissues,2,simplify=FALSE)
audit <- rbindlist(lapply(pairs,function(pair) {
  a <- pair[1]; b <- pair[2]
  shared <- sig[,a] & sig[,b]
  finite <- is.finite(effects[,a]) & is.finite(effects[,b])
  nonzero <- effects[,a]!=0 & effects[,b]!=0
  valid <- shared & finite & !is.na(nonzero) & nonzero
  same <- sum(sign(effects[valid,a])==sign(effects[valid,b]))
  different <- sum(valid)-same
  # Export the exact points counted for the muscle-spleen bar in panel a.
  if (setequal(pair,c("muscle","splenic"))) {
    fwrite(data.table(gene=selected_ids[valid],muscle=effects[valid,"muscle"],
                      splenic=effects[valid,"splenic"]),
           file.path(out,"muscle_splenic.forplot.txt"),col.names=FALSE,sep="\t")
  }
  data.table(org1=a,org2=b,total=sum(valid),
    `Same direction`=same,`Different direction`=different,
    both_lfsr_significant=sum(shared),excluded_nonfinite=sum(shared & !finite),
    excluded_zero=sum(shared & finite & !is.na(nonzero) & !nonzero))
}))
fwrite(audit[,1:5],file.path(out,"mashR_direction.txt"),sep="\t")
fwrite(audit,file.path(out,"pairwise_filter_audit.tsv"),sep="\t")
writeLines(c("Threshold: LFSR < 0.05 (strict).",
  "Full extracted matrix: significant in at least one tissue; all eight original effect columns retained.",
  "Pairwise counts: significant in BOTH tissues; finite nonzero signed effects required in both.",
  "Unit: gene-SNP pair, not unique gene or independent signal.",
  "Direction: supplied effect matrix; require the same effect allele across tissues.",
  "Zero effects have undefined direction and are excluded, with counts in the audit table.",
  "Input must be the cis-eQTL analysis to label the output cis-eQTL."),file.path(out,"README.txt"))
message("Selected ",length(selected_ids)," gene-SNP pairs; wrote ",nrow(audit)," tissue pairs to ",out)
