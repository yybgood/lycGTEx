# Manifest: tissue, marked (one permutation file per tissue), output directory for one modality.
a <- commandArgs(TRUE)
m <- read.delim(a[1])
stopifnot(!anyDuplicated(m$tissue))
dir.create(a[2],recursive=TRUE,showWarnings=FALSE)
records <- lapply(m$marked,function(path) {
  x <- read.delim(path)
  gene <- if ("group_id" %in% names(x)) x$group_id else x$phenotype_id
  list(all=unique(gene),hit=unique(gene[x$significant]))
})
write_counts <- function(key,name) {
  sets <- lapply(records,"[[",key)
  genes <- sort(unique(unlist(sets)))
  out <- data.frame(gene=genes)
  for (i in seq_along(sets)) out[[m$tissue[i]]] <- as.integer(genes %in% sets[[i]])
  write.table(out,file.path(a[2],name),sep="\t",quote=FALSE,row.names=FALSE)
}
write_counts("all","exp.upset.txt")
write_counts("hit","qtl.eGene.upset.txt")
