sup_merge_cross <- function(id) {
  old_device <- cowplot::set_null_device("agg")
  on.exit(cowplot::set_null_device(old_device))
  if(id==8) {
    source(file.path(ROOT,"figures/panels/supplementary/S8ab.R"),local=TRUE,encoding="UTF-8")
    source(file.path(ROOT,"figures/common/Fig6_common.R"),local=TRUE,encoding="UTF-8")
    pi_data <- sup_pi1(tissue_colors)
    first <- sup8_first_row(pi_data$summary)
    panels <- c(first$plots,pi_data$plots)
    stopifnot(length(panels)==7)
    tagged <- Map(sup_panel,panels,letters[1:7])
    full <- plot_grid(first$legend,plot_grid(plotlist=tagged[1:2],nrow=1),
      sup_cross_legend(8,tissue_colors),plot_grid(plotlist=tagged[3:5],ncol=3),
      plot_grid(NULL,tagged[[6]],tagged[[7]],NULL,nrow=1,rel_widths=c(.5,1,1,.5)),
      ncol=1,rel_heights=c(.65,5.6,.55,4.6,4.6))
    return(sup_export(full,8,16))
  }
  obj <- if(id==10) sup_regional() else sup_cross(id)
  panels <- obj$plots
  stopifnot(length(panels)==switch(as.character(id),"7"=8,"9"=6,"10"=12))
  z <- as.data.table(obj$stats)
  z[,panel:=letters[match(figure,names(panels))]]
  stopifnot(!anyNA(z$panel))
  z[,log_p:=log10_p*log(10)]
  z[,log_p_BH:=sup_bh_log(log_p)]
  z[,c("p_text","p_BH_text"):=list(sup_p_text(log_p),sup_p_text(log_p_BH))]
  fwrite(z,file.path(SUP_STATS_DIR,paste0("Sup",id,"_Pearson.tsv")),sep="\t")
  tagged <- Map(sup_panel,panels,letters[seq_along(panels)])

  height <- switch(as.character(id),"7"=21,"9"=11.5,"10"=19)
  body <- plot_grid(plotlist=tagged,ncol=if(id==10)3 else 2)
  if(id==9) body <- plot_grid(plotlist=tagged,ncol=3,rel_widths=c(1.15,1.8,1.8))
  full <- plot_grid(obj$legend,body,ncol=1,rel_heights=c(.65,height-.65))
  sup_export(full,id,height)
}
generate_sup7 <- function() sup_merge_cross(7)
generate_sup8 <- function() sup_merge_cross(8)
generate_sup9 <- function() sup_merge_cross(9)
generate_sup10 <- function() sup_merge_cross(10)
