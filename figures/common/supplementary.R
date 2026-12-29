library(ggplot2)
library(cowplot)
library(data.table)
library(ragg)
ROOT <- "."
source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
SUP_OBJECT_DIR <- file.path(ROOT, "fig/figure_objects/supfig")
SUP_OUT_DIR <- file.path(ROOT, "fig/supfig")
SUP_STATS_DIR <- file.path(ROOT, "fig/statistics")
for (d in c(SUP_OBJECT_DIR, SUP_OUT_DIR, SUP_STATS_DIR)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
FONT_FAMILY <- "Arial"
TISSUE_ORDER <- c("Spleen","Muscle","Liver","Brain","Intestine","Kidney","Gill","Skin")
TISSUE_FILES <- c("spleen","muscle","liver","brain","intestine","kidney","gill","skin")
TISSUE_COLORS <- c(Spleen="#8D7451",Muscle="#7E227E",Liver="#374E5A",Brain="#45BA74",Intestine="#EA7E11",Kidney="#EF5142",Gill="#E2758C",Skin="#F29B80")
theme_sup <- function() theme_classic(base_family="Arial",base_size=6) + theme(axis.title=element_text(size=7),axis.text=element_text(colour="black"),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),legend.text=element_text(size=6),legend.title=element_blank(),plot.title=element_text(size=7),plot.margin=margin(3,3,3,3))
sup_wilcox <- function(x,y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  n1 <- as.double(length(x)); n2 <- as.double(length(y)); n <- n1+n2
  if (!n1 || !n2) return(list(n1=n1,n2=n2,log_p=NA_real_))
  r <- rank(c(x,y)); u <- sum(r[seq_along(x)])-n1*(n1+1)/2
  ties <- as.double(table(c(x,y)))
  variance <- n1*n2/12*((n+1)-sum(ties^3-ties)/(n*(n-1)))
  lp <- if (variance==0) 0 else min(0,log(2)+stats::pnorm(-abs((u-n1*n2/2)/sqrt(variance)),log.p=TRUE))
  list(n1=n1,n2=n2,log_p=lp)
}
sup_p_text <- function(lp) {
  vapply(lp,function(z) {
    if (is.na(z)) return("NA")
    if (z >= log(.001)) return(sprintf("%.3f",exp(z)))
    exponent <- floor(z/log(10)); mantissa <- exp(z-exponent*log(10))
    if (round(mantissa,1)>=10) { mantissa<-1; exponent<-exponent+1 }
    sprintf("%.1fe%d",mantissa,as.integer(exponent))
  },character(1))
}
sup_bh_log <- function(lp) {
  ans <- rep(NA_real_,length(lp)); ok <- which(!is.na(lp)); m <- length(ok)
  if (m) { o<-ok[order(lp[ok])]; ans[o]<-pmin(0,rev(cummin(rev(lp[o]+log(m/seq_len(m)))))) }
  ans
}
SUP_STATS <- list()
sup_record <- function(key, rows) { SUP_STATS[[key]] <<- rows }
sup_write_stats <- function() {
  if (!length(SUP_STATS)) return(invisible(NULL))
  z <- rbindlist(SUP_STATS,fill=TRUE); z[,p_text:=sup_p_text(log_p)]
  z[,log_p_BH:=sup_bh_log(log_p),by=figure]
  z[,p_BH_text:=sup_p_text(log_p_BH)]
  target <- file.path(SUP_STATS_DIR,"Supplementary_statistics.tsv")
  if (file.exists(target)) {
    old <- fread(target)
    old <- old[!figure %in% unique(z$figure)]
    z <- rbindlist(list(old,z),fill=TRUE)
  }
  setorder(z,figure)
  fwrite(z,target,sep="\t")
}
sup_source <- function(path, overrides=list(), stop_before=NULL) {
  e <- new.env(parent=globalenv())
  expr <- parse(path,encoding="UTF-8")
  for (ex in expr) {
    assignment <- is.call(ex) && is.symbol(ex[[1]]) && as.character(ex[[1]]) %in% c("<-","=") && is.symbol(ex[[2]])
    name <- if (assignment) as.character(ex[[2]]) else ""
    if (!is.null(stop_before) && name==stop_before) break
    if (name=="OBJECT_DIR") assign(name,SUP_OBJECT_DIR,envir=e)
    else if (name %in% names(overrides)) assign(name,overrides[[name]],envir=e)
    else eval(ex,envir=e)
  }
  e
}
sup_load <- function(file,object) {
  e<-new.env(); load(file.path(SUP_OBJECT_DIR,file),envir=e)
  if (!exists(object,envir=e,inherits=FALSE)) stop("Missing plot object: ",object)
  e[[object]]
}
sup_export <- function(plot,id,height) {
  base<-file.path(SUP_OUT_DIR,paste0("SupplementaryFig",id,"_NG"))
  ng_save(paste0(base,".pdf"),plot,width=18.3,height=height,units="cm",device=cairo_pdf,bg="white")
  ng_save(paste0(base,".png"),plot,width=18.3,height=height,units="cm",device=ragg::agg_png,dpi=600,bg="white")
  ng_save(paste0(base,".tiff"),plot,width=18.3,height=height,units="cm",device=ragg::agg_tiff,dpi=600,compression="lzw",bg="white")
  saveRDS(plot,file.path(SUP_OBJECT_DIR,paste0("SupplementaryFig",id,"_assembled.rds")))
}
sup_panel <- function(p,label) ggdraw() + draw_plot(p,x=.035,y=0,width=.965,height=.95) + draw_label(label,x=0,y=1,hjust=0,vjust=1,fontfamily="Arial",fontface="bold",size=9)
sup_bp_labels <- function(x) vapply(x,function(v) {
  if(is.na(v)) return(NA_character_)
  if(v==0) return("0")
  if(abs(v)>=1e6) return(paste0(scales::number(v/1e6,accuracy=.01,trim=TRUE),"M"))
  if(abs(v)>=1e3) return(paste0(scales::number(v/1e3,accuracy=1,trim=TRUE),"K"))
  scales::number(v,accuracy=1,trim=TRUE)
},character(1))
sup_tissue_legend <- function(position="top") get_legend(ggplot(data.frame(tissue=factor(TISSUE_ORDER,levels=TISSUE_ORDER),x=1,y=1),aes(x,y,colour=tissue))+geom_point()+scale_colour_manual(values=TISSUE_COLORS,drop=FALSE)+theme_sup()+theme(legend.position=position)+guides(colour=guide_legend(ncol=if(position=="right") 1 else 8)))
