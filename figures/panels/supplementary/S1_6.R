sup_features <- function() {
  base<-file.path(ROOT,"data/lycgtexplot/gene_features/GENE_data")
  dirs<-c("gene_length","gene_exon","gene_conservation_scores","GC_density")
  labels<-c("Gene length (kb)","log₂(Exon number)","Gene conservation score","GC density (%)")
  panels<-list()
  for (qt in c("Sqtl","3utr")) for (j in seq_along(dirs)) {
    dat<-rbindlist(lapply(seq_along(TISSUE_FILES),function(i) {
      rbindlist(lapply(c("express","unexpress"),function(g) {
        f<-file.path(base,dirs[j],qt,paste0(TISSUE_FILES[i],"_",g,".txt"))
        x<-fread(f,header=FALSE)[[2]]; x<-x[is.finite(x)&x>0]
        if (j==1) x<-x/1000
        if (j==2) x<-log2(x)
        data.table(tissue=TISSUE_ORDER[i],group=if(g=="express") "All" else "Unexpressed",value=x)
      }))
    }))
    dat[,tissue:=factor(tissue,levels=TISSUE_ORDER)]
    dat[,group:=factor(group,levels=c("All","Unexpressed"))]
    stats<-rbindlist(lapply(TISSUE_ORDER,function(t) {
      z<-dat[tissue==t]; s<-sup_wilcox(z[group=="All",value],z[group=="Unexpressed",value])
      data.table(figure="Sup1",qtl=qt,metric=dirs[j],tissue=t,n1=s$n1,n2=s$n2,log_p=s$log_p)
    }))
    sup_record(paste(qt,dirs[j]),stats)
    cap<-max(dat[,.(upper=min(max(value),quantile(value,.75)+1.5*IQR(value))),by=.(tissue,group)]$upper,.01)
    stats[,label:=paste0("P = ",sup_p_text(log_p))]
    stats[,annotation_y:=cap*1.46]
    stats[,bracket_y:=cap*1.1]
    stats[,tip_y:=cap*1.065]
    stats[,x:=match(as.character(tissue),TISSUE_ORDER)]
    dots<-data.table(tissue=factor(TISSUE_ORDER,levels=TISSUE_ORDER),value=-cap*.075)
    stats[,tissue:=factor(tissue,levels=TISSUE_ORDER)]
    p<-ggplot(dat,aes(tissue,value,fill=group))+geom_boxplot(width=.68,outlier.shape=NA,linewidth=.3)+
      geom_segment(data=stats,aes(x=x-.18,xend=x+.18,y=bracket_y,yend=bracket_y),inherit.aes=FALSE,linewidth=.25)+
      geom_segment(data=stats,aes(x=x-.18,xend=x-.18,y=bracket_y,yend=tip_y),inherit.aes=FALSE,linewidth=.25)+
      geom_segment(data=stats,aes(x=x+.18,xend=x+.18,y=bracket_y,yend=tip_y),inherit.aes=FALSE,linewidth=.25)+
      geom_text(data=stats,aes(tissue,annotation_y,label=label),inherit.aes=FALSE,angle=90,size=6/ggplot2::.pt,family="Arial")+
      geom_point(data=dots,aes(tissue,value,colour=tissue),inherit.aes=FALSE,size=1.5)+scale_colour_manual(values=TISSUE_COLORS)+
      scale_fill_manual(values=c(All="#EE3110",Unexpressed="#E4E41A"))+
      scale_y_continuous(expand=expansion(mult=c(0,0)))+
      coord_cartesian(ylim=c(0,cap*1.8),clip="off")+labs(x=NULL,y=labels[j],title=if(qt=="Sqtl") "Cis-sQTL" else "Cis-3'aQTL")+
      theme_sup()+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),legend.position="none",plot.margin=margin(3,3,12,3))
    panels[[length(panels)+1]]<-p
  }
  legend<-get_legend(panels[[1]]+theme(legend.position="top")+guides(colour="none"))
  order<-c(1,5,2,6,3,7,4,8)
  return(list(plots = panels[order], legend = legend))
}

sup_lead_tss <- function() {
  e <- sup_source(file.path(ROOT, "figures/panels/supplementary/lead_qtl.R"),
                  stop_before = "p_sup_pending_eqtl_maf")
  panels <- lapply(c("Cis-sQTL", "Cis-3'aQTL"), function(qtl) {
    e$build_tss_density(qtl) +
      scale_y_continuous(labels = function(x) scales::number(x * 1e5, accuracy = .01)) +
      scale_x_continuous(breaks = seq(-1e6, 1e6, by = 250000), labels = sup_bp_labels) +
      labs(y = expression(Frequency~(10^{-5})))
  })
  return(panels)
}

sup_chromatin <- function() {
  e<-sup_source(file.path(ROOT,"figures/panels/extended/ED4abcde.R"),stop_before="res_b")
  p<-e$build_tss_panel(suffix=e$mark_info$suffix[e$mark_info$old_panel=="e"],element_label=e$mark_info$mark[e$mark_info$old_panel=="e"],show_legend=TRUE)$plot
  u<-sup_source(file.path(ROOT,"figures/panels/extended/ED4fgh.R"),stop_before="p_extfig4f")
  rotate_counts<-function(x) {
    if(!is.call(x)) return(x)
    for(i in seq_along(x)[-1]) x[i]<-list(rotate_counts(x[[i]]))
    if(identical(x[[1]],as.name("list")) && "check_overlap" %in% names(x)) {
      x$angle<-90; x$hjust<--.1; x$vjust<-.5
    }
    if(identical(x[[1]],as.name("upset"))) x$height_ratio<-1.5
    if (identical(x, quote(expansion(mult = c(0, 0.08))))) {
      return(quote(expansion(mult = c(0, 0.38))))
    }
    if(identical(x[[1]],as.name("list")) && "Intersection size" %in% names(x)) names(x)[names(x)=="Intersection size"]<-"Intersection\nsize"
    if(is.call(x[[1]]) && identical(x[[1]][[1]],as.name("::")) && identical(x[[1]][[3]],as.name("breaks_pretty"))) x$n<-if(identical(x$n,3)) 1 else 2
    if(is.call(x[[1]]) && identical(x[[1]][[1]],as.name("::")) && identical(x[[1]][[3]],as.name("label_number"))) {x$scale<-.001; x$suffix<-"k"; x$accuracy<-.1}
    x
  }
  body(u$build_upset)<-rotate_counts(body(u$build_upset))
  u$FS_TISSUE<-6
  title_upset<-function(file,title) plot_grid(ggdraw()+draw_label(title,fontfamily="Arial",size=7),u$build_upset(file,""),ncol=1,rel_heights=c(.08,1))
  u$p_sup_extfig4_heterochromatin<-title_upset(u$H_FILE,"Heterochromatin")
  u$p_sup_extfig4_weak_promoter<-title_upset(u$I_FILE,"Weak promoter")
  p<-p+scale_x_continuous(breaks=c(-200,0,200),labels=function(x) sup_bp_labels(x*1000))+labs(x="Distance to TSS (bp)")
  return(list(p + theme(legend.position = "none"),
                              u$p_sup_extfig4_heterochromatin, u$p_sup_extfig4_weak_promoter))
}

generate_sup1 <- function() {
  features <- sup_features()
  lead <- sup_lead_tss()
  chromatin <- sup_chromatin()
  lead <- lapply(lead, function(p) {
    p + scale_x_continuous(breaks = seq(-1e6, 1e6, 5e5), labels = sup_bp_labels,
                           expand = expansion(mult = .07))
  })
  plots <- c(features$plots, lead, chromatin[c(2, 1, 3)])
  assemble_1(plots, features)
}

generate_sup2 <- function() {
  statsfun<-function(data,yvar,comparisons) {
    rows<-rbindlist(lapply(comparisons,function(comp) {
      s<-sup_wilcox(data[[yvar]][data$level==comp[1]],data[[yvar]][data$level==comp[2]])
      data.table(figure="Sup2",metric=yvar,rank=unique(data$rank),group1=comp[1],group2=comp[2],n1=s$n1,n2=s$n2,log_p=s$log_p)
    }))
    sup_record(paste0(yvar,"_",unique(data$rank)),rows)
    sup_p_text(rows$log_p)
  }
  e<-sup_source(file.path(ROOT,"figures/panels/supplementary/ranks.R"),list(calc_pvals_mpfr_rank=statsfun,read_rank_metric_data=function(qtl_label) sup_read_rank(qtl_label,c("splenic","muscle","liver","brain","intestine","kidney","gill","skin"))))
  panels<-list()
  for (r in 2:6) for (metric in c("aFC","TSS")) {
    nm<-paste0("p_sup_pending_rank",r,"_",metric,"_QTLcomparison")
    p<-e[[nm]]+theme(axis.text.x=element_text(angle=45,hjust=1))
    ymax<-max(p$data[[if(metric=="aFC") "abs_log2_aFC" else "abs_TSS"]],na.rm=TRUE)
    p<-sup_reposition_brackets(p,ymax)
    p<-p+scale_x_discrete(labels=c("Cis-eQTL","Cis-sQTL","Cis-3'aQTL"))
    if(metric=="TSS") p<-p+scale_y_continuous(labels=sup_bp_labels)+labs(y="|Distance to TSS| (bp)")
    panels[[length(panels)+1]]<-p
  }
  panels<-panels[c(1,3,5,7,9,2,4,6,8,10)]
  assemble_2(panels)
}

generate_sup3 <- function() {
  path<-file.path(ROOT,"figures/panels/extended/ED6f.R")
  e<-sup_source(path,stop_before="df")
  expr<-parse(path,encoding="UTF-8")
  start<-which(vapply(expr,function(x) is.call(x)&&identical(x[[1]],as.name("<-"))&&identical(x[[2]],as.name("df")),logical(1)))[1]
  manifest<-data.table(
    code=c("cise_m_transs","cise_m_trans3a","ciss_m_transe","ciss_m_trans","ciss_m_trans3a","cis3a_m_transe","cis3a_m_transs","cis3a_m_tran3a"),
    label=c("Cis-eQTL → trans-sQTL","Cis-eQTL → trans-3'aQTL","Cis-sQTL → trans-eQTL","Cis-sQTL → trans-sQTL","Cis-sQTL → trans-3'aQTL","Cis-3'aQTL → trans-eQTL","Cis-3'aQTL → trans-sQTL","Cis-3'aQTL → trans-3'aQTL"))
  panels<-list()
  for(i in seq_len(nrow(manifest))) {
    e$INPUT_FILE<-file.path(e$DATA_DIR,paste0(manifest$code[i],"_annotated_cis_trans_gene.txt"))
    if(!file.exists(e$INPUT_FILE)) stop("Missing Circos input: ",e$INPUT_FILE)
    if (file.info(e$INPUT_FILE)$size==0 || !length(readLines(e$INPUT_FILE,warn=FALSE)[nzchar(trimws(readLines(e$INPUT_FILE,warn=FALSE)))])) {
      manifest$input[i]<-e$INPUT_FILE; manifest$n_total[i]<-0; manifest$n_shown[i]<-0
      next
    }
    for(ex in expr[start:length(expr)]) {
      if(is.call(ex)&&identical(ex[[1]],as.name("<-"))&&identical(ex[[2]],as.name("TMP_PNG"))) {
        e$TMP_PNG<-file.path(SUP_OBJECT_DIR,paste0(manifest$code[i],".png"))
      } else if(is.call(ex)&&identical(ex[[1]],as.name("save"))) {
        saveRDS(e$p_extfig6f,file.path(SUP_OBJECT_DIR,paste0(manifest$code[i],".rds")))
      } else eval(ex,e)
    }
    panels[[i]]<-plot_grid(ggdraw()+draw_label(manifest$label[i],fontfamily="Arial",size=7),e$p_extfig6f,ncol=1,rel_heights=c(.08,1))
    manifest$input[i]<-e$INPUT_FILE; manifest$n_total[i]<-nrow(e$df); manifest$n_shown[i]<-nrow(e$df_links)
  }
  fwrite(manifest,file.path(SUP_STATS_DIR,"Sup3_Circos_manifest.tsv"),sep="\t")
  panels<-Filter(Negate(is.null),panels)
  assemble_3(panels)
}

sup_reposition_brackets <- function(p,ymax) {
  old<-p$layers[[3]]$stat_params
  text<-sub("^P\\s*=\\s*","",old$annotations)
  p$layers<-p$layers[-3]
  d<-data.frame(x=c(1,2,1),xend=c(2,3,3),y=ymax*(1+c(.18,.40,.62)),label=text)
  p+geom_segment(data=d,aes(x=x,xend=xend,y=y,yend=y),inherit.aes=FALSE,linewidth=.25)+
    geom_text(data=d,aes(x=(x+xend)/2,y=y+ymax*.055,label=label),inherit.aes=FALSE,family="Arial",size=6/ggplot2::.pt,vjust=0)
}

generate_tissue_rank <- function(qtl,id) {
  e<-sup_source(file.path(ROOT,"figures/panels/supplementary/ranks.R"),stop_before="dat_eqtl")
  tissues<-c("liver","splenic","muscle")
  e$TISSUES_FILE<-tissues
  dat<-sup_read_rank(qtl,tissues)
  metrics<-c("maf","abs_TSS","h2","abs_log2_aFC")
  labels<-c("MAF","|Distance to TSS| (bp)","Variance explained","|aFC (log₂)|")
  palettes<-list(e$maf_colors_rank,e$tss_colors_rank,e$h2_colors_rank,e$afc_colors_rank)
  panels<-list()
  for(j in seq_along(metrics)) for(t in tissues) {
    metric<-metrics[j]
    z<-copy(dat[tissue==t & rank>=1 & rank<=6])
    z<-z[is.finite(get(metric))]
    if(metric=="abs_log2_aFC") z<-as.data.table(e$filter_outliers_metric(z,metric))
    z[,rank_label:=factor(rank,levels=1:6)]
    later_tss <- metric == "abs_TSS" && qtl %in% c("Cis-sQTL", "Cis-3'aQTL")
    fit_data <- z[rank >= if (later_tss) 2 else 1]
    fit <- lm(reformulate("rank", response = metric), data = fit_data)
    slope <- summary(fit)$coefficients["rank", ]
    rows <- data.table(
      figure = paste0("Sup", id), qtl = qtl, metric = metric, tissue = t,
      test = "Linear regression", ranks = if (later_tss) "2-6" else "1-6",
      n = nobs(fit), slope = unname(slope["Estimate"]),
      log_p = log(2) + stats::pt(-abs(slope["t value"]), df.residual(fit), log.p = TRUE)
    )
    if (later_tss) {
      test <- sup_wilcox(z[rank == 1, get(metric)], z[rank >= 2, get(metric)])
      rows <- rbindlist(list(rows, data.table(
        figure = paste0("Sup", id), qtl = qtl, metric = metric, tissue = t,
        test = "Wilcoxon rank-sum", group1 = "1", group2 = "2-6",
        n1 = test$n1, n2 = test$n2, log_p = test$log_p
      )), fill = TRUE)
    }
    ymax<-max(z[[metric]],.01,na.rm=TRUE)
    if(metric=="h2") ymax<-max(as.numeric(quantile(z[[metric]],.99)),.01)
    p<-ggplot(z,aes(rank_label,.data[[metric]],fill=rank_label))+
      geom_violin(trim=FALSE,colour=NA,alpha=.7)+geom_boxplot(width=.18,outlier.shape=NA,fill="white",linewidth=.25)+
      scale_fill_manual(values=palettes[[j]],drop=FALSE)+labs(x="Independent-locus rank",y=labels[j],title=paste(qtl,c(liver="Liver",splenic="Spleen",muscle="Muscle")[[t]]))+
      theme_sup()+theme(legend.position="none")
    if(metric=="h2") p<-p+coord_cartesian(ylim=c(0,ymax*1.27))
    if(metric=="abs_TSS") p<-p+scale_y_continuous(labels=sup_bp_labels)
    span <- data.frame(rank = range(fit_data$rank))
    span$fitted <- predict(fit, newdata = span)
    panels[[length(panels) + 1L]] <- list(plot = p, stats = rows, span = span, ymax = ymax)
  }

  results <- rbindlist(lapply(panels, `[[`, "stats"), fill = TRUE)
  results[, log_p_BH := sup_bh_log(log_p)]
  sup_record(paste0("rank_", id), results)
  plots <- lapply(panels, function(panel) {
    first <- panel$stats[1L]
    rows <- results[metric == first$metric & tissue == first$tissue]
    shown <- rows[!is.na(log_p_BH) & log_p_BH < log(.05)]
    p <- panel$plot
    if ("Linear regression" %in% shown$test) {
      p <- p + geom_line(data = panel$span, aes(rank, fitted),
                         inherit.aes = FALSE, colour = "#B22222", linewidth = .45)
    }
    if (nrow(shown)) {
      shown[, label := ifelse(
        test == "Linear regression",
        paste0(ifelse(slope > 0, "Increasing", "Decreasing"),
               ifelse(ranks == "2-6", " (2-6)", ""), ": ", sup_p_text(log_p_BH)),
        paste0("Rank 1 vs 2-6: ", sup_p_text(log_p_BH))
      )]
      caption <- paste(shown$label, collapse = "\n")
      p <- p + annotate("text", x = 3.5, y = panel$ymax * 1.1, label = caption,
                        size = 6 / ggplot2::.pt, family = "Arial", vjust = 0)
    }
    p
  })
  assemble_rank(plots, id)
}
generate_sup4 <- function() generate_tissue_rank("Cis-eQTL",4)
generate_sup5 <- function() generate_tissue_rank("Cis-sQTL",5)
generate_sup6 <- function() generate_tissue_rank("Cis-3'aQTL",6)

sup_read_rank <- function(qtl,tissues) {
  prefix<-c("Cis-eQTL"="PCGsAndLncRNAalleqtl","Cis-sQTL"="leafcutterSqtl","Cis-3'aQTL"="3utr")[[qtl]]
  rbindlist(lapply(tissues,function(t) {
    x<-fread(file.path(ROOT,"data/lycgtexplot/independent_qtl/re",paste0(prefix,".",t,".log2aFC.txt.gz")))
    x<-x[rank>=1 & rank<=6]
    h<-fread(file.path(ROOT,"data/lycgtexplot/13.indh2/h2",prefix,t,"ind.snp.dosage_h2.txt"))
    keys<-c("phenotype_id","variant_id","rank")
    if("group_id" %in% names(x) && "group_id" %in% names(h)) keys<-c(keys,"group_id")
    h<-unique(h[is.na(h2)|h2<=1,c(keys,"h2"),with=FALSE])
    if(anyDuplicated(h,by=keys)) stop("Conflicting h2 values for rank-specific key: ",prefix,"/",t)
    x<-merge(x,h,by=keys,all.x=TRUE,sort=FALSE)
    x[,`:=`(maf=pmin(af,1-af),abs_log2_aFC=abs(log2_aFC),TSS=start_distance,abs_TSS=abs(start_distance),level=factor(rank,levels=1:6),tissue=t,tissue_label=c(splenic="Spleen",muscle="Muscle",liver="Liver",brain="Brain",intestine="Intestine",kidney="Kidney",gill="Gill",skin="Skin")[[t]],qtl=factor(qtl,levels=c("Cis-eQTL","Cis-sQTL","Cis-3'aQTL")))]
    x
  }),fill=TRUE)
}
