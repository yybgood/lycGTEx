sup8_first_row <- function(tab){
 species <- c(polyactis="Larimichthys polyactis",YD="Nibea albiflora",OM="Oncorhynchus mykiss",SAAL="Salmo salar")
 z <- data.frame(tissue=tab$tissue,species=unname(species[tab$target_code]),
   pairs=tab$ortholog_pairs,LYC_eGenes=tab$LYC_eGenes,
   n_LYC=tab$lyc_p_available,marginal_LYC=tab$lyc_pi1,
   pairs_file=tab$source)
 stopifnot(nrow(z)==7,!anyNA(z),all(z$LYC_eGenes<=z$pairs))
 path <- file.path(ROOT, "data", "evolution","egene","by_comparison",
                   "LYC_polyactis.muscle.pval_beta.union.txt")
 x <- fread(path,select=c("LYC_gene","target_gene","LYC_is_eGene"),na.strings=c("NA",""))
 x <- x[!is.na(LYC_gene) & !is.na(target_gene)]
 stopifnot(!anyDuplicated(x$LYC_gene),!anyDuplicated(x$target_gene),all(x$LYC_is_eGene %in% 0:1))
 z <- rbind(z,data.frame(tissue="muscle",species=species[[1]],pairs=nrow(x),
   LYC_eGenes=sum(x$LYC_is_eGene),n_LYC=NA_integer_,marginal_LYC=NA_real_,pairs_file=path))
 z <- z[order(z$tissue,match(z$species,species)),]
 z$panel <- ifelse(z$tissue=="liver","a","b")
 fwrite(z,file.path(SUP_STATS_DIR,"Sup8_ab.tsv"),sep="\t",na="")
draw <- function(t){
 d <- subset(z,tissue==t)
 i <- seq_len(nrow(d))
 stopifnot(length(i)==4,identical(d$species,unname(species)))
 boundary <- length(i)-1.5
 b <- data.frame(x=c(i-.155,i+.155),n=c(d$pairs,d$LYC_eGenes),k=factor(rep(1:2,each=length(i))))
 b$label <- scales::comma(b$n,accuracy=1)
 l <- data.frame(i=i,v=d$marginal_LYC,k="LYC")
 l <- l[is.finite(l$v),]
 stopifnot(identical(l$i,if(t=="liver") 1:4 else 2:4))
 keys <- expression(pi[1]~"in"~italic("L. crocea"))
 ggplot()+guides(fill=guide_legend(order=1),colour=guide_legend(order=2),shape=guide_legend(order=2))+
 annotate("rect",xmin=-Inf,xmax=boundary,ymin=-Inf,ymax=Inf,fill="#F6D8B7")+
 annotate("rect",xmin=boundary,xmax=Inf,ymin=-Inf,ymax=Inf,fill="#F1F5F7")+
 geom_vline(xintercept=boundary,colour="#D5DCDD",linewidth=.25)+
 annotate("text",x=c((.5+boundary)/2,boundary+1),y=21650,label=c("Sciaenidae","Salmonidae"),colour="#4C585F",size=2.1)+
 geom_col(data=b,aes(x,n,fill=k),width=.275)+
 geom_text(data=b,aes(x,n,label=label),vjust=-.28,size=1.87,family="Arial",colour="#18242C")+
 geom_line(data=l,aes(i,v*20000,colour=k),linewidth=.45)+geom_point(data=l,aes(i,v*20000,colour=k,shape=k),size=1.6)+
 scale_fill_manual(values=c("#CDD6DF","#50799C"),labels=expression("1:1 ortholog pairs",italic("L. crocea")~"eGenes"),drop=FALSE)+
 scale_colour_manual(values=c("#20244D"),labels=keys)+scale_shape_manual(values=16,labels=keys)+
 scale_x_continuous(breaks=i,labels=sub("^(.).* ","\\1. ",d$species),limits=c(.47,length(i)+.53),expand=c(0,0))+
 scale_y_continuous("Gene count",limits=c(0,22600),breaks=seq(0,20000,5000),expand=c(0,0),labels=scales::comma,sec.axis=sec_axis(~./20000,breaks=seq(0,1,.25),name=expression(pi[1])))+
 labs(title=tools::toTitleCase(t),x=NULL,fill=NULL,colour=NULL,shape=NULL)+
 theme_classic(base_size=7,base_family="Arial")+theme(axis.text.x=element_text(face="italic",size=6),legend.position="top",legend.text=element_text(size=6.5),legend.key.size=grid::unit(4,"mm"),legend.margin=margin(0,0,0,0),plot.title=element_text(face="bold",hjust=.5),plot.tag=element_text(face="bold",size=9),plot.tag.position=c(.025,.965),plot.margin=margin(4,6,4,6))
}

 a <- draw("liver")
 b <- draw("muscle")
 list(legend=get_legend(a),plots=list(liver=a+theme(legend.position="none"),muscle=b+theme(legend.position="none")))
}
