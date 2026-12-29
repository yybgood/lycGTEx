source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")

v <- list()

for(t in c("liver","muscle")){
 b <- read.delim(paste0(ROOT,"/data/evolution/regional/LYC_YD.",t,".tsv"))
 for(g in c("conserved","nonconserved")){
 f <- Sys.glob(paste0(ROOT,"/data/mainfig/Fig6/regional_afc/*.",t,".*both_",g,".*"))
 a <- read.delim(f,header=FALSE,col.names=c("LYC_gene","target_gene","x","y"))
 a <- subset(a,is.finite(x)&is.finite(y)&x<=100&y<=100)
 m <- merge(a,b[,c("LYC_gene","target_gene","LYC_logp","target_logp")])
 stopifnot(nrow(m)==nrow(a),!anyNA(m))
 v[[paste(t,g)]] <- m
 }}
stats <- read.delim(file.path(DATA_DIR,"cross_species","YD_source_paths.tsv"))
stats <- subset(stats,target_code=="YD")
for(t in c("liver","muscle")){
 a <- read.delim(stats$data_path[stats$tissue==t & stats$metric=="aFC"],fileEncoding="UTF-8-BOM")[,1:4]
 names(a) <- c("LYC_gene","target_gene","x","y")
 b <- read.delim(paste0(ROOT,"/data/evolution/regional/LYC_YD.",t,".tsv"))
 m <- merge(a,b[,c("LYC_gene","target_gene","LYC_logp","target_logp")])
 m <- m[complete.cases(m),]
 stopifnot(nrow(m)==stats$n[stats$tissue==t&stats$metric=="aFC"],abs(cor(m$x,m$y)-stats$pearson_r[stats$tissue==t&stats$metric=="aFC"])<1e-9,abs(cor(m$LYC_logp,m$target_logp)-stats$pearson_r[stats$tissue==t&stats$metric=="lead_SNP_logP"])<1e-9)
 v[[paste(t,"all")]] <- m
}
set.seed(20261215)
res <- list()
for(g in c("conserved","nonconserved","all"))for(t in c("pooled","liver","muscle")){
 m <- if(t=="pooled") rbind(v[[paste("liver",g)]],v[[paste("muscle",g)]]) else v[[paste(t,g)]]
 id <- paste(m$LYC_gene,m$target_gene)
 first <- which(!duplicated(id)); second <- which(duplicated(id))
 extra <- rep(NA_integer_,length(first));extra[match(id[second],id[first])]<-second
 x <- m$x;y <- m$y;u <- m$LYC_logp;w <- m$target_logp
 boot <- replicate(10000,{
 j <- sample.int(length(first),replace=TRUE)
 k <- extra[j]; i <- c(first[j],k[!is.na(k)])
 c(cor(x[i],y[i]),cor(u[i],w[i]))})
 for(metric in c("aFC","lead")){
 af <- metric=="aFC"; xx<-if(af)x else u; yy<-if(af)y else w
 ci <- quantile(boot[if(af)1 else 2,],c(.025,.975))
 res[[length(res)+1]] <- data.frame(metric,g,t,n=nrow(m),genes=length(first),r=cor(xx,yy),lo=ci[1],hi=ci[2])

 }
}
tab <- do.call(rbind,res)

for(k in c("aFC","lead")){
 z<-tab[tab$metric==k,]
 z$t<-factor(z$t,c("pooled","liver","muscle"),c("Pooled","Liver","Muscle"))
 z$g<-factor(z$g,c("all","conserved","nonconserved"),c("All cis","Cons.","Noncons."))
 p<-ggplot(z,aes(g,r,colour=t))+geom_errorbar(aes(ymin=lo,ymax=hi),width=.19,linewidth=.35,position=position_dodge(.58))+
 geom_point(size=1.6,position=position_dodge(.58))+
 scale_colour_manual(values=c("#C37D21","#397798","#8D4277"))+
 scale_y_continuous(limits=c(0,.75),breaks=seq(0,.7,.2),expand=c(0,0))+
 labs(title=if(k=="aFC")"Mean |log₂(aFC)|" else "Lead cis-eQTL −log₁₀(P)",colour=NULL,x=NULL,y="Pearson r")+
 theme_classic(base_size=6.6)+theme(legend.position="top",legend.margin=margin(0,0,0,0),legend.box.spacing=grid::unit(0,"pt"),legend.key.width=grid::unit(7,"pt"),legend.key.height=grid::unit(7,"pt"),legend.text=element_text(size=5.8),plot.margin=margin(2,2,1,10),plot.title=element_text(hjust=.5,face="bold"),axis.text=element_text(colour="black"))

 if(k=="aFC"){p_fig6h<-p;save(p_fig6h,file=file.path(OBJECT_DIR,"Fig6h.RData"))}
 else {p_fig6i<-p;save(p_fig6i,file=file.path(OBJECT_DIR,"Fig6i.RData"))}
}
write.table(tab,file.path(OBJECT_DIR,"Fig6hi_statistics.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
