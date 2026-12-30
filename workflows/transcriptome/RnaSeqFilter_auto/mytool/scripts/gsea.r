library(clusterProfiler)
#source("https://bioconductor.org/biocLite.R")
#biocLite("org.Hs.eg.db",lib="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/software/R/R-3.4.2/lib64/R/library/")

library(org.Hs.eg.db)
library(pathview)
library(dplyr)
library(grid)
args<-commandArgs(T)

if(!dir.exists(args[2])){
    dir.create(args[2])
}
dir.create(paste(args[2],"GO_pictures","/"))
dir.create(paste(args[2],"KEGG_pictures","/"))


geneinfo=read.table(args[1],header=F)
geneinfo[,1]=as.character(geneinfo[,1])
colnames(geneinfo)=c("ENSEMBL","log2fc")
ens2name=bitr(geneinfo[,1], fromType="ENSEMBL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
ens2name=ens2name[!duplicated(ens2name$ENSEMBL),]
ens2name=ens2name[!duplicated(ens2name$ENTREZID),]
#write.table(ens2name,"eg.txt",quote = FALSE,row.names = FALSE,col.names = FALSE,sep="\t")
#q()

ENTREZID_log2fc<-data.frame(inner_join(geneinfo,ens2name,by="ENSEMBL"))

#ENTREZID_log2fc=read.table("L_vs_H.plot.data",header=F,sep="\t",quote="")
geneList<-ENTREZID_log2fc[,2]
names(geneList)<-as.character(ENTREZID_log2fc[,3])
geneList<-sort(geneList,decreasing=TRUE)

ego3 <- gseGO(geneList     = geneList,
              OrgDb        = org.Hs.eg.db,
              ont          = "ALL",
              nPerm        = 1000,
              minGSSize    = 100,
              maxGSSize    = 500,
              pvalueCutoff = 1,
              verbose      = FALSE)
write.table(ego3,paste(args[2],"/GO.xls",sep=""),quote = FALSE,sep="\t",row.names=F)

goData<-read.table(paste(args[2],"/GO.xls",sep=""),sep="\t",head=T,quote="")
diffGO<-as.character(subset(goData,pvalue<0.05)[,2])

for(go.id in diffGO) {
    pdf(paste(args[2],"/GO_pictures/",sub(":","_",go.id),".ES_plot.pdf",sep=""))
    p<-gseaplot(ego3,geneSetID=go.id)
    grid.draw(p)
    dev.off()
}



kk2 <- gseKEGG(geneList     = geneList,
               organism     = 'hsa',
               nPerm        = 1000,
               minGSSize    = 120,
               pvalueCutoff = 1,
               verbose      = FALSE)
write.table(kk2,paste(args[2],"KEGG.xls",sep="/"),quote = FALSE,sep="\t",row.names=F)

keggData<-read.table(paste(args[2],"KEGG.xls",sep="/"),sep="\t",head=T)
diffKEGG<-as.character(subset(keggData,pvalue<0.05)[,1])

for(kegg.id in diffKEGG) {
    pdf(paste(args[2],"/KEGG_pictures/",kegg.id,".ES_plot.pdf",sep=""))
    p<-gseaplot(kk2,geneSetID=kegg.id)
    grid.draw(p)
    dev.off()

#    setwd(paste(args[2],"KEGG_pictures",sep="/"))
#    pathview(gene.data=geneList, pathway.id = kegg.id, kegg.dir=paste(args[2],"/KEGG_pictures/",sep=""), species="hsa")
}
#limit=list(gene=max(abs(geneList)), cpd=1)

#packages	organism
#org.Ag.eg.db	Anopheles
#org.At.tair.db	Arabidopsis
#org.Bt.eg.db	Bovine
#org.Ce.eg.db	Worm
#org.Cf.eg.db	Canine
#org.Dm.eg.db	Fly
#org.Dr.eg.db	Zebrafish
#org.EcK12.eg.db	E coli strain K12
#org.EcSakai.eg.db	E coli strain Sakai
#org.Gg.eg.db	Chicken
#org.Hs.eg.db	Human
#org.Mm.eg.db	Mouse
#org.Mmu.eg.db	Rhesus
#org.Pf.plasmo.db	Malaria
#org.Pt.eg.db	Chimp
#org.Rn.eg.db	Rat
#org.Sc.sgd.db	Yeast
#org.Ss.eg.db	Pig
#org.Xl.eg.db	Xenopus