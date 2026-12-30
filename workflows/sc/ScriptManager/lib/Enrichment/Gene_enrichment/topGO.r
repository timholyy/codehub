library("topGO")
library("ggplot2")
argv <- commandArgs(TRUE)
in_file <- argv[1]
list_file <- argv[2]
out_dir <- argv[3]
geneID2GO <- readMappings(file = in_file)
geneNames <- names(geneID2GO)
genetmp <- read.table(list_file,header=F)
geneList <- factor(as.integer(geneNames %in% genetmp[,1]))
str(geneList)
names(geneList) <- geneNames
picture_title="GO Enrichment"
if(length(argv)>3){
	pairwise=argv[4]
	picture_title=paste(picture_title,pairwise,sep=" of ")
}

print(picture_title)

go_gene<-function(x){
	go.genes<-genesInTerm(GOdata,x[1])[[1]]
	sig.genes<- go.genes[go.genes %in% sigGenes(GOdata)]
	if(length(sig.genes)<1){sig.genes<-"-"}
	paste(sig.genes,collapse=";")
}

merge_table<-data.frame()
for( xx in c("MF","BP","CC")){
	GOdata <- new("topGOdata", ontology = xx, allGenes = geneList,annot = annFUN.gene2GO, gene2GO = geneID2GO)
	resultFis <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
#	sigNum = sum(resultFis@score <= 0.05)
	allGO =usedGO(object = GOdata)
	allRes <- GenTable(GOdata, classic = resultFis, ranksOf = "classic",topNodes=length(allGO),numChar=800)
	allRes$sig.genes <- apply(allRes,1,go_gene) 
	allRes$category<- xx
	go.pvalue<-score(resultFis)
	go.pvalue[go.pvalue==0]=min(go.pvalue[go.pvalue>0])
	allRes$classic <- go.pvalue[allRes$GO.ID]

	allRes=subset(allRes,Significant>0)
	allRes$FDR<- p.adjust(sub("^< ","",allRes$classic),method="fdr")

	merge_table<-rbind(merge_table,allRes)
#	printGraph(GOdata, resultFis, firstSigNodes = 10, fn.prefix = paste(out_dir,"/","topGO_",xx,sep=""), useInfo = "all", pdfSW = TRUE)
	pdf(paste(out_dir,"/","topGO_",xx,"_top10",".pdf",sep=""))
	showSigOfNodes(GOdata,score(resultFis),firstSigNodes=10,useInfo= 'all')
	dev.off()

	png(paste(out_dir,"/","topGO_",xx,"_top10",".png",sep=""))
	showSigOfNodes(GOdata,score(resultFis),firstSigNodes=10,useInfo= 'all')
	dev.off()

}
rownames(merge_table)=merge_table$GO.ID
#merge_table<-merge_table[order(as.numeric(merge_table$classic)),]
#merge_table<-merge_table[merge_table$Significant>0,]

#merge_table$FDR <- p.adjust(sub("^< ","",merge_table$classic),method="fdr");
#merge_table$classic <- sub("^< ","",merge_table$classic);

#merge_table<-merge_table[order(as.numeric(merge_table$FDR)),]
merge_table<-merge_table[order(as.numeric(sub("^< ","",merge_table$classic))),]

colnames(merge_table)=c("GO.ID","Term","Total","List","Expect","Pvalue","Gene","Category","FDR")
merge_table<-merge_table[,c(8,1,2,4,3,6,9,7)]
#merge_table<-merge_table[order(merge_table$Pvalue),]
write.table(merge_table,file=paste(out_dir,"/topGO_GenTable.tsv",sep=''),col.names=T,row.names=F,quote=F,sep='\t')


if(nrow(merge_table) < 20){out_df <- merge_table[seq(1,nrow(merge_table),1),]}else{out_df <- merge_table[seq(1,20,1),]}
out_df$Term=substring(out_df$Term,1,50)
out_df$Term=factor(out_df$Term,levels=unique(out_df$Term))
#out_df$Term=substring(out_df$Term,1,50)
out_df<-out_df[!duplicated(out_df[,"Term"]),]
out_df$rich=out_df$List / out_df$Total
out_df$Number=out_df$List
q<-qplot(rich,Term,data=out_df,colour=FDR,size=Number,main=picture_title)+
	scale_colour_gradient(low="red",high="green",limits=c(0,1))+
	theme(panel.background=element_rect(fill="white",color="black"),panel.grid.major=element_line(color="grey80",linetype="dotted"))
ggsave(paste(out_dir,"GO.richfactor.pdf",sep="/"),width = 10, height = 10)
ggsave(paste(out_dir,"GO.richfactor.png",sep="/"))


