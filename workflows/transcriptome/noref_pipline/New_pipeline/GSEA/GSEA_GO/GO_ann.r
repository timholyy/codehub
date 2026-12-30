library("topGO")
library("ggplot2")
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_dir <- argv[2]
#
geneID2GO <- readMappings(file = in_file)
genetmp <- as.data.frame(names(geneID2GO))
geneNames <- c("Unkonwn",names(geneID2GO))
geneList <- factor(as.integer(geneNames %in% genetmp[,1]))
str(geneList)
names(geneList) <- geneNames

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
	allRes$sig.genes <- apply(allRes,1,go_gene)  #将gene列出来
	allRes$category<- xx
	go.pvalue<-score(resultFis)
	go.pvalue[go.pvalue==0]=min(go.pvalue[go.pvalue>0]) ##添加了这一句话
	allRes$classic <- go.pvalue[allRes$GO.ID]
	allRes=subset(allRes,Significant>0)
	allRes$FDR<- p.adjust(sub("^< ","",allRes$classic),method="fdr")
	merge_table<-rbind(merge_table,allRes)
}
colnames(merge_table)=c("GO.ID","Term","Total","List","Expect","Pvalue","Gene","Category","FDR")
merge_table<-merge_table[,c(8,1,2,4,3,6,9,7)]
#merge_table<-merge_table[order(merge_table$Pvalue),]
write.table(merge_table,file=paste(out_dir,"/topGO_GenTable.tsv",sep=''),col.names=T,row.names=F,quote=F,sep='\t')
