suppressMessages( suppressPackageStartupMessages(library("topGO")) )
suppressPackageStartupMessages(library("stringr"))

#select genelist  by selecttag(DEG,up,down)
getGeneList<-function(diffFile,selectTag){
	mat = read.table(diffFile, header=T, sep="\t",check.names=F,quote="")
#	selectTag=switch(selectTag,"DEG"=c("Up Regulation",""),up="Up Regulation",down="")
	mat = subset(mat,Regulation == selectTag)

	geneList=data.frame(gene=mat[,1],Regulation=mat$Regulation)
	return(geneList)
}
#make gene2GO mapping, 
prepareMapping<-function(anno,GOsep=";"){
	mat = read.delim(anno, header=T, sep="\t",check.names=F,quote="",colClasses = "character")
	map <- mat$GO
  	names(map) <- gsub(" ", "", mat[, 1]) ## trim the spaces
  	return(lapply(map, function(x) gsub(" ", "", strsplit(x, split = GOsep)[[1]])))
}

getSymbolFromAnnotation<-function(anno){
	mat = read.delim(anno, header=T, sep="\t",check.names=F,quote="",colClasses = "character")
	col=grep("name",colnames(mat),ignore.case = TRUE)
	col=ifelse(length(col)>0, col , 1 )
	symbol=mat[,col]
	names(symbol)=mat[,1]
	return(symbol)
}

#
go_gene<-function(x){
	go.genes<-genesInTerm(GOdata,x[1])[[1]]
	sig.genes<- go.genes[go.genes %in% sigGenes(GOdata)]
	if(length(sig.genes)<1){sig.genes<-"-"}
	paste(sig.genes,collapse=";")
}

#wrapped p.adjust 
calculateAdjustP<-function(pvalue,method){
	method=switch(method,BH="BH",Bonferroni="bonferroni",Holm="holm")
	if(! method %in% c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY")){
		stop("unvalid p.adj method\n");
	}
	return(p.adjust(pvalue,method))
}

splitGeneInTerms<-function(rawGene,targetGene){
	list<-strsplit(rawGene, split = ";")[[1]]
	if(any(list %in% targetGene)){
		return(list[list %in% targetGene])
	}else{
		return(c())
	}
}

keepNdecimal<-function(x,cut=6){
	return(round(x,cut))
}

#wrap for topGO pipline
runTopGO<-function(genelist,gene2GO,ontology,PadjustMethod,picPrefix){
	GOdata <<- new("topGOdata", ontology = ontology, allGenes = genelist,annot = annFUN.gene2GO, gene2GO = gene2GO)
	resultFis <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
	allGO =usedGO(object = GOdata)
	allRes <- GenTable(GOdata, classic = resultFis, ranksOf = "classic",topNodes=length(allGO),numChar=800)
	allRes$sig.genes <- apply(allRes,1,go_gene) 
	allRes$category<- ontology
	go.pvalue<-score(resultFis)
	go.pvalue[go.pvalue==0]=min(go.pvalue[go.pvalue>0])
	allRes$classic <- go.pvalue[allRes$GO.ID]
	allRes=subset(allRes,Significant>0)
	allRes$p.adjust<- calculateAdjustP(allRes$classic,PadjustMethod)
	go.pvalue[go.pvalue==0]=min(go.pvalue[go.pvalue>0])
	pdf(paste(picPrefix,".pdf",sep=""))
	showSigOfNodes(GOdata,go.pvalue,firstSigNodes=10,useInfo= 'all')
	dev.off()

#	not report png
#	png(paste(picPrefix,".png",sep=""))
#	showSigOfNodes(GOdata,go.pvalue,firstSigNodes=10,useInfo= 'all')
#	dev.off()

	return(allRes)
}

main<-function(){
	geneID2GO=prepareMapping(anno=gene2GO)
	geneNames <- names(geneID2GO)
	genetmp = read.table(genelist,header=F, sep="\t",check.names=F,quote="",stringsAsFactors=F)
	geneList <- factor(as.integer(geneNames %in% genetmp[,1]))
#	str(geneList)
	names(geneList) <- geneNames

	suppressMessages( CC_enrichment<-runTopGO(geneList,geneID2GO,"CC",padjustMethod,paste(dOut,"/","topGO_CC_top10",sep=""))  )
	suppressMessages( BP_enrichment<-runTopGO(geneList,geneID2GO,"BP",padjustMethod,paste(dOut,"/","topGO_BP_top10",sep=""))  )
	suppressMessages( MF_enrichment<-runTopGO(geneList,geneID2GO,"MF",padjustMethod,paste(dOut,"/","topGO_MF_top10",sep=""))  )

	all_enrichment=rbind(CC_enrichment,BP_enrichment,MF_enrichment)
	all_enrichment<-all_enrichment[order(as.numeric(all_enrichment$classic)),]

	colnames(all_enrichment)=c("GO.ID","Term","Total","List","Expect","Pvalue","Gene","Category","adjustPvalue")

	
	ListGene<-apply(all_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[7] , genetmp[,1]); ifelse(length(tmplist)>0,str_c(tmplist,collapse=";") ,"-")  })

	ListGeneNum <-apply(all_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[7] , genetmp[,1]); length(tmplist)  })

	result_data <- data.frame(GO.ID=all_enrichment$GO.ID, Category=all_enrichment$Category, Term=all_enrichment$Term, List=ListGeneNum,  Total=all_enrichment$Total,Pvalue=all_enrichment$Pvalue,adjustPvalue=all_enrichment$adjustPvalue,gene=ListGene)

	rownames(result_data)=result_data$GO.ID

	write.table(result_data,file=paste(dOut,"/","GO_enrichment.xls",sep=""),col.names=T,row.names=F,quote=F,sep='\t')

	plot_df<- data.frame(category=result_data$Category,
						term=result_data$Term, 
						Pvalue=result_data$Pvalue, 
						logPvalue=keepNdecimal(-log10(result_data$Pvalue),2), 
						number=result_data$List, 
						adjustPvalue=result_data$adjustPvalue,
						logAdjustPvalue=keepNdecimal(-log10(result_data$adjustPvalue),2),
						rich=keepNdecimal(result_data$List/result_data$Total))

	if(topN > nrow(plot_df)){
		return( list(plot_df) )
	}else{
		return( list(plot_df[1:topN,]) )
	}
}

args<-commandArgs(TRUE)

if (length(args) > 1){
	conf=args[1]
	diff.file=args[2]
	group=args[3]
	source(conf)
	main(diff.file,group)
}

