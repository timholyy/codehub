suppressMessages( suppressPackageStartupMessages(library("clusterProfiler")) )
suppressPackageStartupMessages(library("stringr"))

#select genelist  by selecttag(DEG,up,down)
getGeneList<-function(diffFile,selectTag){
	mat = read.table(diffFile, header=T, sep="\t",check.names=F,quote="")
#	selectTag=switch(selectTag,"DEG"=c("Up Regulation",""),up="Up Regulation",down="")
	mat = subset(mat,Regulation == selectTag)

	geneList=data.frame(gene=mat[,1],Regulation=mat$Regulation)
	return(geneList)
}
#make term2gene and term2name mapping, name also called Description
prepareMapping<-function(pathwayInfo,tag="term2gene",header=T){
	mat = pathwayInfo
	mat=switch(tag,
		term2gene=mat[,c(1,2)],
		term2name=mat[,c(1,5)],
		term2level=mat[,c(1,3,4)]
	)
  	return(mat)
}

makePathwayInfo<-function(pathwayToKO,pathway_level,gene2KEGG,pathwaylist,allPathwaylist){
	pathway2KO <- read.table(pathwayToKO,header=F,sep="\t",check.names=F,quote="",stringsAsFactors=F)
	colnames(pathway2KO) <- c("pathway","KO")
	pathway2KO$pathway <- gsub("^[a-zA-Z]+","",pathway2KO$pathway,perl=T)
	pathway2level <- read.table(pathway_level,header=F,sep="\t",check.names=F,quote="",stringsAsFactors=F,colClass="character")
	colnames(pathway2level) <- c("pathway","level1","level2")
	rownames(pathway2level) <- pathway2level$pathway
	orgPathway <- read.table(pathwaylist,header=F,sep="\t",check.names=F,quote="",stringsAsFactors=F)
	colnames(orgPathway) <- c("orgPath","name")
	orgPathway$orgPath <-gsub("^path:","",orgPathway$orgPath,perl=T)
	orgPathway$pathway <-gsub("^[a-zA-Z]+","",orgPathway$orgPath,perl=T)
	orgPathway$level1 <- pathway2level[orgPathway$pathway,"level1"]
	orgPathway$level2 <- pathway2level[orgPathway$pathway,"level2"]
	rownames(orgPathway)=orgPathway$pathway

	koPathway <- read.table(allPathwaylist,header=F,sep="\t",check.names=F,quote="",stringsAsFactors=F)
	colnames(koPathway) <- c("orgPath","name")
	koPathway$orgPath <-gsub("^path:","",koPathway$orgPath,perl=T)
	koPathway$pathway <-gsub("^[a-zA-Z]+","",koPathway$orgPath,perl=T)
	rownames(koPathway)=koPathway$pathway

	orgPathway$name=koPathway[orgPathway$pathway,]$name
	
	geneinfo<- read.table(gene2KEGG,header=F,sep="\t",check.names=F,quote="",stringsAsFactors=F)
	colnames(geneinfo)=c("gene","KO")

	pathwayInfo <- merge(orgPathway,pathway2KO,by.x="pathway",by.y="pathway")
	pathwayInfo <- merge(pathwayInfo,geneinfo,by.x="KO",by.y="KO")

	pathwayInfo <- pathwayInfo[,c("orgPath","gene","level1","level2","name","KO")]
	return(pathwayInfo)
}

#wrapped p.adjust 
transformAdjustPmethod<-function(method){
	method=switch(method,BH="BH",Bonferroni="bonferroni",Holm="holm")
	if(! method %in% c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY")){
		stop("unvalid p.adj method, select one from (BH,Bonferroni,Holm)\n");
	}
	return(method)
}

splitGeneInTerms<-function(rawGene,targetGene,split=";"){
	list<-strsplit(rawGene, split = split)[[1]]
	if(any(list %in% targetGene)){
		list=list[list %in% targetGene]
		return(list)

	}else{
		return(c())
	}
}

makeKeggEnrichURL<-function(enrich,up,down,pathwayInfo){
	if(ncol(pathwayInfo)<5){
		return("-")
	}
	mat=pathwayInfo[!duplicated(pathwayInfo[,2]),]
	KO=mat[,6]
	names(KO)=mat[,2]
	upGene=splitGeneInTerms(as.character(enrich[8]) , up,split="/")
	downGene=splitGeneInTerms(as.character(enrich[8]) , down,split="/")
	upKO=unique(KO[upGene])
	downKO=unique(KO[downGene])
	insectKO=intersect(upKO,downKO)
	upKO=setdiff(upKO,insectKO)
	downKO=setdiff(downKO,insectKO)
	upKOcode=c()
	downKOcode=c()
	insectKOcode=c()
	if(length(upKO)>0) upKOcode=paste(upKO,'%09%23FFFFFF,red',sep="")
	if(length(downKO)>0) downKOcode=paste(downKO,'%09%23FFFFFF,green',sep="")
	if(length(insectKO)>0) insectKOcode=paste(insectKO,'%09%23FFFFFF,purple',sep="")
	enrich[1]=gsub("[a-z]+","map",enrich[1],perl=T)
	url=paste("http://www.kegg.jp/kegg-bin/show_pathway?",enrich[1],sep="")
	url=paste(c(url,upKOcode,downKOcode,insectKOcode),collapse="/")
	return(url)

}

pasteGeneAndInfo<-function(list,pathwayInfo,sep=""){
	if(ncol(pathwayInfo) > 4){
		mat=pathwayInfo[!duplicated(pathwayInfo[,2]),]
		KO=mat[,6]
		names(KO)=mat[,2]
		if(length(list)>0) list=paste(list,"(",KO[list],")",sep="")
	}
	return(list)
}

getBGnumber <- function(ratio,split="/"){
	list<-strsplit(ratio, split = split)[[1]]
	return(as.numeric(list[1]))
}


getlevelinfo<-function(pathway,column){
	apply(pathway,1,function(x){des=term2level[term2level[,1]==x[1],];des[1,column]})

}

keepNdecimal<-function(x,cut=6){
	return(round(x,cut))
}

main<-function(diff,group){
	pathwayToKO<-paste(keggDB,"pathwayToKO",sep="/")
	pathway_level <- paste(keggDB,"pathway_level",sep="/")
	pathwaylist<-paste(keggDB,pathway,sep="/")
	allPathwaylist<-paste(keggDB,"ko",sep="/")
	pathwayInfo <- makePathwayInfo(pathwayToKO,pathway_level,gene2KEGG,pathwaylist,allPathwaylist)

	padjustMethod<-transformAdjustPmethod(padjustMethod)
	term2gene=prepareMapping(pathwayInfo=pathwayInfo,tag="term2gene")
	term2name=prepareMapping(pathwayInfo=pathwayInfo,tag="term2name")
	term2level<<-prepareMapping(pathwayInfo=pathwayInfo,tag="term2level",header=F)

	genetmp = read.table(genelist,header=F, sep="\t",check.names=F,quote="",stringsAsFactors=F)
	geneList <- intersect(genetmp[,1] , term2gene[,2])
#	str(geneList)
#	names(geneList) <- as.character(term2gene[,2])

	suppressMessages(kegg_enrichment<-enricher(geneList,TERM2GENE = term2gene, TERM2NAME = term2name, pAdjustMethod = padjustMethod  ,minGSSize=1 ,maxGSSize=100000 , qvalueCutoff = 1, pvalueCutoff=1)  )

	kegg_enrichment<-kegg_enrichment[order(as.numeric(kegg_enrichment$pvalue)),]

	kegg_enrichment$Total <- apply(kegg_enrichment,1,function(x){getBGnumber(x[4])})
#	colnames(all_enrichment)=c("GO.ID","Term","Total","List","Expect","Pvalue","Gene","Category","adjustPvalue")

	
	
	ListGene<-apply(kegg_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[8] , genetmp[,1],split="/");tmplist=pasteGeneAndInfo(tmplist,pathwayInfo); ifelse(length(tmplist)>0,str_c(tmplist,collapse=";") ,"-")  })

	ListGeneNum <-apply(kegg_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[8] , genetmp[,1],split="/"); length(tmplist)  })

	URL<-apply(kegg_enrichment,1,function(x){ url = makeKeggEnrichURL(x , genetmp[,1],"-",pathwayInfo); })
	result_data <- data.frame( PathwayID=kegg_enrichment$ID, 
						Pathway=kegg_enrichment$Description, 
						level1=getlevelinfo(kegg_enrichment,2), 
						level2=getlevelinfo(kegg_enrichment,3), 
						List=ListGeneNum, 
						Total=kegg_enrichment$Total,
						Pvalue=kegg_enrichment$pvalue,
						adjustPvalue=kegg_enrichment$p.adjust,
						List_gene=ListGene,
						URL=URL
						)
	rownames(result_data)=result_data$ID

	write.table(result_data,file=paste(dOut,"/","keggEnrichment.xls",sep=""),col.names=T,row.names=F,quote=F,sep='\t')
	plot_df<- data.frame(category=result_data$level1,
						Pathway=result_data$Pathway, 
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

