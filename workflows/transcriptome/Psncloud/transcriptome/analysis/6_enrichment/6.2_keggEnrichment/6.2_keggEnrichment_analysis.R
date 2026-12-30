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
	if(ncol(pathwayInfo)<6){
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
	if(length(upKO)>0) upKOcode=paste(upKO,'+%23FFFFFF,red',sep="")
	if(length(downKO)>0) downKOcode=paste(downKO,'+%23FFFFFF,green',sep="")
	if(length(insectKO)>0) insectKOcode=paste(insectKO,'+%23FFFFFF,purple',sep="")
	enrich[1]=gsub("[a-z]+","map",enrich[1],perl=T)
	url=paste("http://www.kegg.jp/kegg-bin/show_pathway?map=",enrich[1],sep="")
	url=paste0(url,"&multi_query=")
	url=paste0(url,paste(c(upKOcode,downKOcode,insectKOcode),collapse="%0d%0a"))
	return(url)

}

pasteGeneAndInfo<-function(list,pathwayInfo,sep=""){
	if(ncol(pathwayInfo) > 5){
		mat=pathwayInfo[!duplicated(pathwayInfo[,2]),]
		KO=mat[,6]
		names(KO)=mat[,2]
		Name=mat[,7]
		names(Name)=mat[,2]
		if(length(list)>0) list=paste(list,"(",Name[list],"|",KO[list],")",sep="")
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
	
	padjustMethod<-transformAdjustPmethod(padjustMethod)
	pathwayInfo = read.delim(pathway2gene, header=F, sep="\t",check.names=F,quote="",colClasses = "character")
	term2gene=prepareMapping(pathwayInfo=pathwayInfo,tag="term2gene")
	term2name=prepareMapping(pathwayInfo=pathwayInfo,tag="term2name")
	term2level<<-prepareMapping(pathwayInfo=pathwayInfo,tag="term2level",header=F)

	Uplist = getGeneList(diff,selectTag="Up Regulation")
	Downlist = getGeneList(diff,selectTag="Down Regulation")
	geneSet=switch(geneSet,'up'='Up','down'='Down','Up'='Up','Down'='Down','DEG'='DEG','deg'='deg')
	genetmp= switch(geneSet,
					"DEG"=rbind(Uplist,Downlist),
					"Up"=Uplist,
					"Down"=Downlist,
					 )
	geneList <- intersect(genetmp[,1] , term2gene[,2])
#	str(geneList)
#	names(geneList) <- as.character(term2gene[,2])
        
	dir.create(paste0(dOut,"/",group,"_TMP"))
	group_tmp_dir <- paste0(dOut,"/",group,"_TMP")
	write.table(term2gene,file=paste(group_tmp_dir,"term2gene.txt",sep="/"),sep="\t",quote=F,col.names=T,row.names=F)
 	write.table(geneList,file=paste(group_tmp_dir,"geneList.txt",sep="/"),sep="\t",quote=F,col.names=T,row.names=F)
 	write.table(term2name,file=paste(group_tmp_dir,"term2name.txt",sep="/"),sep="\t",quote=F,col.names=T,row.names=F)

	suppressMessages(kegg_enrichment<-enricher(geneList,TERM2GENE = term2gene, TERM2NAME = term2name, pAdjustMethod = padjustMethod  ,minGSSize=1 ,maxGSSize=100000 , qvalueCutoff = 1, pvalueCutoff=1)  )

	kegg_enrichment<-kegg_enrichment[order(as.numeric(kegg_enrichment$pvalue)),]
	write.table(kegg_enrichment,file=paste(dOut,"/",group,".KEGG_enrichment.xls",sep=""),col.names=T,row.names=F,quote=F,sep='\t')

	kegg_enrichment$Total <- apply(kegg_enrichment,1,function(x){getBGnumber(x[4])})
#	colnames(all_enrichment)=c("GO.ID","Term","Total","List","Expect","Pvalue","Gene","Category","adjustPvalue")

	
	
	UpGene<-apply(kegg_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[8] , Uplist[,1],split="/");tmplist=pasteGeneAndInfo(tmplist,pathwayInfo); ifelse(length(tmplist)>0,str_c(tmplist,collapse=";") ,"-")  })
	DownGene<-apply(kegg_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[8] , Downlist[,1],split="/");tmplist=pasteGeneAndInfo(tmplist,pathwayInfo); ifelse(length(tmplist)>0,str_c(tmplist,collapse=";"),"-")  })

	UpGeneNum <-apply(kegg_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[8] , Uplist[,1],split="/"); length(tmplist)  })
	DownGeneNum <-apply(kegg_enrichment,1,function(x){ tmplist = splitGeneInTerms(x[8] , Downlist[,1],split="/"); length(tmplist)  })

	URL<-apply(kegg_enrichment,1,function(x){ url = makeKeggEnrichURL(x , Uplist[,1],Downlist[,1],pathwayInfo); })
	result_data <- switch(geneSet, 
		DEG=data.frame( PathwayID=kegg_enrichment$ID, 
						Pathway=kegg_enrichment$Description, 
						level1=getlevelinfo(kegg_enrichment,2), 
						level2=getlevelinfo(kegg_enrichment,3), 
						Up=UpGeneNum, 
						Down=DownGeneNum,
						DEG=kegg_enrichment$Count, 
						Total=kegg_enrichment$Total,
						Pvalue=kegg_enrichment$pvalue,
						adjustPvalue=kegg_enrichment$p.adjust,
						Up_gene=UpGene,
						Down_gene=DownGene,
						URL=URL
						),
		Up=data.frame( PathwayID=kegg_enrichment$ID, 
						Pathway=kegg_enrichment$Description, 
						level1=getlevelinfo(kegg_enrichment,2), 
						level2=getlevelinfo(kegg_enrichment,3), 
						Up=UpGeneNum, 
						Total=kegg_enrichment$Total,
						Pvalue=kegg_enrichment$pvalue,
						adjustPvalue=kegg_enrichment$p.adjust,
						Up_gene=UpGene,
						URL=URL
						),
		Down=data.frame( PathwayID=kegg_enrichment$ID, 
						Pathway=kegg_enrichment$Description, 
						level1=getlevelinfo(kegg_enrichment,2), 
						level2=getlevelinfo(kegg_enrichment,3), 
						Down=DownGeneNum,
						Total=kegg_enrichment$Total,
						Pvalue=kegg_enrichment$pvalue,
						adjustPvalue=kegg_enrichment$p.adjust,
						Down_gene=DownGene,
						URL=URL
						)
	)
	rownames(result_data)=result_data$ID

	write.table(result_data,file=paste(dOut,"/",group,".KEGG_enrichment.xls",sep=""),col.names=T,row.names=F,quote=F,sep='\t')
	plot_df<- switch(geneSet, 
		DEG=data.frame(category=result_data$level1,
						Pathway=result_data$Pathway, 
						Pvalue=result_data$Pvalue, 
						logPvalue=keepNdecimal(-log10(result_data$Pvalue),2), 
						number=result_data$DEG, 
						adjustPvalue=result_data$adjustPvalue,
						logAdjustPvalue=keepNdecimal(-log10(result_data$adjustPvalue),2),
						rich=keepNdecimal(result_data$DEG/result_data$Total)),
		Up=data.frame(category=result_data$level1,
						Pathway=result_data$Pathway, 
						Pvalue=result_data$Pvalue, 
						logPvalue=keepNdecimal(-log10(result_data$Pvalue),2), 
						number=result_data$Up, 
						adjustPvalue=result_data$adjustPvalue,
						logAdjustPvalue=keepNdecimal(-log10(result_data$adjustPvalue),2),
						rich=keepNdecimal(result_data$Up/result_data$Total)),
		Down=data.frame(category=result_data$level1,
						Pathway=result_data$Pathway, 
						Pvalue=result_data$Pvalue, 
						logPvalue=keepNdecimal(-log10(result_data$Pvalue),2), 
						number=result_data$Down, 
						adjustPvalue=result_data$adjustPvalue,
						logAdjustPvalue=keepNdecimal(-log10(result_data$adjustPvalue),2),
						rich=keepNdecimal(result_data$Down/result_data$Total))
	)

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

