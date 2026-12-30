library(clusterProfiler)
library("optparse")

option_list <- list(
        make_option(c("-o", "--outdir"), help="script work directory ,defualt %default " ,default="./"),
        make_option(c("-a", "--annotation"), help="annotation file,with head KEGG "),
	make_option(c("-s", "--species"), help="species , organism in kegg , default ko",default="ko"),
	make_option(c("-d", "--pathwayDB"), help="local pathwayDB path , use default set",default="/Business/psn_company/t01/public/ScriptManager/lib/Enrichment/Gene_enrichment/PathwayDB/ko/")
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)


annotation=read.table(opt$annotation,header=T,stringsAsFactors =F,sep="\t",quote="")
gene2KEGG=annotation$KEGG
gene2KEGG=gene2KEGG[gene2KEGG != "-"]

pathwayDB=opt$pathwayDB
org=opt$species

pathwayToKO=paste(pathwayDB,"pathwayToKO",sep="/")
pathway_level=paste(pathwayDB,"pathway_level",sep="/")
pathwaylist=paste(pathwayDB,"organism",org,sep="/")
pathwayInfo <- makePathwayInfo(pathwayToKO,pathway_level,gene2KEGG,pathwaylist)
term2gene=prepareMapping(pathwayInfo=pathwayInfo,tag="term2gene")
term2name=prepareMapping(pathwayInfo=pathwayInfo,tag="term2name")

build_Anno <- getFromNamespace("build_Anno", "DOSE")
KEGG_DATA <- build_Anno(term2gene,term2name)


res <-  GSEA_internal(geneList = geneList, exponent = 1, minGSSize = 10, maxGSSize = 5000, eps = 1e-10,pvalueCutoff  = 1,pAdjustMethod = "BH",USER_DATA     = KEGG_DATA, seed = FALSE, by= 'fgsea')





prepareMapping<-function(pathwayInfo,tag="term2gene",header=T){
	mat = pathwayInfo
	mat=switch(tag,
		term2gene=mat[,c(1,2)],
		term2name=mat[,c(1,5)],
		term2level=mat[,c(1,3,4)]
	)
  	return(mat)
}
makePathwayInfo<-function(pathwayToKO,pathway_level,gene2KEGG,pathwaylist){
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
	
	geneinfo<- read.table(gene2KEGG,header=F,sep="\t",check.names=F,quote="",stringsAsFactors=F)
	colnames(geneinfo)=c("gene","KO")

	pathwayInfo <- merge(orgPathway,pathway2KO,by.x="pathway",by.y="pathway")
	pathwayInfo <- merge(pathwayInfo,geneinfo,by.x="KO",by.y="KO")

	pathwayInfo <- pathwayInfo[,c("orgPath","gene","level1","level2","name","KO")]
	return(pathwayInfo)
}

