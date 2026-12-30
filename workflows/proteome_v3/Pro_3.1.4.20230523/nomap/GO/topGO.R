suppressMessages(library(GO.db))
suppressMessages(library(topGO))
suppressMessages(library(dplyr))
args <- commandArgs(T)
path <- as.character(args[1])
annot_file <- as.character(args[2])

#============================== DATA INPUT ==============================#
GO2TERM <- function(ontology){
  term <- toTable(GOTERM)
  x <- term[term$Ontology == ontology, ]
  return(x)
}

GOID2ALL <- function(annotfile, ontology){
  goterm <- GO2TERM(ontology)
  go2proid <- filter(annotfile, go_id %in% goterm$go_id)[c(2,1)]
  #上面这步会去掉注释到secondary的那部分。。。注意！
  secondary_goid <- filter(goterm[,-1], !is.na(Secondary))
  aa <- filter(annotfile, go_id %in% secondary_goid$Secondary)
  if (ontology == "BP") {
    tb1 <- toTable(GOBPANCESTOR)
  } else if (ontology == "MF") {
    tb1 <- toTable(GOMFANCESTOR)
  } else {
    tb1 <- toTable(GOCCANCESTOR)
  }
  colnames(tb1) <- c("go_id", "ancestor")
  go2ancestor <- filter(tb1, go_id %in% unique(go2proid$go_id) & ancestor != "all")
  tmp_go2proid <- inner_join(go2ancestor, go2proid, by = "go_id")
  names(tmp_go2proid)[2] <- "go_id"
  all_go2proid <- rbind(tmp_go2proid[,2:3], go2proid) %>% unique()
  return(all_go2proid)
}

#获取topGO实例
get_GOdata <- function(annotfile, ontology, prolist){
  goid2pro_df <- GOID2ALL(annotfile, ontology)
  pro2go <- split(goid2pro_df[,1], goid2pro_df[,2])
  pronames <- names(pro2go)
  pro <- factor(as.integer(pronames %in% prolist))
  names(pro) <- pronames
  GOdata <- new("topGOdata", allGenes = pro, ontology = ontology, 
                annot = annFUN.gene2GO, gene2GO = pro2go)
  return(GOdata)
}

#输出GO有向无环图
out_DAG <- function(GOdata,enrich,ontology,dir){
  enrich_DAG <- filter(enrich, Category == ifelse(ontology=="BP","P",ifelse(ontology=="MF","F","C")))
  pvalue <- as.numeric(enrich_DAG$p.value)
  names(pvalue) <- enrich_DAG$GO_id
  output_png <- paste0(dir,"/",ontology,"_DAG.png")
  output_pdf <- paste0(dir,"/",ontology,"_DAG.pdf")
  cutoff_pvalue <- sum(pvalue < 0.05)
  png(filename = output_png, width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata, pvalue, firstSigNodes = ifelse(cutoff_pvalue>=10,10,cutoff_pvalue), useInfo = 'all')
  dev.off()
  
  pdf(file = output_pdf, width = 16, height = 10)
  showSigOfNodes(GOdata, pvalue, firstSigNodes = ifelse(cutoff_pvalue>=10,10,cutoff_pvalue), useInfo = 'all')
  dev.off()
}

annot <- read.table(file = annot_file, sep = "\t", header = F, stringsAsFactors = F, fill = T)
names(annot) <- c("pro_id", "go_id")
bp2proid <- GOID2ALL(annotfile = annot, ontology = "BP")
mf2proid <- GOID2ALL(annotfile = annot, ontology = "MF")
cc2proid <- GOID2ALL(annotfile = annot, ontology = "CC")
go2proid <- bind_rows(bp2proid, mf2proid, cc2proid)

diflist <- read.table(paste0(path,"/diff_list.txt"),header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)[,1]
enrich_df <- read.table(paste0(path,"/go/Enrichment.txt"),header = TRUE,sep = "\t",fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = FALSE)
GOdata_bp <- get_GOdata(annotfile = go2proid, prolist = diflist, ontology = "BP")
GOdata_mf <- get_GOdata(annotfile = go2proid, prolist = diflist, ontology = "MF")
GOdata_cc <- get_GOdata(annotfile = go2proid, prolist = diflist, ontology = "CC")
out_DAG(GOdata_bp,enrich_df,"BP",paste0(path,'/go'))
out_DAG(GOdata_mf,enrich_df,"MF",paste0(path,'/go'))
out_DAG(GOdata_cc,enrich_df,"CC",paste0(path,'/go'))
