suppressMessages(library(GO.db))
suppressMessages(library(topGO))
suppressMessages(library(dplyr))


######################FUNCTION######################

GO2TERM <- function(ontology){
  term <- toTable(GOTERM)
  x <- term[term$Ontology == ontology, ]
  return(x)
}


GOID2ALL <- function(annotfile, ontology){
  goterm <- GO2TERM(ontology)
  
  go2pro <- filter(annotfile, go_id %in% goterm$go_id)[c(2,1)]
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
  
  go2ancestor <- filter(tb1, go_id %in% unique(go2pro$go_id) & ancestor != "all")
  
  tmp_go2pro <- inner_join(go2ancestor, go2pro, by = "go_id")
  names(tmp_go2pro)[2] <- "go_id"
  
  all_go2pro <- rbind(tmp_go2pro[,2:3], go2pro) %>% unique()
  
  return(all_go2pro)
}

get_GOdata <- function(annotfile, ontology, prolist){
  # goid2proid_df <- GOID2ALL(annotfile, ontology)
  
  pro2go <- split(annotfile[,1], annotfile[,2])
  pronames <- names(pro2go)
  
  pro <- factor(as.integer(pronames %in% prolist))
  names(pro) <- pronames
  
  GOdata <- new("topGOdata", allGenes = pro, ontology = ontology, 
                annot = annFUN.gene2GO, gene2GO = pro2go)
  
  return(GOdata)
  
}


###################DATA INPUT###################

#参数1：annot文件，参数2：diff_list.txt，参数3：Enrichment.txt

args <- commandArgs(T)
annot_file <- as.character(args[1])
# annot_file <- "P20180700498.annot"
DEG_file <- as.character(args[2])
# DEG_file <- "diff_list.txt"
enrich_file <- as.character(args[3])
# enrich_file <- "Enrichment.txt"

#################################Now Draw DAG graph####################################

annot <- read.table(file = annot_file, sep = "\t", header = F, stringsAsFactors = F, fill = T, quote = "")
annot <- annot[!grepl("^EC",annot[,2]),c(2,1)]
names(annot) <- c("go_id", "pro_id")

DEP <- read.table(file = DEG_file, sep = "\t", header = F, stringsAsFactors = F)
DEP_list <- DEP$V1

enrich <- read.table(file = enrich_file, sep = "\t", header = T, stringsAsFactors = F, quote = "")

bp2proid <- GOID2ALL(annotfile = annot, ontology = "BP")
mf2proid <- GOID2ALL(annotfile = annot, ontology = "MF")
cc2proid <- GOID2ALL(annotfile = annot, ontology = "CC")

path <- dirname(enrich_file)
setwd(path)
pwd <- getwd()

DAG_filepath <- paste0(pwd, "/DAG/")
if (dir.exists(DAG_filepath)) {
  setwd(DAG_filepath)
}else{
  dir.create(DAG_filepath)
  setwd(DAG_filepath)
}


#####BP####
GOdata_bp <- get_GOdata(annotfile = bp2proid, prolist = DEP_list, ontology = "BP")

DAG_bp <- filter(enrich, Category == "P")
pvalue <- as.numeric(DAG_bp[,13])
names(pvalue) <- DAG_bp[,1]

# output_png <- paste0(group, "_bp_DAG.png")
# output_pdf <- paste0(group, "_bp_DAG.pdf")

cutoff_pvalue <- sum(pvalue < 0.05)
if (cutoff_pvalue > 10){
  png(filename = "bp_DAG.png", width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata_bp, pvalue, firstSigNodes = 10, useInfo = 'all')
  dev.off()
  
  pdf(file = "bp_DAG.pdf", width = 16, height = 10)
  showSigOfNodes(GOdata_bp, pvalue, firstSigNodes = 10, useInfo = 'all')
  dev.off()
}else if (cutoff_pvalue > 0){
  png(filename = "bp_DAG.png", width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata_bp, pvalue, firstSigNodes = cutoff_pvalue, useInfo = 'all')
  dev.off()
  
  pdf(file = "bp_DAG.pdf", width = 16, height = 10)
  showSigOfNodes(GOdata_bp, pvalue, firstSigNodes = cutoff_pvalue, useInfo = 'all')
  dev.off()
}


#####MF####
GOdata_mf <- get_GOdata(annotfile = mf2proid, prolist = DEP_list, ontology = "MF")

DAG_mf <- filter(enrich, Category == "F")
pvalue <- as.numeric(DAG_mf[,13])
names(pvalue) <- DAG_mf[,1]

# output_png <- paste0(group, "_mf_DAG.png")
# output_pdf <- paste0(group, "_mf_DAG.pdf")

cutoff_pvalue <- sum(pvalue < 0.05)
if (cutoff_pvalue > 10){
  png(filename = "mf_DAG.png", width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = 10, useInfo = 'all')
  dev.off()
  
  pdf(file = "mf_DAG.pdf", width = 16, height = 10)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = 10, useInfo = 'all')
  dev.off()
}else if (cutoff_pvalue > 0){
  png(filename = "mf_DAG.png", width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = cutoff_pvalue, useInfo = 'all')
  dev.off()
  
  pdf(file = "mf_DAG.pdf", width = 16, height = 10)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = cutoff_pvalue, useInfo = 'all')
  dev.off()
}


#####CC####
GOdata_mf <- get_GOdata(annotfile = cc2proid, prolist = DEP_list, ontology = "CC")

DAG_cc <- filter(enrich, Category == "C")
pvalue <- as.numeric(DAG_cc[,13])
names(pvalue) <- DAG_cc[,1]

# output_png <- paste0(group, "_cc_DAG.png")
# output_pdf <- paste0(group, "_cc_DAG.pdf")

cutoff_pvalue <- sum(pvalue < 0.05)
if (cutoff_pvalue > 10){
  png(filename = "cc_DAG.png", width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = 10, useInfo = 'all')
  dev.off()
  
  pdf(file = "cc_DAG.pdf", width = 16, height = 10)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = 10, useInfo = 'all')
  dev.off()
}else if (cutoff_pvalue > 0){
  png(filename = "cc_DAG.png", width = 40, height = 24, units = "cm", res = 600)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = cutoff_pvalue, useInfo = 'all')
  dev.off()
  
  pdf(file = "cc_DAG.pdf", width = 16, height = 10)
  showSigOfNodes(GOdata_mf, pvalue, firstSigNodes = cutoff_pvalue, useInfo = 'all')
  dev.off()
}
