library(clusterProfiler)
library(enrichplot)
library(RColorBrewer)
library(openxlsx)
library(stringr)


scGSEA_func <-function(stat_dat,species,OrgDb_database){
  
  stat_dat <- stat_dat[stat_dat[,ncol(stat_dat)]<0.05,]
  
  GSEA_input <- log2(stat_dat[,ncol(stat_dat)-1])
  names(GSEA_input) = str_split_fixed(stat_dat[,1],";",n=2)[,1]
  GSEA_input = sort(GSEA_input, decreasing = TRUE)
  
  GSEA_GO <- gseGO(GSEA_input, OrgDb = OrgDb_database,keyType="UNIPROT", pvalueCutoff = 0.9)
  GSEA_KEGG <- gseKEGG(GSEA_input, organism = species, keyType="uniprot",pvalueCutoff = 1)
  
  if (!dir.exists("GSEA")){
    dir.create("GSEA")
  }
  if (!dir.exists("GSEA/GSEA_GO")){
    dir.create("GSEA/GSEA_GO")
  }
  if (!dir.exists("GSEA/GSEA_KEGG")){
    dir.create("GSEA/GSEA_KEGG")
  }
  go <- GSEA_GO@result
  go <- GSEA_GO@result[which(GSEA_GO@result$pvalue <0.05),]
  write.xlsx(go,"./GSEA/GSEA_GO.xlsx")
  kegg <- GSEA_KEGG@result
  write.xlsx(kegg,"./GSEA/GSEA_KEGG.xlsx")
  save(GSEA_GO, GSEA_KEGG, file = "GSEA.RData")
  
  
  
}


##run

OrgDb_database <- "org.Hs.eg.db"
species<-"hsa"
file="附件3_蛋白质定量和差异分析列表.xlsx"

if(file.exists("groupvs.txt")){
  
  ########GESA
  groupVs <- as.vector(read.table('groupvs.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)[,1]) 
  ori_path<-getwd()
  
  for (vs in groupVs) {
    difPath<- paste0(ori_path, "/",vs)
    dir.create(difPath)
    sheet<-paste0(vs,"显著性差异分析")
    stat_dat <- read.xlsx(file,sheet = sheet)
    setwd(difPath)
    scGSEA_func(stat_dat,species,OrgDb_database)
    setwd(ori_path)
  }
}