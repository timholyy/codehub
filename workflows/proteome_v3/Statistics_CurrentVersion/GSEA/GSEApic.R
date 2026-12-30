library(clusterProfiler)
library(enrichplot)
library(RColorBrewer)
library(openxlsx)
library(stringr)
library(ggplot2)


scGSEA_func <-function(stat_dat,species,OrgDb_database){
  
  load(file =  "GSEA.RData")
  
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
  kegg <- GSEA_KEGG@result

  
  if(nrow(go)>1){
    
    p<-dotplot(GSEA_GO,showCategory=10)#+labs(title = "Enriched GO Terms")
    ggsave(filename = paste0("./GSEA/","GSEA_go_dotplot.pdf"),p,width = 8,height = 8)
    ##gsea图
    for (i in 1:nrow(go)) {
      
      p <- gseaplot2(GSEA_GO,go$ID[i],title = go$Description[i],pvalue_table = TRUE)
      ggsave(filename = paste0("./GSEA/GSEA_GO/",gsub(":","",go$ID[i]),".pdf"),p,width = 8,height = 5)
      ggsave(filename = paste0("./GSEA/GSEA_GO/",gsub(":","",go$ID[i]),".png"),p,width = 16,height = 10)
      
    }
    
    ##柱形图
    result <- go[which(go$pvalue <0.05),]
    p_data <- result[,c(2,5)]
    p_data <-p_data[order(p_data$NES,decreasing = T),]
    if(nrow(p_data)>20){
      p_data <- p_data[c(1:10,(nrow(p_data)-9):nrow(p_data)),]
    }
    p_data$updown[p_data$NES >0] <- "#D95F02"
    p_data$updown[p_data$NES <0] <- "#1B9E77"
    
    p_data$Description <- factor(p_data$Description,levels = p_data$Description)
    p <- ggplot(p_data,aes(x=Description,y=NES))+
      geom_bar(stat="identity",fill=p_data$updown,width = 0.7)+
      theme_bw() +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.line.x = element_line(size = 0.5),
        axis.line.y = element_line(size = 0.5),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 12),
        axis.title.x=element_text(size = 13,vjust = -1), 
        strip.text = element_text(size = 12),
        axis.title.y=element_text(size = 20),
        #plot.margin = unit(c(1.5,2,1.5,2),"lines"),
      ) +
      coord_flip()
    pdf(file=paste0("./GSEA/","GSEA_go_barplot.pdf"),width=10,height=7)
    print(p)
    dev.off()
    
    
  }
  
  if(nrow(kegg)>=1){
    
    p<-dotplot(GSEA_KEGG,showCategory=10)#+labs(title = "Enriched KEGG Terms")
    ggsave(filename = paste0("./GSEA/","GSEA_kegg_dotplot.pdf"),p,width = 8,height = 8)
    
    ##gsea图
    for (i in 1:nrow(kegg)) {
      
      p <- gseaplot2(GSEA_KEGG,kegg$ID[i],title = kegg$Description[i],pvalue_table = TRUE)
      ggsave(filename = paste0("./GSEA/GSEA_KEGG/",kegg$ID[i],".pdf"),p,width = 8,height = 5)
      ggsave(filename = paste0("./GSEA/GSEA_KEGG/",kegg$ID[i],".png"),p,width = 16,height = 10)
      
    }
    
    ##柱形图
    result <- kegg[which(kegg$pvalue <0.05),]
    p_data <- result[,c(2,5)]
    p_data <-p_data[order(p_data$NES,decreasing = T),]
    if(nrow(p_data) > 20){
      p_data <- p_data[c(1:10,(nrow(p_data)-9):nrow(p_data)),]
    }
    p_data$updown[p_data$NES >0] <- "#D95F02"
    p_data$updown[p_data$NES <0] <- "#1B9E77"
    
    p_data$Description <- factor(p_data$Description,levels = p_data$Description)
    p <- ggplot(p_data,aes(x=Description,y=NES))+
      geom_bar(stat="identity",fill=p_data$updown,width = 0.7)+
      theme_bw() +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.line.x = element_line(size = 0.5),
        axis.line.y = element_line(size = 0.5),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 12),
        axis.title.x=element_text(size = 13,vjust = -1), 
        strip.text = element_text(size = 12),
        axis.title.y=element_text(size = 20),
        #plot.margin = unit(c(1.5,2,1.5,2),"lines"),
      ) +
      coord_flip()
    pdf(file=paste0("./GSEA/","GSEA_kegg_barplot.pdf"),width=10,height=7)
    print(p)
    dev.off()
    
  }
  
  
  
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