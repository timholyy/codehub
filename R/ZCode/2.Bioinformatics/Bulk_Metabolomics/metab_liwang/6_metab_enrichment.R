libSources <- list.files("~/RCodes/CodeLib", recursive=TRUE, full.names=TRUE, pattern="\\.R$")
for(i in 1:length(libSources))
  source(libSources[i])

# 设置目录
data_home <- "~/Projects/Psoriasis_immue_response/IL-17/Data/"
res_home <- "~/Projects/Psoriasis_immue_response/IL-17/res/"
#setwd("/lustre/liuh")#MetaboAnalystR 图片会自动保存在默认的工作路径

library("MetaboAnalystR")
library("ggplot2")
#***metab_pathway************************************************************
# Create mSetObj for storing objects created during your analysis
mSet<-InitDataObjects("conc", "pathora", FALSE)
kegg_ID <- read.csv(file =paste0(data_home,"query_results_KEGG.csv"),header = T)
cmpd.vec<-as.vector(kegg_ID$x)
#Save compound name for mapping
mSet<-Setup.MapData(mSet, cmpd.vec)
mSet<-CrossReferencing(mSet, "kegg")
#Creates the mapping result table
mSet<-CreateMappingResultTable(mSet)
mSet<-SetKEGG.PathLib(mSet, "hsa", "current")
# Set the metabolite filter
# Default set to false
mSet<-SetMetabolomeFilter(mSet, F)
mSet<-CalculateOraScore(mSet, "rbc", "hyperg")
mSet<-PlotPathSummary(mSet, T, "path_view_0_", "pdf", width=NA)

#***metab_enrich************************************************************
mSet<-InitDataObjects("conc", "msetora", FALSE)
#kegg_ID <- read.csv(file =paste0(data_home,"query_results_KEGG.csv"),header = T)
#cmpd.vec<-as.vector(kegg_ID$x)
#mSet<-Setup.MapData(mSet, cmpd.vec)
#mSet<-CrossReferencing(mSet, "kegg")
#mSet<-CreateMappingResultTable(mSet)
#mSet<-SetMetabolomeFilter(mSet, F)

mSet<-SetCurrentMsetLib(mSet, "kegg_pathway", 2)
mSet<-CalculateHyperScore(mSet)
mSet<-PlotORA(mSet, "ora_0_", "net", "pdf",  width=NA)
mSet<-PlotEnrichDotPlot(mSet, "ora", "ora_dot_0_", "pdf", width=NA)
#dotplot
#输入文件需要四列信息
#Term: pathway或名称
#Ratio: 代谢物比例
#Count: 富集数目
#FDR: 矫正pֵ
gofun <- read.csv(file=paste0(data_home,"msea_ora_result.csv"))
names(gofun)[1] <- 'Term'
#排序
labels=gofun[order(gofun$Ratio),"Term"]
gofun$Term = factor(gofun$Term,levels=labels)

outFile="/lustre/liuh/Projects/Psoriasis_immue_response/IL-17/res/dotenrich_meta.pdf" 
#绘制
p = ggplot(gofun,aes(Ratio, Term)) + 
  geom_point(aes(size=Count, color=FDR))
p1 = p + 
  scale_colour_gradient(low="red",high="blue") + 
  labs(color="FDR",size="Count",x="Enrichment Ratio")+
  theme(axis.text.x=element_text(color="black", size=10),axis.text.y=element_text(color="black", size=10)) + 
  theme_bw()
ggsave(outFile, width=7, height=7)      #保存