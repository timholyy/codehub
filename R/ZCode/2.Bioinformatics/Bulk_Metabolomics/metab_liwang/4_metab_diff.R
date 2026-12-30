libSources <- list.files("~/RCodes/CodeLib", recursive=TRUE, full.names=TRUE, pattern="\\.R$")
for(i in 1:length(libSources))
  source(libSources[i])

# 设置目录
data_home <- "~/Projects/Psoriasis_immue_response/IL-17/Data/"
res_home <- "~/Projects/Psoriasis_immue_response/IL-17/res/"
#setwd("/lustre/liuh")#MetaboAnalystR 图片会自动保存在默认的工作路径

library("MetaboAnalystR")
library(VennDiagram)
###t test
mSet_t<-Ttests.Anal(mSet, F, 0.05, FALSE, TRUE, "fdr",  all_results = T)
#mSet<-Ttests.Anal(mSet, F, 0.05, FALSE, TRUE, "raw", FALSE) 
#FDR<0.05
#提取差异代谢物matrix
mSet$analSet$tt$sig.mat
#write.table(mSet$analSet$tt$sig.mat,file=paste0(data_home,"metabo_pvalue.csv"))
t.test_all<- read.csv(file = paste0(data_home,"t_test_all.csv"))
names(t.test_all)[1] <- 'Compound_ID'
#FC
mSet<-FC.Anal(mSet, 1, 0, FALSE)  #FC=1.5 0 for group 1 minus group 2, and 1 for group 1 minus group 2
#mSet$analSet$fc$sig.mat
#write.table(mSet$analSet$fc$sig.mat,file=paste0(data_home,"metabo_fc.csv"))
fc_all <- read.csv(file=paste0(data_home,"metabo_fc.csv"),sep = " ",header = T)
#基于FC和P值的差异代谢物火山图
vol_meta <- merge(t.test_all,fc_all,by.x="Compound_ID",by.y="row.names",all=T)
write.csv(vol_meta,file=paste0(data_home,"vol_meta.csv"))
output_tmp <- (file=paste0(data_home,"volcano_plot.pdf"))
names(vol_meta)[7] <- "logFC"
names(vol_meta)[5] <- "adj.P.Val"
rownames(vol_meta)<-vol_meta[,1]
res_plot <- volcano_plot(input=vol_meta, output=output_tmp, log2fc_cutoff=1, pval_cutoff=NA, title=NULL,
                         padj_cutoff=0.05, genes_highlight=NULL, color_map=c(Down="blue", Not="grey", Up="red"), 
                         width=7,height=7, dpi=300, device="pdf")
dev.off()

#VIP值
vipVn <- getVipVn(metabo_oplsda)
vipVn_select <- vipVn[vipVn > 1]    #筛选VIP>1的diff_metabo
#vipVn_select <- vipVn_select[order(vipVn, decreasing = TRUE), ]
vipVn_select <- as.matrix(vipVn_select)
vipVn_select <- vipVn_select[order(vipVn_select[,1], decreasing = TRUE), ]
vipVn_select <- as.matrix(vipVn_select)
head(vipVn_select)
#保存结果
write.csv(vipVn_select,file=paste0(data_home,"metabo_vip.csv"))

#提取vip 和pvalue
metabo_vip <- read.csv(paste0(data_home,"metabo_vip.csv"),header = T)
metabo_pvalue <- read.csv(paste0(data_home,"metabo_pvalue.csv"),sep=" " ,header = T)
metabo_pvalue[,1] <- rownames(metabo_pvalue)
vip <- as.vector(metabo_vip[,1])
pvalue <- as.vector(metabo_pvalue[,1])
#venn_list
venn.plot <- venn.diagram(list(vip = vip,FDR = pvalue), filename=NULL,col="transparent", fill=c("dodgerblue","red"), cex=1.5, fontface="bold", cat.cex=1.5, cat.dist=0.07)
if(!is.null(fileName)){
  pdf(file = paste0(res_home,"Venn_diffmetabo.pdf"))
  grid.draw(venn.plot)
  dev.off()
}
return(venn.plot)
#保存交集代谢物
intersectmetas <- Reduce(intersect,list(vip = vip,FDR = pvalue))
intersectmetas <- as.data.frame(intersectmetas,ncol=1,byrow=F)
colnames(intersectmetas) <- 'Compound_ID'
write.table(intersectmetas,file=paste0(data_home,"diff_metabo.csv"),sep="\t",quote=F,col.names=F,row.names=F)
#代谢物ID to name
Metadata_name <- read.csv(file = paste0(data_home,"meta_name.csv"))
Metadata_name <- Metadata_name[,1:2]
diff_meta<-merge(intersectmetas,Metadata_name,by = 'Compound_ID',all.x = T)
#保存结果
write.csv(diff_meta,file=paste0(res_home,"diff_meta.csv"))


