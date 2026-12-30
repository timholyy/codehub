# 数据降维
##ropls
libSources <- list.files("~/RCodes/CodeLib", recursive=TRUE, full.names=TRUE, pattern="\\.R$")
for(i in 1:length(libSources))
  source(libSources[i])

# 设置目录
data_home <- "~/Projects/Psoriasis_immue_response/IL-17/Data/"
res_home <- "~/Projects/Psoriasis_immue_response/IL-17/res/"
#setwd("/lustre/liuh")#MetaboAnalystR 图片会自动保存在默认的工作路径

library("MetaboAnalystR")
library("RJSONIO") #PCA_3D plot
library("ropls") #多元分析的R包
data_norm <- read.csv(paste0(data_home,"norm.csv"),sep=" ",header = T)
condition <- factor(c(rep("post", 28), rep("pre", 28)), levels = c("post","pre"))
condition
sampleMetadata<- data.frame(col.names = rownames(data_norm), condition)
sampleMetadata
###PCA
metabo_pca <- opls(data_norm)
metabo_pca
conditionFc <- sampleMetadata[, "condition"]
#plot_PCA
pdf(file = paste0(res_home,"PCA_metabo.pdf"))
plot(metabo_pca,
     typeVc = "x-score",
     parAsColFcVn = conditionFc)
dev.off()
###PLS_DA
metabo_plsda <- opls(data_norm, conditionFc)
#par(mfrow = c(1, 2))#解释
pdf(file = paste0(res_home,"PLSDA_metabo.pdf"))
plot(metabo_plsda, typeVc = 'x-score', 
     parAsColFcVn = sampleMetadata[, 'condition'])
dev.off()
#载荷图
pdf(file = paste0(res_home,"PLSDA_loading_metabo.pdf"))
plot(metabo_plsda, typeVc = 'x-loading')
dev.off()

###OPLS_DA
metabo_oplsda <- opls(data_norm, conditionFc,
                      predI = 1, orthoI = NA,permI=200)
pdf(file = paste0(res_home,"OPLSDA_metabo.pdf"))
plot(metabo_oplsda, typeVc = 'x-score', 
     parAsColFcVn = sampleMetadata[, 'condition'])
dev.off()
#载荷图
pdf(file = paste0(res_home,"OPLSDA_loading_metabo.pdf"))
plot(metabo_oplsda, typeVc = 'x-loading')
dev.off()