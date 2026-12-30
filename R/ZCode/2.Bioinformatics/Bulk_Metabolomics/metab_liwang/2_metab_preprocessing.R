#metab_PreProcessing 
#数据预处理
#Data Type:
#          Concentrations 
#          Spectral bins	
#         *Peak intensity table
#Format:
#          samples in columns (unpaired)
libSources <- list.files("~/RCodes/CodeLib", recursive=TRUE, full.names=TRUE, pattern="\\.R$")
for(i in 1:length(libSources))
  source(libSources[i])

# 设置目录
data_home <- "~/Projects/Psoriasis_immue_response/IL-17/Data/"
res_home <- "~/Projects/Psoriasis_immue_response/IL-17/res/"
#setwd("/lustre/liuh")#MetaboAnalystR 图片会自动保存在默认的工作路径

library("MetaboAnalystR")
#Checking data content if passed.
mSet<-InitDataObjects("pktable", "stat", FALSE) #Concentrations 需要替换为"conc"
#读入预处理文件#samples in "rowu" #samples in "colu"
mSet<-Read.TextData(mSet, 
                    "/lustre/liuh/Projects/Psoriasis_immue_response/IL-17/Data/meta_tuozi_metaboan.csv", 
                    "colu", "disc")

#Data check
mSet<-SanityCheckData(mSet)
mSet<-ReplaceMin(mSet)
mSet<-ContainMissing(mSet)#检查是否有数据缺失

#列表默认位置/lustre/liuh


#Data Filtering 数据过滤_缺失值替换
mSet<-FilterVariable(mSet, "none", "F", 25)#none代表对数据不过滤
#mSet<-FilterVariable(mSet, "sd", "F", 25)#sd     
#mSet<-FilterVariable(mSet, "iqr", "F", 25)#iqr   Interquantile range (IQR)
# 25 means Filtering features if their RSDs are >25% in QC samples
#mSet<-FilterVariable(mSet, "mad", "F", 25)
#mSet<-FilterVariable(mSet, "rsd", "F", 25)
#mSet<-FilterVariable(mSet, "nrsd", "F", 25)
#mSet<-FilterVariable(mSet, "mean", "F", 25)
#mSet<-FilterVariable(mSet, "median", "F", 25)
#其中包含缺失值>50%删除；缺失值替换：最小值的一半;缺失值直接删除等，也可选择均值、中位数、kNN、随机森林的方法替换。

#数据标准化和归一化
mSet<-PreparePrenormData(mSet)
mSet<-Normalization(mSet, "NULL", 
                    "LogNorm", 
                    "ParetoNorm",    
                    ratio=FALSE, 
                    ratioNum=20)
#样本-代谢物含量矩阵
head(mSet$dataSet$norm)
write.table(mSet$dataSet$norm,file = paste0(data_home,"norm.csv"),sep=" " )
#mSet<-Normalization(mSet, 
#"NULL",         #Sample Normalization
#"LogNorm",      #Data transformation
#"ParetoNorm",   #Data scaling
#ratio=FALSE, 
#ratioNum=20)
#数据正态性的图
mSet<-PlotNormSummary(mSet, "norm_0_", "pdf", width=NA) #"norm_0_"代表图片名称
mSet<-PlotSampleNormSummary(mSet, "snorm_0_", "pdf", width=NA)

#Auto scaling：自动标度化，也叫UV scaling（univariate scaling，单变量标准化），
#也就是上一步中心化后除以该变量的标准差，也叫Z-score标准化；
#ParetoNorm 
#Pareto scaling：柏拉图标准化，一般写成Par标准化，与UV scaling的不同之处就是对标准差开根号。
#Range scaling: