argv = commandArgs(TRUE)
options(stringsAsFactors = FALSE);

# #=====================================================================================
# #
# # (1) InputData
# #
# #=====================================================================================
exp=argv[1]
sample=argv[2]
if(length(argv)==3){h_cut=argv[3]}

sample_data=read.table(sample,head=T)

#-------------------------------------------------------------------------------------
#
#  Code chunk 1
# 读取表达量数据，并查看样本名称和数量，基因数量
#
#-------------------------------------------------------------------------------------
library(WGCNA);


# The following setting is important, do not omit.
options(stringsAsFactors = FALSE);
#Read in the female liver data set
femData = read.table(exp,head=T,row.names=1);
name=read.table(exp,nrow=1,head=F)
name=t(name[1,c(2:dim(name)[2])])
colnames(femData)=name
# Take a quick look at what is in the data set:
dim(femData);
names(femData);
#173,148

femData=femData[order(apply(femData,1,mad), decreasing = T)[1:5000],]
dim(femData)
#-------------------------------------------------------------------------------------
#
#  Code chunk 2
#  转换数据：样本为行，基因为列
#
#-------------------------------------------------------------------------------------

datExpr0 = as.data.frame(t(femData[, sample_data[,2]]));

#-------------------------------------------------------------------------------------
#
#  Code chunk 3
#　检查数据中过度缺少数值的基因，以及异常样本
# 　该过滤过程需要迭代进行
#
#-------------------------------------------------------------------------------------

#verbose重复度水平，０不变，越高的值，结果越冗余
gsg = goodSamplesGenes(datExpr0, verbose = 3);
gsg$allOK


#-------------------------------------------------------------------------------------
#
#  Code chunk 4
#  若不符合筛选标准，则进行再次筛选
#-------------------------------------------------------------------------------------



if (!gsg$allOK)
{
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0) 
     printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0) 
     printFlush(paste("Removing samples:", paste(rownames(datExpr0)[!gsg$goodSamples], collapse = ", ")));
  # Remove the offending genes and samples from the data:
  datExpr0 = datExpr0[gsg$goodSamples, gsg$goodGenes]
}
dim(datExpr0)
#151,375
#-------------------------------------------------------------------------------------
#
#  Code chunk 5
# 先进性样本聚类分析，并画出树状图，最后面是基因聚类分析
#-------------------------------------------------------------------------------------


sampleTree = hclust(dist(datExpr0), method = "average");
if(length(argv)==2){h_cut=1+max(sampleTree$height)}
#===============  End =================
#根据样本聚类结果查看是否有异常样本，选择 height-cut，聚类图的高度
# h_cut=
 
#-------------------------------------------------------------------------------------
#
#  Code chunk 6
#  在聚类树状图上划线
#
#-------------------------------------------------------------------------------------


# Plot a line to show the cut
#
# Determine cluster under the line
clust = cutreeStatic(sampleTree, cutHeight = h_cut, minSize = 2)
table(clust)
# clust 1 contains the samples we want to keep.
keepSamples = (clust==1)
datExpr = datExpr0[keepSamples, ]
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)
nGenes
nSamples



#-------------------------------------------------------------------------------------
#
#  Code chunk 7
# 样本的性状特征
#-------------------------------------------------------------------------------------

traitData=data.frame(sample_data)
allTraits=data.frame(sample=traitData[,2],group=traitData[,1],traitData[,3:length(traitData)])

# Form a data frame analogous to expression data that will hold the clinical traits.

femaleSamples = rownames(datExpr);
traitRows = match(femaleSamples, allTraits$sample);
datTraits=data.frame(Group=as.numeric( as.factor(allTraits$group)),allTraits[3:length(allTraits)])
rownames(datTraits) = allTraits[traitRows,1];
collectGarbage();


#-------------------------------------------------------------------------------------
#
#  Code chunk 8
# 对样本进行重新聚类分析
#-------------------------------------------------------------------------------------


# Re-cluster samples
sampleTree2 = hclust(dist(datExpr), method = "average")
# Convert traits to a color representation: white means low, red means high, grey means missing entry
traitColors = numbers2colors(datTraits, signed = FALSE);
# Plot the sample dendrogram and the colors underneath.
pdf(file = "1_sample_Clustering_Group.pdf", width = 12, height = 9);
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(datTraits), 
                    main = "Sample dendrogram and trait heatmap")

dev.off()
png(file = "1_sample_Clustering_Group.png", width = 1600, height = 1200);
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(datTraits), 
                    main = "Sample dendrogram and trait heatmap")

dev.off()
#-------------------------------------------------------------------------------------
#
#  Code chunk 9
# # 数据保存
#-------------------------------------------------------------------------------------
save(datExpr, datTraits, file = "01-dataInput.RData")


