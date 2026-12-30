
# #-------------------------------------------------------------------------------------
# #
# # (2) Network Construct--auto
# #
# #-------------------------------------------------------------------------------------
# 加载上一步运算数据
lnames = load(file = "01-dataInput.RData");

library(WGCNA)
# The following setting is important, do not omit.
options(stringsAsFactors = FALSE);

#-------------------------------------------------------------------------------------
#
#  Code chunk 2
# 阈值power选择
# 
# Choosing the soft-thresholding power: analysis of network topology
# 构建基因权重网络，需要选择power β值，使得他们的共表达相似性达到一定水平。作者基于近似无尺度网络标准，选择power软阈值
# 这里使用pickSoftThreshold 函数进行网络分析，帮助用户筛选合适的软阈值
# 
#-------------------------------------------------------------------------------------

# Choose a set of soft-thresholding powers 
#设置power β 阈值
powers = c(c(1:30))
# Call the network topology analysis function
#建立网络拓扑分析函数
sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)
# Plot the results:
pdf("2_pickSoftThreshold_Power.pdf", width = 9, height = 5)
#sizeGrWindow(9, 5)
par(mfrow = c(1,2));
cex1 = 0.6;
# Scale-free topology fit index as a function of the soft-thresholding power
# 无尺度拓扑拟合
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red");
# this line corresponds to using an R^2 cut-off of h
abline(h=0.90,col="red")

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()



