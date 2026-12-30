library(WGCNA)
library(stringr)
argv = commandArgs(TRUE)
power_choose=as.numeric(argv[1])

#-------------------------------------------------------------------------------------
#
#  Code chunk 2
# 第一个可视化方法是热图，每行每列都表示一个基因，
# 热图描绘了基因间的连接度和拓扑覆盖，浅颜色低连接度，深颜色表示高连接度
# 热图周围标注了树状图和模块颜色
# 下面的代码需要上一步采用single_block方法（即antomatic或step-by-step流程）构建的网络结构，如果采用的block-wise下面的代码需要修改
#-------------------------------------------------------------------------------------
# Load the expression and trait data saved in the first part
lnames = load(file = "01-dataInput.RData");
#The variable lnames contains the names of loaded variables.
lnames
# Load network data saved in the second part.
lnames = load(file = "02-networkConstruction-auto.RData");


# Calculate topological overlap anew: this could be done more efficiently by saving the TOM
# calculated during module detection, but let us do it again here.
dissTOM = 1-TOMsimilarityFromExpr(datExpr, power = power_choose);
# Transform dissTOM with a power to make moderately strong connections more visible in the heatmap
plotTOM = dissTOM^7;
# Set diagonal to NA for a nicer plot
diag(plotTOM) = NA;
# Call the plot function
#pdf("5_heatmap.pdf", width = 9, height = 9)
#sizeGrWindow(9,9)
#TOMplot(plotTOM, geneTree, moduleColors, main = "Network heatmap plot, all genes")
#dev.off()




#=====================================================================================
#
#  Code chunk 3
# 画热图比较耗时，我们可以限制基因数量加快速度，但是这样基因子集的树状图阈所有基因的树状有些差异，
#=====================================================================================


nSelect = length(geneTree[[3]]) #将基因数量减少至length(geneTree[[3]])个
if(nSelect>10000){nSelect=10000}

# For reproducibility, we set the random seed
set.seed(10);
select = sample(1:(dim(dissTOM)[1]), size = nSelect);
selectTOM = dissTOM[select, select];
# There's no simple way of restricting a clustering tree to a subset of genes, so we must re-cluster.
selectTree = hclust(as.dist(selectTOM), method = "average")
selectColors = moduleColors[select];
# Taking the dissimilarity to a power, say 10, makes the plot more informative by effectively changing 
# the color palette; setting the diagonal to NA also improves the clarity of the plot
plotDiss = selectTOM^7;
diag(plotDiss) = NA;

# Open a graphical window
png("5_heatmap_select.png")
TOMplot(plotDiss, selectTree, selectColors, main = "Network heatmap plot, selected genes")
#ggsave("5_heatmap_select.png", width = 9, height = 9)
dev.off()

pdf("5_heatmap_select.pdf", width = 9, height = 9)
#sizeGrWindow(9,9)
TOMplot(plotDiss, selectTree, selectColors, main = "Network heatmap plot, selected genes")
dev.off()



#=====================================================================================
#
#  Code chunk 4
# 研究模块之间的关系，可以使用特征基因作为代表，通过特征基因相关性计算模块相似性，
#  plotEigengeneNetwork函数产生特征基因的网络图，加上临床特征，可以更好的观察他们之间的关系
#=====================================================================================


# Recalculate module eigengenes
MEs = moduleEigengenes(datExpr, moduleColors)$eigengenes
# Isolate weight from the clinical traits


E3HFD = data.frame(datTraits$E3HFD);
E3SD = data.frame(datTraits$E3SD);
E4HFD = data.frame(datTraits$E4HFD);
KOE3HFD = data.frame(datTraits$KOE3HFD);
KOE3SD = data.frame(datTraits$KOE3SD);
KOE4HFD = data.frame(datTraits$KOE4HFD);
KOE4SD = data.frame(datTraits$KOE4SD);
print(datTraits[,"E3HFD"])
quit()

names(E3HFD) = c("E3HFD")
names(E3SD) = c("E3SD")
names(E4HFD) = c("E4HFD")
names(KOE3HFD) = c("KOE3HFD")
names(KOE3SD) = c("KOE3SD")
names(KOE4HFD) = c("KOE4HFD")
names(KOE4SD) = c("KOE4SD")

# Add the weight to existing module eigengenes
MET = orderMEs(cbind(MEs,E3HFD, E3SD, E4HFD, KOE3HFD, KOE3SD, KOE4HFD, KOE4SD))
# Plot the relationships among the eigengenes and the trait
pdf("6_eigengenes_trait.pdf",width = 5, height = 7.5)
#sizeGrWindow(5,7.5);
par(cex = 0.4)
plotEigengeneNetworks(MET, "", marDendro = c(0,4,1,2), marHeatmap = c(6,6,2,2), cex.lab = 1, xLabelsAngle
= 90)
dev.off()

write.table(MET,"MET.txt",col.names=T,row.names=F,quote=F,sep="\t")



#=====================================================================================
#
#  Code chunk 5
# 分开画特征基因和性状的树状图和热图
#=====================================================================================


# Plot the dendrogram
pdf("6_eigengenes_trait_seprate.pdf",width = 6, height = 6)
sizeGrWindow(6,6);
par(cex = 0.4)
plotEigengeneNetworks(MET, "Eigengene dendrogram", marDendro = c(0,4,2,0),
                      plotHeatmaps = FALSE)
# Plot the heatmap matrix (note: this plot will overwrite the dendrogram plot)
par(cex = 1.0)
plotEigengeneNetworks(MET, "Eigengene adjacency heatmap", marHeatmap = c(4,4,2,2),
                      plotDendrograms = FALSE, xLabelsAngle = 90)
dev.off()

save(dissTOM, file = "03-dissTOM.RData")

traitData <- read.table("4_sample", sep='\t', header=T, row.names=1,
                          check.names=FALSE,comment='',quote="")
dataExpr <- read.table("Expression.xls", sep='\t', header=T, row.names=1,
                          check.names=FALSE,comment='',quote="")
sampleName = colnames(dataExpr)
traitData = traitData[match(sampleName, rownames(traitData)), ]
MEs_col = MEs
#colnames(MEs_col) = paste0("ME", labels2colors(
#  as.numeric(str_replace_all(colnames(MEs),"ME",""))))
MEs_col = orderMEs(MEs_col)
head(MEs_col)
head(traitData)
modTraitCor = cor(MEs_col, traitData, use = "p")
modTraitP = corPvalueStudent(modTraitCor, 18)
textMatrix = paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
dim(textMatrix) = dim(modTraitCor)

pdf("6_selct.pdf",width = 6, height = 6)
labeledHeatmap(Matrix = modTraitCor, xLabels = colnames(traitData),
               yLabels = colnames(MEs_col),
               cex.lab = 0.5,
               ySymbols = colnames(MEs_col), colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix, setStdMargins = FALSE,
               cex.text = 0.5, zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off()

save(modTraitCor, file = "03-modTraitCor.RData")
