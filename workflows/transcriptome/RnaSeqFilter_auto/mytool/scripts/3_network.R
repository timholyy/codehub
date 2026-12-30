
argv = commandArgs(TRUE)
#argv=c("power_choose(6)")
power_choose=as.numeric(argv[1])
print(power_choose)
#power_choose=8
# The following setting is important, do not omit.
options(stringsAsFactors = FALSE);
lnames = load(file = "01-dataInput.RData");
library(WGCNA)
#,lib.loc="/home/R05/R/x86_64-redhat-linux-gnu-library/3.3/")


#最终选择无尺度拓扑拟合曲线中，标准线以上的最低值，power=9

#-------------------------------------------------------------------------------------
#
#  Code chunk 3
# 构建网络，识别模块
#-------------------------------------------------------------------------------------


net = blockwiseModules(datExpr, power = power_choose,
                       TOMType = "unsigned", minModuleSize = 30,
                       reassignThreshold = 0, mergeCutHeight = 0.25,
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase = "femaleMouseTOM", 
                       verbose = 3)


#-------------------------------------------------------------------------------------
#
#  Code chunk 4
# 网络图和模块图
#-------------------------------------------------------------------------------------


# open a graphics window
pdf("3_modul_network.pdf", width = 12, height = 9)
#sizeGrWindow(12, 9)
# Convert labels to colors for plotting
mergedColors = labels2colors(net$colors)
# Plot the dendrogram and the module colors underneath
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()


#=====================================================================================
#
#  Code chunk 5
# 数据保存
#=====================================================================================


moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
MEs = net$MEs;
geneTree = net$dendrograms[[1]];
save(MEs, moduleLabels, moduleColors, geneTree, 
     file = "02-networkConstruction-auto.RData")


