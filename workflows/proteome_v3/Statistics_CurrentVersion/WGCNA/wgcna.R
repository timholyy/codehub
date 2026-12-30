library(WGCNA)
library(igraph)

args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
#setwd("/home/biogroup/jhyan/236")
options(stringsAsFactors = FALSE)
#需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}

wgcna_path <- createdir(paste0(getwd(), '/WGCNA'))
expr <- read.table('expression.txt', sep = '\t', header = TRUE, fill = TRUE, check.names = FALSE, stringsAsFactors = F)
#na_index <- is.na(expr)
#expr <- expr[rowSums(na_index)<0.7*ncol(expr),]
samples <- read.table("samples.txt", stringsAsFactors = F, header =  FALSE,sep = "\t")
rownames(expr) <- expr[, 1]
expr <- expr[, -1]
trait_form <- 0
if(file.exists('trait.txt')){
  file.copy('trait.txt', paste0(getwd(), '/WGCNA/trait.txt'))
  trait_form <- 1
}else{
  datTraits <- samples[, 2:3]
  names(datTraits) <- c("sample", "group")
  write.table(datTraits, paste0(wgcna_path, '/trait.txt'), sep = '\t', row.names = FALSE, col.names = FALSE, quote = FALSE, na = "")
}
enableWGCNAThreads(nThreads = 3)
type <- "unsigned"
# Setting model cutoff of R2, default：0.9
cex1 <- 0.9
#=======================================================================#
#判断是否有值(每组有三个值)
#判断是否大于一半有值
expr <- expr[apply(expr, 1, function(x){return(sum(!is.na(x))>length(x)*1/2)}),]

#判断是否有组别是全空的
pan <- function(x){
  rmnum <- apply(x, 1, function(da){return(sum(!is.na(da))<length(da)/2)})
  return(which(rmnum == TRUE))
}
#判断每组是不是都是空的
rnum <- c()
for(sam in levels(as.factor(samples[colnames(expr),3]))){
  samq <- expr[, filter(samples, V3 %in% sam)[,2]]  #样品定量值
  k <- pan(samq)
  rnum <- union(rnum, k)
}
print(rnum)
if(length(rnum) != 0)
  expr <- expr[-rnum,]
expr <- log2(expr)
res_expr <- data.frame(proteinid = rownames(expr), expr)
write.table(res_expr, file = paste0(wgcna_path, "/Protein.Expr.xls"), sep = "\t", col.names = T, row.names = F, quote = F)

expr <- as.data.frame(t(expr))
res_filtered_expr <- data.frame(proteinid = colnames(expr), t(expr))
write.table(res_filtered_expr, file = paste0(wgcna_path, "/Protein.Filtered.Expr.xls"), sep = "\t", 
            col.names = T, row.names = F, quote = F)
if (trait_form){
  # 如有性状数据，则读入性状数据(行：样本名，列：性状名，数目要于表达谱数据一致，名字也要一致)
  datTraits <- read.table(file = "trait.txt", sep = "\t", header = T, stringsAsFactors = F, row.names = 1, comment.char = "*")
  Traits <- datTraits
}else{
  # 如没有性状数据，则使用样本分组数据，读入样本分组数据（第一列：样本名，第二列：组名）  
  group_list <- factor(datTraits$group, levels = unique(datTraits$group))
  Traits <- model.matrix(~group_list+0)
  Traits <- as.data.frame(Traits)
  colnames(Traits) <- levels(group_list)
  rownames(Traits) <- datTraits$sample
}

match_traits <- match(row.names(expr), row.names(Traits))
Traits <- Traits[match_traits,]
res_trait <- data.frame(sampleid = rownames(Traits), Traits)
write.table(res_trait, file = paste0(wgcna_path, "/trait.xls"), sep = "\t", col.names = T, row.names = F, quote = F)
Module.path <- createdir(paste0(wgcna_path, "/Module"))
setwd(Module.path)
# Next we cluster the samples (in contrast to clustering genes that will come later) to see if there are any obvious outliers
sampleTree <- hclust(dist(expr), method = "average")
png(filename = "Sample_cluster.png", width = 40, height = 35, units = "cm", res = 300)   #原width = 20 height = 15
par(mar = c(2,5,5,2))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex = 0.9, cex.lab = 1.5,
     cex.axis = 1.2, cex.main = 1.2)
dev.off()
pdf("Sample_cluster.pdf", width = 20, height = 17)
par(mar = c(2,5,5,2))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex = 0.9, cex.lab = 1.5,
     cex.axis = 1.2, cex.main = 1.2)
dev.off()
# Choosing the soft-thresholding power: analysis of network topology
powers <- c(c(1:10), seq(from = 12, to=20, by=2))
sft <- pickSoftThreshold(expr, powerVector = powers, networkType = type, verbose = 5)
sft$powerEstimate

png(filename = "Scale_Free_Topology_Model_Fit.png", width = 22, height = 15, units = "cm", res = 300)
par(mfrow = c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=0.90,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()
pdf("Scale_Free_Topology_Model_Fit.pdf", width = 12, height = 8)
par(mfrow = c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=0.90,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()
# Choosing the WGCNA default soft-thresholding power
power <- sft$powerEstimate
if(is.na(power)){
  power <- sft$fitIndices[which((-sign(sft$fitIndices[,3])*sft$fitIndices[,2]) == max(-sign(sft$fitIndices[,3])*sft$fitIndices[,2])),1]
}
#power <- 18

#=======================================================================#

# One-step network construction and module detection
net <- blockwiseModules(expr, power = power, maxBlockSize = 7000,
                        networkType = type, minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        saveTOMs = TRUE, replaceMissingAdjacencies = TRUE,
                        saveTOMFileBase = "WGCNATOM",
                        verbose = 3)

table(net$colors)

mergedColors <- labels2colors(net$colors)

png(filename = "PlotModule.png",width = 18, height = 12, units = "cm", res = 300)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
pdf("PlotModule.pdf",width = 10, height = 6.5)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
moduleLabels <- net$colors
moduleColors <- labels2colors(net$colors)
table(moduleColors)
# Output4： Protein ID and expression with module information 
pro2module <- data.frame(proteinid = colnames(expr), module = moduleColors, t(expr))
write.table(pro2module, file = "Module.Protein.xls", sep = "\t", col.names = T, row.names = F, quote = F)

#=======================================================================#

# Quantifying module–trait associations
# calculate module Eigengenes in protein samples(ME矩阵)
MEs0 <- moduleEigengenes(expr, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)

# calculate the corrlation between ME matrix and trait matrix and cor-test
nGenes <- ncol(expr)
nSamples <- nrow(expr)
moduleTraitCor <- cor(MEs, Traits, use = "p")
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)

# Display correlation values within a heatmap plot
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)
png(filename = "Module-trait.relationships.png",width =35, height =30, units = "cm", res = 300)
par(mar = c(12, 8.5, 5, 4))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(Traits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off()
pdf("Module-trait.relationships.pdf",width =18, height =16)
par(mar = c(12, 8.5, 5, 4))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(Traits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off()
#=======================================================================#

# Calculate topological overlap anew
dissTOM = 1-TOMsimilarityFromExpr(expr, power = power, corType = "pearson")

# Transform dissTOM with a power to make moderately strong connections more visible in the heatmap
plotTOM = dissTOM^7

# Set diagonal to NA for a nicer plot
diag(plotTOM) = NA

# Cprotein the plot function
# png(filename = "ProteinNetwork_heatmap_plot.png" ,width =25, height = 20, units = "cm", res = 300)
# pdf("ProteinNetwork_heatmap_plot.pdf" ,width =13, height = 11)
# geneTree <- net$dendrograms[[1]]
# sizeGrWindow(9,9)
# TOMplot(plotTOM, geneTree, moduleColors, main = "Network heatmap plot, all proteins")
# dev.off()
# dev.off()

#======================Mudule_Enrichment Directory======================#

Module.Enrichment.path <- createdir(paste0(wgcna_path, "/Module_Enrichment"))
setwd(Module.Enrichment.path)
plyr::d_ply(pro2module, "module", function(x){
  folder <- as.character(x[1,2])
  dir.create(folder)
  setwd(folder)
  
  write.table(x["proteinid"], file = "diff_list.txt", col.names = F, row.names = F, quote = F)
  
  setwd("../")
})
setwd(wgcna_path)
if(ncol(MEs)<=3){
  print("The module is too small, So Eigengene.dendrogram.heatmap.png can not to be drawed!")
}else{
  # Just Module eigengene without trait
  png(filename = "Eigengene.dendrogram.heatmap.png", width =25, height = 25, units = "cm", res = 300)
  pdf("Eigengene.dendrogram.heatmap.pdf", width =15, height = 15)
  par(cex = 0.9)
  plotEigengeneNetworks(MEs, 
                        setLabels = "", 
                        #plotDendrograms = FALSE,
                        marDendro = c(0,8,1,2),
                        marHeatmap = c(8,8,1,2),
                        # plotDendrograms = FALSE,
                        xLabelsAngle = 90)
  dev.off()
  dev.off()
}

# Output5： Module Eigengenes in each sample
res_ME <- data.frame(sampleid = rownames(expr), MEs)
write.table(res_ME, file = "Module.Eigengenes.xls", sep = "\t", col.names = T, row.names = F, quote = F)

modNames <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(expr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
geneTraitSignificance <- as.data.frame(cor(expr, Traits, use = "p"))
geneTraitPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))

Protein.relationship.path <- createdir("Protein_relationship")

for(select_trait in colnames(Traits)){
  temp.path <- createdir(paste0("Protein_relationship/", select_trait))
  setwd(temp.path)
  trait_column <- match(select_trait, colnames(Traits))
  
  for(selet_module in modNames){
    module_column <- match(selet_module, modNames)
    
    # extract specified model genes
    moduleGenes = moduleColors == selet_module
    
    # Display the genes highy related with model and trait
    png(filename = paste0(selet_module, ".moduel.", "GS_vs_MM.png"), width =20, height = 15, units = "cm", res = 300)
    pdf(paste0(selet_module, ".moduel.", "GS_vs_MM.pdf"), width =12, height = 8)
    if (selet_module == "lightcyan"){
      col <- "cyan"
    }else{
      col <- selet_module
    }
    
    verboseScatterplot(abs(geneModuleMembership[moduleGenes, module_column]),
                       abs(geneTraitSignificance[moduleGenes, trait_column]),
                       xlab = paste("Module Membership in", selet_module, "module"),
                       ylab = paste("Protein significance for", select_trait),
                       main = paste("Module membership vs. protein significance\n"),
                       cex.main = 1, cex.lab = 1, cex.axis = 1, col = col)
    Scatterplot.data <- data.frame(GeneID = rownames(geneModuleMembership)[moduleGenes], 
                                   module = abs(geneModuleMembership[moduleGenes, module_column]),
                                   group = abs(geneTraitSignificance[moduleGenes, trait_column]), stringsAsFactors = FALSE)
    colnames(Scatterplot.data)[2:3] <- c(selet_module, select_trait)
    write.table(Scatterplot.data, file = paste0(selet_module, ".moduel.", "GS_vs_MM.xls"), quote = FALSE, sep = '\t', row.names = FALSE, col.names = TRUE)
    dev.off()
    dev.off()
  }
  setwd(wgcna_path)
}


# Output6： Proteins with GS and MM value
write.table(data.frame(proteinid = rownames(geneModuleMembership), geneModuleMembership), 
            file = "Protein_relationship/Protein_ModuleMembership.xls", sep = "\t", col.names = T, row.names = F, quote = F)
write.table(data.frame(proteinid = rownames(geneTraitSignificance), geneTraitSignificance), 
            file = "Protein_relationship/Protein_GeneSignificance.xls", sep = "\t", col.names = T, row.names = F, quote = F)

#=======================================================================#
#=====================Protein_ModulePlot Directory======================#

# Displaying module heatmap plot
for(selet_module in modNames){
  ME <- MEs[, paste("ME", selet_module, sep="")]
  plotMat_matrix <- t(scale(expr[, moduleColors==selet_module]))
  Protein.ModulePlot.path <- createdir("Protein_ModulePlot")
  setwd(Protein.ModulePlot.path)
  
  png(filename = paste0(selet_module, ".module.heatmap_barplot.png"), width =30, height = 25, units = "cm", res = 300)  #原width =20 height = 20
  pdf(paste0(selet_module, ".module.heatmap_barplot.pdf"), width =16, height = 12)
  par(mfrow=c(2,1), mar=c(0.3, 5.5, 5, 2))
  plotMat(plotMat_matrix,
          nrgcols = 30, 
          rlabels = F,
          rcols= selet_module, 
          clabels = colnames(plotMat_matrix), 
          main = "",
          cex.main = 1)
  
  par(mar=c(5, 4.2, 0, 0.7))
  barplot(ME, col=selet_module, 
          main="", cex.main=2,
          ylab="Eigenprotein expression",
          xlab=paste0(selet_module, " module"))
  
  dev.off()
  dev.off()
  setwd(wgcna_path)
}


#=======================================================================#
#====================Module_visualization Directory=====================#

# Exporting to Cytoscape
TOM <- TOMsimilarityFromExpr(expr, power = power, corType = "pearson")
probes <- names(expr)

Module.visualization.path <- createdir("Module_visualization")
setwd(Module.visualization.path)

for(selet_module in modNames){
  inModule <- is.finite(match(moduleColors, selet_module))
  modProbes <- probes[inModule]
  
  # Select the corresponding Topological Overlap
  modTOM <- TOM[inModule, inModule]
  dimnames(modTOM) = list(modProbes, modProbes)
  
  cyt = exportNetworkToCytoscape(modTOM,
                                 edgeFile = paste("CytoscapeInput-edges-", paste(selet_module, collapse="-"), ".txt", sep=""),
                                 # nodeFile = paste("CytoscapeInput-nodes-", paste(selet_module, collapse="-"), ".txt", sep=""),
                                 weighted = TRUE,
                                 threshold = 0.02,
                                 nodeNames = modProbes,
                                 # altNodeNames = modGenes,
                                 nodeAttr = moduleColors[inModule])
  data_pro <- graph.data.frame(cyt[[1]][,1:2])
  V(data_pro)$frame.color <- "#5C5C5C"
  V(data_pro)$shape <- "circle"
  d_pro <- igraph::degree(data_pro)
  V(data_pro)$size <- d_pro/max(d_pro)*4+3
  V(data_pro)$label.cex <- 0.2
  V(data_pro)$label.color <- "black"
  V(data_pro)$edge.color <- "black"
  V(data_pro)$color <- selet_module
  png(paste0(selet_module, "_ppi.png"),width = 48,height = 25,units = "cm",res = 400)
  par(mar=c(.1,.1,.1,.1))
  if(length(d_pro)>=1000){
    plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
  }else{
    plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
  }
  dev.off()
  pdf(file=paste0(selet_module, "_ppi.pdf"),width = 16, height=8)
  par(mar=c(.1,.1,.1,.1))
  if(length(d_pro)>=1000){
    plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
  }else{
    plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
  }
  dev.off()
}
