library(Seurat)
library(tidyverse)
library(cowplot)
library(patchwork)
library(WGCNA)
library(hdWGCNA)
library(optparse)
theme_set(theme_cowplot())
set.seed(12345)
enableWGCNAThreads(nThreads = 8)
library(ggplot2)

print("debug:zhong.chen@personalbio.cn")
option_list <- list(
  make_option(c('-r','--rds'),help="the path of rds"),
  make_option(c('-i','--idents'),help="celltype or seurat_clusters",default = "celltype"),
  make_option(c('-u','--use_cluster'),help="use_cluster, 多个则用,分隔"),
  make_option(c('-k','--kvalue'),help="kvalue ",default = "25"),
  make_option(c('-g','--soft_power'),help="soft_power",default = "auto"),
  make_option(c('-o','--outdir'),help="outdir",default = "./result")
)
opt <- parse_args(OptionParser(option_list=option_list))

rds = opt$rds
idents = opt$idents
use_cluster = opt$use_cluster
use_cluster <- unlist(strsplit(use_cluster,split = ","))
kvalue = opt$kvalue
soft_power = opt$soft_power
outdir = opt$outdir

dir.create(outdir)
kvalue <- as.numeric(kvalue)


seurat_obj <- readRDS(rds)
p <- DimPlot(seurat_obj, group.by = idents,reduction="umap", label = T) + umap_theme() + NoLegend()
ggsave(paste0(outdir,"/umap.png"),p)
ggsave(paste0(outdir,"/umap.pdf"),p)
#DefaultAssay(seurat_obj) <- "RNA"
#seurat_obj <- ScaleData(seurat_obj)
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = 'vst', nfeatures = 2000)
seurat_obj <- SetupForWGCNA(seurat_obj,fraction = 0.05,wgcna_name = "tutorial")
seurat_obj <- MetacellsByGroups(seurat_obj,group.by = c(idents, "sample"),reduction = "pca",k = kvalue,max_shared = 10,ident.group = idents)

seurat_obj <- NormalizeMetacells(seurat_obj)
seurat_obj <- SetDatExpr(seurat_obj,group_name =use_cluster ,group.by = idents,assay = "RNA",slot = "data")



seurat_obj <- TestSoftPowers(seurat_obj,networkType = "signed")

plot_list <- PlotSoftPowers(seurat_obj)
p <- wrap_plots(plot_list, ncol=2)

ggsave(paste0(outdir,"/parameter_sweep.png"),p)
ggsave(paste0(outdir,"/parameter_sweep.pdf"),p)

if (soft_power == "auto") {
seurat_obj <- ConstructNetwork(seurat_obj, tom_name = "cluster")
} else {
soft_power <- as.numeric(soft_power)
seurat_obj <- ConstructNetwork(seurat_obj, soft_power = soft_power,tom_name = "cluster")
}


png(paste0(outdir,"/hdWGCNA_Dendrogram.png"))
p <- PlotDendrogram(seurat_obj, main='hdWGCNA Dendrogram')
p
dev.off()

pdf(paste0(outdir,"/hdWGCNA_Dendrogram.pdf"))
p <- PlotDendrogram(seurat_obj, main='hdWGCNA Dendrogram')
p
dev.off()

TOM <- GetTOM(seurat_obj)

seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))

seurat_obj <- ModuleEigengenes(seurat_obj,group.by.vars = "sample")

seurat_obj <- ModuleConnectivity(
    seurat_obj,
    group.by = idents, group_name = use_cluster)

seurat_obj <- ResetModuleNames(seurat_obj)

# 可视化每个模块中的基因的kME
p <- PlotKMEs(seurat_obj, ncol = 4, n_hubs = 10)
ggsave(paste0(outdir,"/kME.png"),p,height = 7,width = 18)
ggsave(paste0(outdir,"/kME.pdf"),p,height = 7,width = 18)

modules <- GetModules(seurat_obj)
hub_df <- GetHubGenes(seurat_obj = seurat_obj, n_hubs = 10)
#saveRDS(seurat_obj, file = './result/hdWGCNA_object.rds')

seurat_obj <- ModuleExprScore(
    seurat_obj,
    n_genes = 25, # topN hub genes
    method = "Seurat" # 打分方法，分为Seurat、UCell
)

plot_list <- ModuleFeaturePlot(
    seurat_obj,
    features = 'hMEs', # 可选择MEs、hMEs、scores、average
    order = TRUE # order so the points with highest hMEs are on top
)

p <- wrap_plots(plot_list, ncol = 4)
ggsave(paste0(outdir,"/ModuleFeaturePlot.png"),p,height = 7,width = 18)
ggsave(paste0(outdir,"/ModuleFeaturePlot.pdf"),p,height = 7,width = 18)


png(paste0(outdir,"/ModuleCorrelogram.png"))
p <- ModuleCorrelogram(seurat_obj)
p
dev.off()

pdf(paste0(outdir,"/ModuleCorrelogram.pdf"))
p <- ModuleCorrelogram(seurat_obj)
p
dev.off()





MEs <- GetMEs(seurat_obj, harmonized=TRUE)
mods <- colnames(MEs); mods <- mods[mods != 'grey']

# add hMEs to Seurat meta-data:
seurat_obj@meta.data <- cbind(seurat_obj@meta.data, MEs)
p <- DotPlot(seurat_obj, features = mods, group.by = idents)

p <- p + 
#     coord_flip() + # 反转x/y轴
    RotatedAxis() + # 旋转坐标轴标签
    scale_color_gradient2(high = "red", mid = "grey95", low = "blue")  # 改颜色

ggsave(paste0(outdir,"/Dotplot.png"),p,height = 7,width = 7)
ggsave(paste0(outdir,"/Dotplot.pdf"),p,height = 7,width = 7)
write.csv(seurat_obj@misc$tutorial$wgcna_modules,paste0(outdir,"/wgcna_modules.csv"),row.names = T)

saveRDS(seurat_obj,paste0(outdir,"/WGCNA.rds"))
