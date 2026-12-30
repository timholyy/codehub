library(Matrix)
library(data.table)
library(Seurat)
library(SeuratData)
library(dplyr)
library(SeuratData)
library(ggplot2)
library(cowplot)
library(dplyr)
library(gt)
library(SPOTlight)
library(igraph)
library(RColorBrewer)
library(Seurat)
library(SPOTlight)
library(ggsci)
library(scater)
library(scran)
library(scuttle)
library(Matrix)
library(data.table)
library(Seurat)
library(SeuratData)
library(dplyr)
library(gt)
library(igraph)
library(RColorBrewer)
library(future)
options(future.globals.maxSize= 1891289600)
library(optparse)
## Loading the spatial and
print('debug:zhong.chen@personalbio.cn')
option_list <- list(
  make_option(c('-s','--scrds'),help="the path of scRNA rds"),
  make_option(c('-t','--strds'),help="the path of ST rds"),
  make_option(c('-o','--outdir'),help="outdir",default = "./")
)
opt <- parse_args( OptionParser(option_list=option_list) )

outdir = opt$outdir
dir.create(outdir)
#SC <- "/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814/SPA2023082460_multianno/addanno/rename_seuratobj.rds"
SC <- opt$scrds
#ST <- "/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814_23.12/SPA2023124430_deconvolution/spotlight/A484_v3ST.rds"
ST <- opt$strds
#imgpath <- "/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814_23.12/SPA202312780/SpacerangerOut/A484/outs/spatial/tissue_lowres_image.png"
dir.create(outdir)
scrds = readRDS(SC)
sprds = readRDS(ST)

#markers = FindAllMarkers(object=scrds, assay="RNA", slot="data", verbose=TRUE, only.pos=TRUE)
DefaultAssay(scrds) = "RNA"
sce <- as.SingleCellExperiment(scrds)
sce <- logNormCounts(sce)
DefaultAssay(sprds) <- "Spatial"
genes <- !grepl(pattern = "^RP[L|S]|MT", x = rownames(sce))
dec <- modelGeneVar(sce , subset.row = genes)
hvg <- getTopHVGs(dec, n = 3000)
colLabels(sce) <- colData(sce)$celltype
mgs <- scoreMarkers(sce, subset.row = genes)

mgs_fil <- lapply(names(mgs), function(i) {
  x <- mgs[[i]]
  # Filter and keep relevant marker genes, those with AUC > 0.8
  x <- x[x$mean.AUC > 0.5, ]
  # Sort the genes from highest to lowest weight
  x <- x[order(x$mean.AUC, decreasing = TRUE), ]
  # Add gene and cluster id to the dataframe
  x$gene <- rownames(x)
  x$cluster <- i
  data.frame(x)
})
mgs_df <- do.call(rbind, mgs_fil)
#sprds[["Spaital"]] <- as(object = sprds[["Spaital"]], Class = "Assay5")

res <- SPOTlight(
    x = scrds,
    y = sprds,
    groups = as.character(sce$celltype),
    mgs = mgs_df,
    hvg = hvg,
    weight_id = "mean.AUC",
    group_id = "cluster",
    gene_id = "gene")


decon_mtrx <- res$mat
sprds@meta.data <- cbind(sprds@meta.data, decon_mtrx)
sprds[["SPOTlight"]] <- CreateAssayObject(t(res$mat))
DefaultAssay(sprds) <- "SPOTlight"
saveRDS(sprds,file=paste0(outdir,'/','sp_decon.rds') )
##正式绘图
head(mat <- res$mat)[, seq_len(length(unique(sce$celltype)))]
mod <- res$NMF
res.data <- (mat <- res$mat)[, seq_len(length(unique(sce$celltype)))]


ct <- colnames(mat)
mat[mat < 0.1] <- 0
#自定义颜色
paletteMartin <- c(
  "#000000", "#004949", "#009292", "#ff6db6", "#ffb6db", 
  "#490092", "#006ddb", "#b66dff", "#6db6ff", "#b6dbff",
  "#920000", "#924900", "#db6d00", "#24ff24", "#ffff6d")
pal <- colorRampPalette(paletteMartin)(length(ct))
names(pal) <- ct
p3 <- plotSpatialScatterpie(
  x = sprds,
  y = mat,
  cell_types = colnames(mat),
  img = T, #以tiff为背景
  scatterpie_alpha = 1,
  pie_scale = 0.4, 
  # Rotate the image 90 degrees counterclockwise
  degrees = -90,
  # Pivot the image on its x axis
  axis = "h") +
  scale_fill_manual(
    values = pal,
    breaks = names(pal))
    
p4 <- plotSpatialScatterpie(
  x = sprds,
  y = mat,
  cell_types = colnames(mat),
  img = FALSE,
  scatterpie_alpha = 1,
  pie_scale = 0.4) +
  scale_fill_manual(
    values = pal,
    breaks = names(pal))
p3 + p4

ggsave(paste0(outdir,'/',"decon_plot.png"),width = 18,height = 8)
ggsave(paste0(outdir,'/',"decon_plot.pdf"),width = 18,height = 8)
