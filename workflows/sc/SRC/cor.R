library(Seurat)
library(ggplot2)
library(pheatmap)
library(argparser)
argv <- arg_parser('debug:zhong.chen@personalbio.cn')
argv <- add_argument(argv,"--rds",help="the path of rds")
argv <- add_argument(argv,"--type",help="sample or celltype or group....",default = "sample")
argv <- add_argument(argv,"--outdir",help="the path of output",default="./")
argv <- parse_args(argv)

rds = argv$rds
typeofmeta = argv$type
outdir = argv$outdir
dir.create(outdir)

sc <- readRDS(rds)
sc <- NormalizeData(object = sc, assay = "RNA")
av <- AverageExpression(sc,group.by = typeofmeta,assays="RNA")
av = av[[1]]
cg = names(tail(sort(apply(av,1,sd)),1000))
pearson_cor = cor(av[cg,],method = "pearson")

write.table(cbind(rownames(pearson_cor),pearson_cor),file = paste0(outdir,"/pearson_cor.xls"),sep = "\t",row.names = F,col.names=T,quote= F)

p <- pheatmap(pearson_cor)
ggsave(paste0(outdir,"/pearson_cor.png"),p)
ggsave(paste0(outdir,"/pearson_cor.pdf"),p)

spearman_cor = cor(av[cg,],method = "spearman")

write.table(cbind(rownames(spearman_cor),spearman_cor),file = paste0(outdir,"/spearman_cor.xls"),sep = "\t",row.names = F,col.names=T,quote= F)

p <- pheatmap(spearman_cor)
ggsave(paste0(outdir,"/spearman_cor.png"),p)
ggsave(paste0(outdir,"/spearman_cor.pdf"),p)


pca.info = prcomp(av)
#pca.data <- data.frame(sample= rownames(pca.info$rotation),Type = rownames(pca.info$rotation),pca.info$rotation)
pca.data <- data.frame(sample= rownames(pca.info$rotation),Type = unique(rownames(pca.info$rotation)), pca.info$rotation)
library(ggpubr)
p <- ggscatter(pca.data,x = "PC1",y = "PC2",color = "Type",ellipse=TRUE,size = 8,label = "sample") +theme_bw()
ggsave(paste0(outdir,"/PCA.png"),p)
ggsave(paste0(outdir,"/PCA.pdf"),p)