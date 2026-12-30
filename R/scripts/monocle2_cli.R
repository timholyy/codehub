#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(getopt))
# remove.packages("monocle")
# library(remotes)
# remotes::install_local("monocle")
spec <- matrix(c(
  "help", "h", 0, "logical",
  "rds", "R", 2, "character",
  "hvg", "H", 2, "character",
  "ncpu", "n", 2, "numeric",
  "min_exp", "i", 2, "numeric",
  "mean_exp", "e", 2, "numeric",
  "pval", "p", 2, "numeric",
  "pval_adj", "q", 2, "numeric",
  "pseu_pval", "P", 2, "numeric",
  "pseu_qval", "Q", 2, "numeric",
  "var_gene", "v", 1, "numeric",
  "od", "o", 1, "character",
  "obs", "O", 2, "character",
  "mtx", "M", 2, "character",
  "var", "V", 2, "character"
), byrow = TRUE, ncol = 4)
opt <- getopt(spec)

print_usage <- function(spec = NULL) {
  cat("Usage example:

  Rscript monocle2.R  --rds  mydata.rds --od  ./ --var_gene 3

  Options:
    --help       NULL 	      get this help
    --rds 	     character    rds file [forced]
    --hvg	     character	  use highly varible genes
    --ncpu	     numeric	  the number of cpu to be used, default: 8
    --min_exp	 numeric	  the number of genes above this threshold are detectable in each cell
    --mean_exp	 numeric	  threshold of mean_exp used to monocle selected var genes
    --pval	     numeric	  threshold of pvalue used to select clusters diff genes
    --pval_adj   numeric	  threshold of pval_adj used to select clusters diff genes, default pval_adj: 0.001
    --pseu_pval  numeric	  threshold of pval used to select diff pseudotime-dependent genes
    --pseu_qval  numeric	  threshold of qval used to select diff pseudotime-dependent genes, default pseu_qval: 0.01

    --var_gene   numeric      a vector of feature gene used for ordering cells, can be: 1, 2, 3, default: 3
                                 1: use clusters diff genes of Seurat's result [if select 1, must privided --hvg parameter]
                                 2: use seurat selected var genes
                                 3: use monocle selected var genes

    --od         character   outdir [forced]
  \n")
  q(status = 1)
}

if (!is.null(opt$help) | is.null(opt$od)) {
  print_usage(spec)
}
if (is.null(opt$min_exp)) {
  opt$min_exp <- 0.1
}
if (is.null(opt$mean_exp)) {
  opt$mean_exp <- 0.1
}
if (is.null(opt$pval) & is.null(opt$pval_adj)) {
  opt$pval_adj <- 0.01
}
if (is.null(opt$pseu_pval) & is.null(opt$pseu_qval)) {
  opt$pseu_qval <- 0.01
}
if (is.null(opt$var_gene)) {
  opt$var_gene <- 3
}
if (is.null(opt$ncpu)) {
  opt$ncpu <- 8
}
if (!dir.exists(opt$od)) {
  dir.create(opt$od, recursive = TRUE)
}
suppressPackageStartupMessages({
  library(data.table); library(tibble); library(dplyr); library(ggplot2)
  library(tidyr); library(magrittr); library(patchwork); library(Matrix); library(monocle)
})

message("monocle version is ", packageVersion("monocle"))

message("# -------- 1.构造monocle对象 --------")
if (!is.null(opt$rds)) {
  ## read rds file
  library(Seurat)
  scRNA <- readRDS(opt$rds)
  scRNA$cell_type <- scRNA@active.ident
  data <- scRNA@assays$RNA@counts
  fd <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
  pd <- scRNA@meta.data
} else {
  data <- Matrix::readMM(opt$mtx)
  pd <- data.table::fread(opt$obs, data.table = FALSE, header = TRUE) %>%
    tibble::column_to_rownames("Obs")
  fd <- data.table::fread(opt$var, data.table = FALSE, header = TRUE)
  rownames(fd) <- fd$gene_short_name
}

mycds <- newCellDataSet(data, phenoData = new("AnnotatedDataFrame", data = pd), featureData = new("AnnotatedDataFrame", data = fd), expressionFamily = negbinomial.size())
mycds
rm(data, pd, fd)


message("# -------- 2.标准化处理 --------")
mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds, cores = opt$ncpu, relative_expr = TRUE)
mycds <- detectGenes(mycds, min_expr = opt$min_exp)

message("# -------- 3.选择代表性基因 --------")
if (opt$var_gene == 1) { # 1.使用clusters差异表达基因
  ordering_genes <- data.table::fread(opt$hvg, header = TRUE) %>%
    dplyr::pull(1)
  ordering_genes <- intersect(rownames(mycds), ordering_genes)
}

if (opt$var_gene == 2) { # 2.使用seurat选择的高变基因
  ordering_genes <- VariableFeatures(scRNA)
}

if (opt$var_gene == 3) { # 3.使用monocle选择的高变基因
  disp_table <- dispersionTable(mycds)
  # ordering_genes <- subset(disp_table, mean_expression >= opt$mean_exp & dispersion_empirical >= 1 * dispersion_fit)$gene_id
  ordering_genes <- subset(disp_table, mean_expression >= opt$mean_exp)$gene_id
}

message("the top six ordering genes: ")
head(ordering_genes)
message("the ordering genes: ", length(ordering_genes))

message("# -------- 4.降维及细胞排序: 使用ordering_genes开展后续分析 --------")
mycds <- setOrderingFilter(mycds, ordering_genes)
mycds <- reduceDimension(mycds, max_components = 2, method = "DDRTree")
mycds <- orderCells(mycds)

# 保存结果
write.csv(pData(mycds), paste0(opt$od, "/Pseudotime.csv"))
saveRDS(mycds, paste0(opt$od, "/Pseudotime_mycds.rds"))

p1 <- plot_ordering_genes(mycds)
ggsave(filename = paste0(opt$od, "/plot_ordering_genes.pdf"), plot = p1)
ggsave(filename = paste0(opt$od, "/plot_ordering_genes.png"), plot = p1)

# State轨迹分布图
plot1 <- plot_cell_trajectory(mycds, color_by = "State", cell_size = 1)
ggsave(filename = paste0(opt$od, "/Pseudotime_State.pdf"), plot = plot1)
ggsave(filename = paste0(opt$od, "/Pseudotime_State.png"), plot = plot1)

# Cluster轨迹分布图
plot2 <- plot_cell_trajectory(mycds, color_by = "cell_type", cell_size = 1)
ggsave(filename = paste0(opt$od, "/Pseudotime_cellType.pdf"), plot = plot2)
ggsave(filename = paste0(opt$od, "/Pseudotime_cellType.png"), plot = plot2)

# Pseudotime轨迹图
plot3 <- plot_cell_trajectory(mycds, color_by = "Pseudotime", cell_size = 1)
ggsave(filename = paste0(opt$od, "/Pseudotime_time.pdf"), plot = plot3)
ggsave(filename = paste0(opt$od, "/Pseudotime_time.png"), plot = plot3)

# 合并作图
plotc <- plot1 | plot2 | plot3
ggsave(filename = paste0(opt$od, "/Pseudotime_Combine.pdf"), plot = plotc, width = 17, height = 7)
ggsave(filename = paste0(opt$od, "/Pseudotime_Combine.png"), plot = plotc, width = 17, height = 7)


## 轨迹图分面显示
p1 <- plot_cell_trajectory(mycds, color_by = "State") + facet_wrap(~State, nrow = 1)
p2 <- plot_cell_trajectory(mycds, color_by = "cell_type") + facet_wrap(~cell_type, nrow = 1)
plotc <- p1 / p2
ggsave(filename = paste0(opt$od, "/Pseudotime_trajectory_facet.pdf"), plot = plotc, width = 16, height = 8)
ggsave(filename = paste0(opt$od, "/Pseudotime_trajectory_facet.png"), plot = plotc, width = 16, height = 8)


message("# -------- 5.基因可视化 --------")
myth <- theme(axis.text.x = element_text(angle = -30))
(s.genes <- as.character(head(ordering_genes)))
p1 <- plot_genes_jitter(mycds[s.genes, ], grouping = "State", color_by = "State") + myth
p2 <- plot_genes_violin(mycds[s.genes, ], grouping = "State", color_by = "State") + myth
p3 <- plot_genes_in_pseudotime(mycds[s.genes, ], color_by = "State") + myth
plotc <- p1 | p2 | p3

ggsave(filename = paste0(opt$od, "/Dispgenes_top6_visual_by_State.pdf"), plot = plotc, width = 8, height = 8)
ggsave(filename = paste0(opt$od, "/Dispgenes_top6_visual_by_State.png"), plot = plotc, width = 8, height = 8)

##
p1 <- plot_genes_jitter(mycds[s.genes, ], grouping = "cell_type", color_by = "cell_type") + myth
p2 <- plot_genes_violin(mycds[s.genes, ], grouping = "cell_type", color_by = "cell_type") + myth
p3 <- plot_genes_in_pseudotime(mycds[s.genes, ], color_by = "cell_type") + myth
p <- p1 | p2 | p3

ggsave(filename = paste0(opt$od, "/Dispgenes_top6_visual_by_CellType.pdf"), plot = p, width = 8, height = 8)
ggsave(filename = paste0(opt$od, "/Dispgenes_top6_visual_by_CellType.png"), plot = p, width = 8, height = 8)

message("# -------- 6.拟时相关基因聚类热图--------")
diff_test <- differentialGeneTest(mycds[ordering_genes, ], cores = opt$ncpu, fullModelFormulaStr = "~sm.ns(Pseudotime)")
diff_test_sig <- subset(diff_test, qval < opt$pseu_qval)
write.csv(diff_test, paste0(opt$od, "/Pseudotime_Diff_test.csv"))
write.csv(diff_test_sig, paste0(opt$od, "/Pseudotime_Diff_test_sig.csv"))

sig_gene_names <- unique(diff_test_sig$gene_short_name)
print(length(sig_gene_names))

# visualize modules of genes that co-vary across pseudotime
p2 <- plot_pseudotime_heatmap(mycds[sig_gene_names, ], num_clusters = length(unique(mycds@phenoData$cell_type)), show_rownames = T, return_heatmap = T)
ggsave(filename = paste0(opt$od, "/Pseudotime_heatmap.pdf"), plot = p2, width = 8, height = 16)
ggsave(filename = paste0(opt$od, "/Pseudotime_heatmap.png"), plot = p2, width = 8, height = 16)

# get cluster info
row_cluster <- cutree(p2$tree_row, k = length(unique(mycds@phenoData$cell_type)))
write.csv(row_cluster, file = paste0(opt$od, "/Pseudotime_gene_clusters.csv"))



## branched expression analysis modeling: BEAM分析
# beam_res <- BEAM(mycds, branch_point = 1, cores = opt$ncpu)
# beam_res <- beam_res[order(beam_res$qval), ]
# write.csv(beam_res, file=paste0(opt$od,"/BEAM_res.csv") )
#
# table(beam_res$qval < 1e-6)
#
# if( length(which(beam_res$qval < 1e-4)) >150) {
#   mycds_sub_beam <- mycds[1:150, ]
# }
#
# options(bitmapType = "cairo")
# pdf(file = paste0(opt$od,"/BEAM_branched_heatmap.pdf"), width = 8, height = 13)
# p <- plot_genes_branched_heatmap(mycds_sub_beam,  branch_point = 1, num_clusters = length(unique(scRNA$cell_type)),
#                             show_rownames = T, return_heatmap = T)
# dev.off()
