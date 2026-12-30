#' @TODO AUCell识别活跃细胞
#' @description 基于AUCell包，评估细胞AUC，统计处于激活状态的细胞数目
#' @param od 输出路径，默认当前目录
#' @param seurat_obj seurat object
#' @param cell_col seurat_obj@meta.data中细胞类型所在列的列名
#' @param signature_list 数据集list，需包含基因集名称，如：list("induce" = c("A", "B", "C"), "inhibits" = c("B", "C", "D"))
#' @param ncores 线程数，默认5
#' @param seed 随机种子，默认123
#' @param width pdf图宽度，默认5
#' @param height pdf图高度，默认5
#' @return R list, 包含:
#' "aucThreshold"：每个基因集的AUC最佳截断值
#' "active_cell_count"：每个基因集的活跃细胞统计，包含3列：细胞类型(CellType)、活跃细胞数(num)、活跃细胞占该细胞类型总细胞数的比例(freq)
#' @examples use_aucell(od = "/username/aucell", seurat_obj = seurat_object, cell_col = "")
#' @author fuxj


use_AUCell <- function(od = getwd(), seurat_obj, cell_col = "CellType", signature_list, ncores = 5, seed = 123, width = 5, height = 5){
    # 导入R包
    library(tidyverse)
    library(ggplot2)
    library(AUCell)
    library(ggrepel)
    library(viridis)
    # 创建目录
    if(!dir.exists(od)){
        dir.create(od)
    }
    # 计算细胞AUC
    print("Building the rankings...")
    cells_rankings <- AUCell_buildRankings(as.matrix(seurat_obj@assays$RNA@counts))
    print("Calculate enrichment...")
    cells_AUC <- AUCell_calcAUC(signature_list, cells_rankings, nCores = ncores)
    # 评估最佳阈值
    print("Calculate thresholds...")
    set.seed(seed)
    pdf(str_glue("{od}/AUCell_thresholds.pdf"), width = width, height = height)
    cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist = TRUE, assign = TRUE, nCores = ncores) 
    dev.off()
    selected_thresholds <- getThresholdSelected(cells_assignment)
    # 绘制AUC-UMAP，统计活跃细胞数目
    print("Plot UMAP...")
    aucs <- getAUC(cells_AUC)
    active_cell_count <- sapply(rownames(aucs), function(x){
        meta_data <- seurat_obj@meta.data
        meta_data$AUC <- as.numeric(aucs[x, ])
        df <- data.frame(meta_data, seurat_obj@reductions$umap@cell.embeddings) %>%
                mutate(CellType = df[, cell_col])
        class_avg <- df %>%
            group_by(CellType) %>%
            summarise(
                UMAP_1 = median(UMAP_1),
                UMAP_2 = median(UMAP_2)
            )
        plots <- ggplot(df, aes(UMAP_1, UMAP_2))  +
                geom_point(aes(colour = AUC), size = 1) + 
                scale_color_viridis(option = "A") +
                geom_label_repel(aes(label = CellType), data = class_avg, size = 3,
                    label.size = 0, segment.color = NA, fill = alpha("white", 0.5)) +  
                theme(legend.position = "none") + 
                theme_bw()
        ggsave(file = str_glue("{od}/aucell_umap_{x}.pdf"), plots, width = width, height = height)
        # 计算活跃细胞比例
        active_count <- df %>%
            mutate(type = ifelse(AUC > selected_thresholds, "active", "inactive")) %>%
            group_by(CellType, type) %>%
            summarise(num = n()) %>%
            mutate(freq = num/sum(num)*100) %>%
            filter(type == "active") %>%
            select(CellType, num, freq)
        write.table(active_count, str_glue("{od}/active_cell_count_{x}.txt"), row.names = F, col.names = T, sep = "\t", quote = F)
        return(active_count)
    }, simplify = F)
    # save files
    print("Save files...")
    save(cells_rankings, file = str_glue("{od}/cells_rankings.RData"))
    save(cells_AUC, file = str_glue("{od}/cells_AUC.RData"))
    save(cells_assignment, file = str_glue("{od}/cells_assignment.RData"))
    save(active_cell_count, file = str_glue("{od}/active_cell_count.RData"))
    print("Done.")
    # return
    res <- list("aucThreshold" = selected_thresholds, "active_cell_count" = active_cell_count)
    return(res)
}

