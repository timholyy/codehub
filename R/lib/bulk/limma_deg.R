#' @TODO 差异表达分析
#' @title ### 基于limma进行两组间差异表达分析
#' @param outdir 结果输出路径
#' @param fdata 表达谱，基因在行样本在列
#' @param pdata 样本分组文件，行名为样本，第1列为分组
#'    Group
#' TCGA-75-6207-01A tumor
#' TCGA-78-7160-01A tumor
#' TCGA-49-6743-01A tumor
#' @param control_label 对照组的分类标签
#' @param case_label 实验组的分类标签
#' @param lfc 等于log(差异倍数阈值)，默认为0.585
#' @param pvalue 差异显著性检验P值
#' @param fdr 是否使用未校正的P;
#' @param saveplot 是否生成结果图片，包括火山图和热图，默认为FALSE不生成
#' @param color_fun 热图中样本分组的颜色
#' @return *list*
#' @examples res <- limma_deg(outdir = outdir, fdata = x_exp, pdata = pdata, control_label = "normal", case_label = "tumor", lfc = 1, pvalue = 0.05, color_fun = color_fun1)
#' @author *CY*
#'

limma_deg <- function(
    outdir = NULL,
    fdata = NULL,
    pdata = NULL,
    control_label = NULL,
    case_label = NULL,
    lfc = 0.585,
    gene=NULL,
    pvalue = 0.05,
    fdr = FALSE,
    saveplot = FALSE,
    color_fun = c("#377EB8", "#E41A1C", "#4DAF4A", "#FF7F00", "#984EA3", "#F781BF", "#A65628", "#FFFF33")
    ) 
{
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
    suppressPackageStartupMessages(library(limma))
    suppressPackageStartupMessages(library(data.table))
    
    usesample <- base::intersect(colnames(fdata), rownames(pdata))
    pdata <- pdata[usesample,,drop=FALSE]
    fdata <- fdata[,usesample,drop=FALSE]
    groups <- dplyr::pull(pdata,1)
    design <- model.matrix(~ 0 + factor(groups))
    colnames(design) <- levels(factor(groups))
    rownames(design) <- colnames(fdata)
    contrasts <- paste0(case_label, "-", control_label)
    contrast_matrix <- limma::makeContrasts(contrasts = contrasts, levels = design)
    fit <- limma::lmFit(fdata, design) %>% 
        limma::contrasts.fit(contrasts=contrast_matrix) %>% 
        limma::eBayes(proportion=0.01)
    deg_table <- limma::topTable(fit, adjust.method = "fdr", sort.by = "B", number = nrow(fdata)) %>%
        na.omit() %>%
        dplyr::rename(Padj = adj.P.Val, LFC = logFC, Pvalue = P.Value)
    if (fdr) {
        degs <- rownames(deg_table)[which(abs(deg_table$LFC) >= lfc & deg_table$Padj < pvalue)]
        Up <- rownames(deg_table)[which(deg_table$LFC >= lfc & deg_table$Padj < pvalue)]
        Down <- rownames(deg_table)[which(deg_table$LFC <= (-lfc) & deg_table$Padj < pvalue)]
    } else {
        degs <- rownames(deg_table)[which(abs(deg_table$LFC) >= lfc & deg_table$Pvalue < pvalue)]
        Up <- rownames(deg_table)[which(deg_table$LFC >= lfc & deg_table$Pvalue < pvalue)]
        Down <- rownames(deg_table)[which(deg_table$LFC <= (-lfc) & deg_table$Pvalue < pvalue)]
    }
    deg_table[Up, "Change"] <- "Up"
    deg_table[Down, "Change"] <- "Down"
    deg_table[!(deg_table$Change %in% c("Up", "Down")), "Change"] <- "NS"
    message(stringr::str_glue("{case_label}_vs_{control_label}"))
    message(stringr::str_glue("LFC={lfc}, Pvalue/Padj={pvalue}"))
    message(stringr::str_glue("DEGs={length(degs)}, Up={length(Up)}, Down={length(Down)}"))
    data.table::data.table(Feature=degs) %>% data.table::fwrite(file = stringr::str_glue("{outdir}/Table_{case_label}_vs_{control_label}_DEGs.csv"))
    data.table::as.data.table(deg_table,keep.rownames = "Feature") %>% data.table::fwrite(file = stringr::str_glue("{outdir}/Table_{case_label}_vs_{control_label}_DEG_Table.csv"))
    if (saveplot) {
        # 火山图
        suppressPackageStartupMessages(library(ggplot2))
        suppressPackageStartupMessages(library(ggrepel))
        if (fdr) {
            p <- ggplot(deg_table, aes(x = LFC, y = -log10(Padj))) +
                geom_point(aes(color = Change), alpha = 0.4, size = 1.5) +
                theme_bw() +
                theme(panel.grid = element_blank(), legend.title = element_blank(), plot.title = element_text(hjust = 0.5, size = 20)) +
                scale_colour_manual(limits = c("Up", "Down", "NS"), values = c("#E31A1C", "#007947", "gray40"), labels = c("Up", "Down", "NS"))
            Up <- deg_table %>%
                dplyr::filter(Change == "Up") %>%
                dplyr::arrange(Padj) %>%
                head(10)
            Down <- deg_table %>%
                dplyr::filter(Change == "Down") %>%
                dplyr::arrange(Padj) %>%
                head(10)
            data <- base::rbind(Up, Down)
            data$gene <- rownames(data)
            if(!is.null(gene)){
                common <- base::intersect(rownames(deg_table),gene)
                data <- deg_table[common,,drop=FALSE]
                data$gene <- common
            }
            p1 <- p + 
                geom_hline(yintercept = -log10(pvalue), linetype = "dashed", color = "#999999")+
                geom_vline(xintercept = c(-lfc,lfc), linetype = "dashed", color = "#999999")+
                theme(legend.position = "right") +                geom_text_repel(
                    data = data, aes(x = LFC, y = -log10(Padj), label = gene),
                    size = 5, box.padding = unit(0.5, "lines"), segment.color = "black", show.legend = FALSE
                )
            export(p = p1, name = paste0("_", case_label, "_vs_", control_label, "_volcano"), h = 6, w = 7, outdir = outdir)
        } else {
            p <- ggplot(deg_table, aes(x = LFC, y = -log10(Pvalue))) +
                geom_point(aes(color = Change), alpha = 0.4, size = 1.5) +
                theme_bw() +
                theme(panel.grid = element_blank(), legend.title = element_blank(), plot.title = element_text(hjust = 0.5, size = 20)) +
                scale_colour_manual(limits = c("Up", "Down", "NS"), values = c("#E31A1C", "#007947", "gray40"), labels = c("Up", "Down", "NS"))
            Up <- deg_table %>%
                dplyr::filter(Change == "Up") %>%
                dplyr::arrange(Pvalue) %>%
                head(10)
            Down <- deg_table %>%
                dplyr::filter(Change == "Down") %>%
                dplyr::arrange(Pvalue) %>%
                head(10)
            data <- base::rbind(Up, Down)
            data$gene <- rownames(data)
            if(!is.null(gene)){
                common <- base::intersect(rownames(deg_table),gene)
                data <- deg_table[common,,drop=FALSE]
                data$gene <- common
            }
            p1 <- p + 
                geom_hline(yintercept = -log10(pvalue), linetype = "dashed", color = "#999999")+
                geom_vline(xintercept = c(-lfc,lfc), linetype = "dashed", color = "#999999")+
                theme(legend.position = "right") +
                geom_text_repel(
                    data = data, aes(x = LFC, y = -log10(Pvalue), label = gene),
                    size = 5, box.padding = unit(0.5, "lines"), segment.color = "black", show.legend = FALSE
                )
            export(p = p1, name = paste0("_", case_label, "_vs_", control_label, "_volcano"), h = 6, w = 7, outdir = outdir)
        }
        # 热图
        suppressPackageStartupMessages(library(ComplexHeatmap))
        if (length(degs) > 1000) {
            plotlist <- deg_table[degs, ] %>%
                dplyr::arrange(dplyr::desc(abs(LFC))) %>%
                tibble::rownames_to_column(var = "gene") %>%
                dplyr::pull(gene) %>%
                head(1000)
        } else {
            plotlist <- degs
        }
        exp <- fdata[plotlist, match(rownames(pdata), colnames(fdata))]
        plotdata <- apply(as.matrix(exp), 1, function(x) scale(x, scale = T, center = T)) %>% t() # 按基因进行中心标准化
        colnames(plotdata) <- colnames(exp)
        p <- Heatmap(as.matrix(plotdata),
            column_split = groups,
            name = "zscore", show_row_names = F, show_column_names = F,
            # column_title_gp = gpar(fill = NA)
            # column_title_gp = gpar(fill = color_fun)
            column_title_gp = gpar(fill = c(case_label = color_fun[2], control_label = color_fun[1]))
        )
        export(p = p, name = paste0("_", case_label, "_vs_", control_label, "_heatmap"), h = 6, w = 10, outdir = outdir)
        p2 <- ggplotify::as.ggplot(p)
        # 合图
        p <- cowplot::plot_grid(p1, p2, rel_widths = c(7, 10), ncol = 2, scale = c(1, 0.95), labels = c("AUTO"))
        export(p = p, name = paste0("_", case_label, "_vs_", control_label, "_degs"), h = 6, w = 17, outdir = outdir)
    }
    return(list(degs = degs, deg_table = deg_table))
}