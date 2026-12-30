#' @TODO 甲基化beta值缺失值处理、过滤以及标准化处理同时进行差异分析
#' @title ### 基于ChAMP进行两组间差异甲基化分析
#' @description 程序会对矩阵和分组信息的样本先取交集再进行后续的分析
#' @param seed 设置随机的种子，默认123456
#' @param outdir 结果输出路径
#' @param input_beta 甲基化信号矩阵，探针在行样本在列
#' @param pdata 样本分组文件，第一列为样本，第二列为分组，列名必须一致
#' Sample_Name   group
#' TCGA-75-6207-01A tumor
#' TCGA-78-7160-01A tumor
#' TCGA-49-6743-01A tumor
#' @param cores 运行的线程数，越大运行的越快
#' @param method 数据标准化的方法，包括PBC、BMIQ、SWAN和FunctionalNormalize，默认BMIQ
#' @param arraytype 芯片数据类型，包括450K和EPIC，默认450K
#' @param controlLabel 对照组的分类标签
#' @param caseLabel 实验组的分类标签
#' @param DMP_deltaBeta 差异倍数，默认为0.2
#' @param DMP_P 差异显著性检验P值
#' @param pvalue 是否使用未校正的P，默认NULL是不使用；如果不是NULL，则使用未校正的P
#' @param saveplot 是否生成结果图片，包括火山图和热图，默认为FALSE不生成
#' @param color_fun 热图中样本分组的颜色
#' color_fun1 <- c("#377EB8", "#E41A1C", "#4DAF4A", "#FF7F00", "#984EA3", "#F781BF", "#A65628", "#FFFF33")
#' @return *list*
#' @examples res <- methyl_beta_pro_dmp(outdir = outdir, input_beta = data_Methyl450, pdata = pdata, controlLabel = "normal", caseLabel = "tumor")
#' @author *CY*
methyl_beta_pro_dmp <- function(seed = 362436069, input_beta = NULL, pdata = NULL, outdir = NULL, cores = 10, method = "BMIQ", arraytype = "450K",
                                DMP_P = 0.05, DMP_deltaBeta = 0.2, caseLabel = NULL, controlLabel = NULL, pvalue = NULL, saveplot = FALSE, color_fun = NULL) {
    mkdir(outdir)
    # 样本的交集
    comm_sam <- intersect(colnames(input_beta), pdata$Sample_Name)
    if (length(comm_sam) > 0) {
        library(ChAMP)
        library(impute)
        library(tidyverse)
        # 样本取交集
        input_beta <- input_beta[, comm_sam]
        pdata <- pdata[match(comm_sam, pdata$Sample_Name), ]
        # 缺失值填充
        beta <- impute.knn(as.matrix(input_beta), rng.seed = seed)
        beta <- beta$data
        beta <- beta + 0.00001
        # 过滤探针
        myload <- champ.filter(beta = beta, pd = pdata)
        # QC <- champ.QC(beta = myload$beta, pheno = myload$pd$group, resultsDir = paste0(outdir, "/CHAMP_QCimages/"))
        # 数据标准化
        mkdir(str_glue("{outdir}/CHAMP_Normalization"))
        mynorm <- champ.norm(
            beta = myload$beta, arraytype = arraytype, plotBMIQ = FALSE, 
            method = method, cores = cores, resultsDir = paste0(outdir, "/CHAMP_Normalization/")
        )
        # myload$pd <- myload$pd %>% mutate(group2 = group)
        # champ.SVD(beta = mynorm, pd = myload$pd, resultsDir = paste0(outdir, "/CHAMP_SVDimages/"))
        # 根据标准化champ.norm后的beta值过滤样本（不存在NA值）
        num_na <- apply(mynorm, 2, function(x) {
            sum(is.na(x))
        })
        names(num_na) <- colnames(mynorm)
        keep_sam <- names(num_na[num_na == 0])
        beta <- mynorm[, keep_sam]
        pdata <- pdata[match(keep_sam, pdata$Sample_Name), ]
        # 差异分析
        myDMP <- champ.DMP(beta = beta, pheno = pdata$group, adjPVal = 2, arraytype = arraytype, compare.group = c(controlLabel, caseLabel))
        nrDMP <- myDMP[[1]]# %>% filter(gene != "")是否过滤未和基因关联的探针
        if (is.null(pvalue)) {
            DMPs <- rownames(nrDMP)[which(abs(nrDMP$deltaBeta) >= DMP_deltaBeta & nrDMP$adj.P.Val < DMP_P)]
            down <- rownames(nrDMP)[which(nrDMP$deltaBeta >= DMP_deltaBeta & nrDMP$adj.P.Val < DMP_P)]
            up <- rownames(nrDMP)[which(nrDMP$deltaBeta <= (-DMP_deltaBeta) & nrDMP$adj.P.Val < DMP_P)]
            nrDMP[up, "Diff"] <- "up"
            nrDMP[down, "Diff"] <- "down"
            nrDMP[!(nrDMP$Diff %in% c("up", "down")), "Diff"] <- "not-significant"
            message(paste0(caseLabel, "_vs_", controlLabel))
            message(paste0("DMP_deltaBeta=", DMP_deltaBeta, ",", "FDR=", DMP_P))
            message("DMPs up down")
            message(paste0(length(DMPs), " ", length(up), " ", length(down)))
        } else {
            DMPs <- rownames(nrDMP)[which(abs(nrDMP$deltaBeta) >= DMP_deltaBeta & nrDMP$P.Value < DMP_P)]
            down <- rownames(nrDMP)[which(nrDMP$deltaBeta >= DMP_deltaBeta & nrDMP$P.Value < DMP_P)]
            up <- rownames(nrDMP)[which(nrDMP$deltaBeta <= (-DMP_deltaBeta) & nrDMP$P.Value < DMP_P)]
            nrDMP[up, "Diff"] <- "up"
            nrDMP[down, "Diff"] <- "down"
            nrDMP[!(nrDMP$Diff %in% c("up", "down")), "Diff"] <- "not-significant"
            message(paste0(caseLabel, "_vs_", controlLabel))
            message(paste0("DMP_deltaBeta=", DMP_deltaBeta, ",", "P.Value=", DMP_P))
            message("DMPs up down")
            message(paste0(length(DMPs), " ", length(up), " ", length(down)))
        }
        write.table(DMPs, file = paste0(outdir, "/SupplementaryTable_", caseLabel, "_vs_", controlLabel, "_DMPs.txt"), quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
        write.table(nrDMP, file = paste0(outdir, "/SupplementaryTable_", caseLabel, "_vs_", controlLabel, "_nrDMP.txt"), quote = FALSE, sep = "\t", col.names = TRUE, row.names = TRUE)
        if (saveplot) {
            # 火山图
            library(ggplot2)
            library(ggrepel)
            if (is.null(pvalue)) {
                p <- ggplot(nrDMP, aes(x = -deltaBeta, y = -log10(adj.P.Val))) +
                    geom_point(aes(color = Diff), alpha = 0.4, size = 1.5) +
                    theme_bw() +
                    theme(panel.grid = element_blank(), legend.title = element_blank(), plot.title = element_text(hjust = 0.5, size = 20)) +
                    scale_colour_manual(limits = c("up", "down", "not-significant"), values = c("#E31A1C", "#007947", "gray40"), labels = c("up", "down", "not-significant"))
                up <- nrDMP %>%
                    filter(Diff == "up") %>%
                    dplyr::arrange(adj.P.Val) %>%
                    head(10)
                down <- nrDMP %>%
                    filter(Diff == "down") %>%
                    dplyr::arrange(adj.P.Val) %>%
                    head(10)
                data <- rbind(up, down)
                data$gene <- rownames(data)
                p1 <- p + theme(legend.position = "right") +
                    geom_text_repel(
                        data = data, aes(x = -deltaBeta, y = -log10(adj.P.Val), label = gene),
                        size = 3, box.padding = unit(0.5, "lines"), segment.color = "black", show.legend = FALSE
                    )
                export(p = p1, name = paste0("_", caseLabel, "_vs_", controlLabel, "_volcano"), h = 6, w = 7, outdir = outdir)
            } else {
                p <- ggplot(nrDMP, aes(x = -deltaBeta, y = -log10(P.Value))) +
                    geom_point(aes(color = Diff), alpha = 0.4, size = 1.5) +
                    theme_bw() +
                    theme(panel.grid = element_blank(), legend.title = element_blank(), plot.title = element_text(hjust = 0.5, size = 20)) +
                    scale_colour_manual(limits = c("up", "down", "not-significant"), values = c("#E31A1C", "#007947", "gray40"), labels = c("up", "down", "not-significant"))
                up <- nrDMP %>%
                    filter(Diff == "up") %>%
                    dplyr::arrange(P.Value) %>%
                    head(10)
                down <- nrDMP %>%
                    filter(Diff == "down") %>%
                    dplyr::arrange(P.Value) %>%
                    head(10)
                data <- rbind(up, down)
                data$gene <- rownames(data)
                p1 <- p + theme(legend.position = "right") +
                    geom_text_repel(
                        data = data, aes(x = -deltaBeta, y = -log10(P.Value), label = gene),
                        size = 3, box.padding = unit(0.5, "lines"), segment.color = "black", show.legend = FALSE
                    )
                export(p = p1, name = paste0("_", caseLabel, "_vs_", controlLabel, "_volcano"), h = 6, w = 7, outdir = outdir)
            }
            # 热图
            library(ComplexHeatmap)
            if (length(DMPs) > 1000) {
                plotlist <- nrDMP[DMPs, ] %>%
                    arrange(desc(abs(deltaBeta))) %>%
                    rownames_to_column(var = "probe") %>%
                    pull(probe) %>%
                    head(1000)
            } else {
                plotlist <- DMPs
            }
            exp <- beta[plotlist, match(pdata[, 1], colnames(beta))]
            plotdata <- t(apply(as.matrix(exp), 1, function(x) scale(x, scale = F, center = T))) # 按基因进行中心标准化
            colnames(plotdata) <- colnames(exp)
            col <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
            p <- Heatmap(as.matrix(plotdata),
                column_split = pdata[, 2],
                col = col, name = "zscore", show_row_names = F, show_column_names = F,
                column_title_gp = gpar(fill = color_fun)
                # column_title_gp = gpar(fill = c(caseLabel="#E41A1C",controlLabel="#377EB8"))
            )
            export(p = p, name = paste0("_", caseLabel, "_vs_", controlLabel, "_heatmap"), h = 6, w = 10, outdir = outdir)
            p2 <- ggplotify::as.ggplot(p)
            # 合图
            p <- cowplot::plot_grid(p1, p2, rel_widths = c(7, 10), ncol = 2, scale = c(1, 0.95), labels = c("AUTO"))
            export(p = p, name = paste0("_", caseLabel, "_vs_", controlLabel, "_DMPs"), h = 6, w = 17, outdir = outdir)
        }
        return(list(nrDMP = nrDMP, DMPs = DMPs, mynorm = mynorm, beta = beta))
    } else {
        print("sample no intersect")
    }
}
