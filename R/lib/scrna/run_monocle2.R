
run_monocle2 <- function(fdata,pdata,fmeta)
{
    suppressPackageStartupMessages(library(data.table))
    suppressPackageStartupMessages(library(tibble))
    suppressPackageStartupMessages(library(dplyr))
    suppressPackageStartupMessages(library(ggplot2))
    suppressPackageStartupMessages(library(tidyr))
    suppressPackageStartupMessages(library(magrittr))
    suppressPackageStartupMessages(library(patchwork))
    suppressPackageStartupMessages(library(Matrix))
    suppressPackageStartupMessages(library(monocle))
    suppressPackageStartupMessages(library(ggsci))
    fdata <- Matrix::readMM(fdata)

    pdata <- data.table::fread(pdata, data.table = FALSE, header = TRUE)

    colnames(pdata)[1:2] <- c("Obs", "Cluster")
    pdata %<>% tibble::column_to_rownames("Obs") %>%
        dplyr::mutate(Cluster = factor(Cluster))

    fd <- data.table::fread(fmeta, data.table = FALSE, header = TRUE)
    colnames(fd)[1] <- "gene_short_name"
    rownames(fd) <- fd$gene_short_name

    cds <- monocle::newCellDataSet(fdata,
        phenoData = new("AnnotatedDataFrame", data = pdata),
        featureData = new("AnnotatedDataFrame", data = fd),
        expressionFamily = negbinomial.size()
    )
    rm(fdata, pdata, fd) # 删除不需要的变量

    cds %<>% estimateSizeFactors()
    cds %<>% estimateDispersions()

    ## 使用monocle选择的高变基因
    hvg <- monocle::dispersionTable(cds) %>%
        dplyr::filter(mean_expression >= 0.1, dispersion_empirical >= 1 * dispersion_fit) %>%
        dplyr::pull("gene_id")

    cds %<>% monocle::setOrderingFilter(hvg)
    pdf("plot_ordering_genes.pdf")
    plot_ordering_genes(cds)
    dev.off()
    # 这一步输入的expressed_genes来自于步骤4。
    # ⚠️⚠️后续分析使用的是该方法
    # 也可输入seurat筛选出的高变基因：expressed_genes <- VariableFeatures(pbmc)
    deg_table <- monocle::differentialGeneTest(cds, fullModelFormulaStr = "~Cluster", cores = 4)
    # ~后面是表示对谁做差异分析的变量，理论上可以为p_data的任意列名
    head(deg_table)

    ## 差异表达基因作为轨迹构建的基因,差异基因的选择标准是qval<0.01,decreasing=F表示按数值增加排序
    deg_table %<>% dplyr::filter(qval < 0.01) %>%
        dplyr::arrange(qval)

    ## 差异基因的结果文件保存
    deg_table %>%
        dplyr::select(gene_short_name, everything()) %>%
        fwrite(file = "monocle_DEG.xls")

    ## 轨迹构建基因可视化
    cds %<>% monocle::setOrderingFilter(deg_table$gene_short_name)
    # 这一步是很重要的，在我们得到想要的基因列表后，我们需要使用setOrderingFilter将它嵌入cds对象，后续的一系列操作都要依赖于这个list。
    # setOrderingFilter之后，这些基因被储存在cds@featureData@data[["use_for_ordering"]]，可以通过table(cds@featureData@data[["use_for_ordering"]])查看
    pdf("train.ordergenes.pdf")
    plot_ordering_genes(cds)
    dev.off()
    # 出的图黑色的点表示用来构建轨迹的差异基因，灰色表示背景基因。红色的线是根据第2步计算的基因表达大小和离散度分布的趋势(可以看到，找到的基因属于离散度比较高的基因)
    ordergene <- deg_table$gene_short_name[1:400] %>% na.omit()
    message(stringr::str_glue("Number of DEGs: {length(ordergene)}"))

    # Step 2: 降维
    cds %<>% monocle::reduceDimension(max_components = 2, method = "DDRTree")
    # Step 3: 拟时间轴轨迹构建和在拟时间内排列细胞
    cds %<>% monocle::orderCells(root_state = NULL)

    p_pseudotime <- monocle::plot_cell_trajectory(cds, color_by = "Pseudotime", size = 1, show_backbone = TRUE) +
        ggplot2::scale_colour_gradient2()
    ggplot2::ggsave(plot = p_pseudotime, filename = "Trajectory_Pseudotime.pdf", width = 7, height = 7)

    p_cluster <- monocle::plot_cell_trajectory(cds, color_by = "Cluster", size = 1, show_backbone = TRUE) +
        ggsci::scale_color_nejm()
    ggplot2::ggsave(plot = p_cluster, filename = "Trajectory_Cluster.pdf", width = 7, height = 7)

    p_state <- monocle::plot_cell_trajectory(cds, color_by = "State", size = 1, show_backbone = TRUE) +
        ggsci::scale_color_nejm()
    ggplot2::ggsave(plot = p_state, filename = "Trajectory_State.pdf", width = 7, height = 7)

    p_state_facet <- monocle::plot_cell_trajectory(cds, color_by = "State") + facet_wrap("~State", nrow = 1) +
        ggsci::scale_color_nejm()
    ggplot2::ggsave(plot = p_state_facet, filename = "Trajectory_State_facet.pdf", width = 14, height = 7)

    # 树形图
    p1 <- monocle::plot_cell_trajectory(cds, x = 1, y = 2, color_by = "Cluster") +
        theme(legend.position = "none", panel.border = element_blank()) + # 去掉第一个的legend
        ggsci::scale_color_nejm()
    p2 <- plot_complex_cell_trajectory(cds,
        x = 1, y = 2,
        color_by = "Cluster"
    ) +
        ggsci::scale_color_nejm() +
        theme(legend.title = element_blank())
    p <- p1 | p2
    ggplot2::ggsave(plot = p, filename = "Tree.pdf", width = 14, height = 7)

    # 时间轴的细胞密度图
    library(ggpubr)
    cds_pdata <- Biobase::pData(cds)
    p_desity <- ggplot(cds_pdata, aes(Pseudotime, colour = Cluster, fill = Cluster)) +
        geom_density(bw = 0.5, size = 1, alpha = 0.7) +
        ggpubr::theme_classic2()+
        ggsci::scale_color_nejm()
    ggplot2::ggsave(plot = p, filename = "Pseudotime_Density.pdf", width = 14, height = 7)

    # 提取感兴趣的细胞（进行后续分析）
    # 比如对State7的细胞感兴趣
    head(pdata)
    s.cells <- subset(pdata, State == "1") %>% rownames()
    saveRDS(s.cells, file = "Monocle2_State_0.rds")
    # 保存结果
    write.csv(pData(cds), "pseudotime.csv")

    # 指定基因的可视化
    ## 选择前4个top基因并将其对象取出
    keygenes <- head(ordergene, 4)
    cds_subset <- cds[keygenes, ]
    ## 可视化：以state/Cluster/pseudotime进行
    p1 <- plot_genes_in_pseudotime(cds_subset, color_by = "State")
    p2 <- plot_genes_in_pseudotime(cds_subset, color_by = "Cluster")
    p3 <- plot_genes_in_pseudotime(cds_subset, color_by = "Pseudotime")
    plotc <- p1 | p2 | p3
    ggsave("Genes_pseudotimeplot.pdf", plot = plotc, width = 16, height = 8)

    # 拟时序展示单个基因表达量
    pData(cds)[[keygenes[1]]] <- log2(exprs(cds)[keygenes[1], ] + 1)
    p1 <- plot_cell_trajectory(cds, color_by = keygenes[1]) + scale_color_gsea()
    pData(cds)[[keygenes[2]]] <- log2(exprs(cds)[keygenes[2], ] + 1)
    p2 <- plot_cell_trajectory(cds, color_by = keygenes[2]) + scale_color_gsea()
    p <- p1 + p2
    ggsave("Single_Genes_pseudotimeplot.pdf", plot = p, width = 16, height = 8)


    # 8. 寻找拟时相关的基因（拟时差异基因）
    # 这里是把排序基因（ordergene）提取出来做回归分析，来找它们是否跟拟时间有显著的关系
    # 如果不设置，就会用所有基因来做它们与拟时间的相关性
    Time_diff <- differentialGeneTest(cds[na.omit(ordergene), ],
        cores = 1,
        fullModelFormulaStr = "~sm.ns(Pseudotime)"
    )

    head(Time_diff)

    Time_diff <- Time_diff[, c(5, 2, 3, 4, 1, 6)] # 把gene放前面，也可以不改
    write.csv(Time_diff, "Time_diff_all.csv", row.names = F)
    Time_genes <- Time_diff %>%
        dplyr::arrange(qval) %>% 
        dplyr::pull(gene_short_name) %>%
        head(50) %>% 
        as.character()
    p <- plot_pseudotime_heatmap(cds[Time_genes, ], num_clusters = 4, show_rownames = T, return_heatmap = T)
    ggsave("Time_heatmapAll.pdf", p, width = 5, height = 12)
    # 单细胞轨迹的“分支”分析
    p <- plot_cell_trajectory(cds, color_by = "State")
    ggsave("Time_trajectory.pdf", p, width = 5, height = 10)

    base::saveRDS(cds, file = "monocle2.rds")

}