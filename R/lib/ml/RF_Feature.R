#' @TODO 随机森林筛选变量
#' @title ### 随机森林筛选变量
#' @description 随机森林筛选变量
#' @param feature 矩阵或者数据框，列是sample，行为特征值
#              GSM1369756 GSM1369757 GSM1369758 GSM1369759 GSM1369760
# LOC101928826   14.11281   14.31029   14.13890   14.22758   14.13618
# TPT1           14.11281   14.31029   14.13890   14.22758   14.13618
# ACTB           13.92713   14.31359   14.05501   14.10260   13.73385
# S100A8         14.08978   14.18405   14.26696   14.26041   14.09292
# EEF1A1         13.82102   13.91389   14.13405   14.10647   14.07086
#' @param label 样本分组信息，数据框，行名为样本，只提取第一列的信息作为分组列
#             Group
# GSM1369756 Normal
# GSM1369757 Normal
# GSM1369758 Case
# GSM1369759 Normal
# GSM1369760 Normal
# GSM1369761 Case
#' @param signature 向量，基因
#' @param ntree 整型，森林中数的数量
#' @param output_dir 字符串，输出路径
#' @return 筛选出来的变量名
#' @examples RF_Feature(feature = train_data$data_featurers, label = train_data$Group, signature = all_deg_intersect)
#' @author C
#'

RF_Feature <- function(feature, label, signature, ntree = 500, output_dir = base::getwd(),seed=0) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    suppressPackageStartupMessages(library(randomForest))
    suppressPackageStartupMessages(library(varSelRF))
    suppressPackageStartupMessages(library(pROC))
    set.seed(seed)
    inter_sample <- intersect(colnames(feature), rownames(label))
    feature_merge <- feature[signature, ] %>%
        na.omit() %>%
        t() %>%
        as.data.frame() %>%
        merge(., label, by = 0) %>%
        column_to_rownames("Row.names")
    feature_merge[is.na(feature_merge)] <- 0
    feature_merge$Group <- factor(feature_merge$Group)

    colnames(feature_merge) %<>% str_replace("-", "_")
    # 试验性训练模型
    # 测试出多少棵树时模型是最优的
    rf_ntree <- randomForest(Group ~ .,
        data = feature_merge, # 我这里把代码分成两行来写了
        ntree = 500, important = TRUE, proximity = TRUE
    )
    pdf(file = paste0(output_dir, "/rf_ntree.pdf"), width = 4, height = 4)
    plot(rf_ntree)
    dev.off()

    # 查看表示每个预测变量重要性的得分
    # summary(rf_ntree)
    importance_rf <- rf_ntree$importance %>%
        as.data.frame() %>%
        arrange(desc(MeanDecreaseGini))
    head(importance_rf)
    write.table(importance_rf, file = paste0(output_dir, "/importance_gene.txt"), sep = "\t", col.names = NA, quote = FALSE)

    # 作图展示 top30 重要的 OTUs
    pdf(file = paste0(output_dir, "/Top30_variable importance.pdf"), width = 6, height = 8)
    varImpPlot(rf_ntree,
        n.var = min(30, nrow(rf_ntree$importance)),
        main = "Top 30 - variable importance"
    )
    dev.off()

    # 5 次重复十折交叉验证证
    train.cv <- replicate(5, rfcv(feature_merge[-ncol(feature_merge)], feature_merge$Group, mtry = function(p) max(1, floor(sqrt(p))), cv.fold = 5, step = 0.5), simplify = FALSE)

    # 提取验证结果绘图
    train.cv <- data.frame(sapply(train.cv, "[[", "error.cv"))
    train.cv$Group <- rownames(train.cv)
    train.cv <- reshape2::melt(train.cv, id = "Group")
    train.cv$Group <- as.numeric(as.character(train.cv$Group))

    train.cv.mean <- aggregate(train.cv$value, by = list(train.cv$Group), FUN = mean)
    head(train.cv.mean, 10)

    # 绘制错误率曲线，观察错误率与使用Markers数量的变化
    library(ggplot2)
    p1 <- ggplot(train.cv.mean, aes(Group.1, x)) +
        geom_line() +
        theme(panel.grid = element_blank(), panel.background = element_rect(color = "black", fill = "transparent")) +
        labs(title = "", x = "Number of Gene", y = "Cross-validation error")
    pdf(file = paste0(output_dir, "/Gene_number_error.pdf"), width = 4, height = 4)
    print(p1)
    dev.off()

    # 选取gene数目
    gene_num <- train.cv.mean %>%
        arrange(x) %>%
        .[1, 1]
    # 选取gene
    importance_select <- importance_rf %>%
        rownames() %>%
        head(gene_num) %>%
        str_replace("_", "-")
    write.table(importance_select, file = paste0(output_dir, "/importance_gene_selected.txt"), sep = "\t", col.names = NA, quote = FALSE)

    return(importance_select)
}
