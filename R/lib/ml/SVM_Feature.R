#' @TODO 支持向量机筛选变量
#' @title ### 支持向量机筛选变量
#' @description 支持向量机筛选变量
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

SVM_Feature <- function(feature, label, signature, output_dir = base::getwd(),seed=0,n_jobs=1) {
    suppressPackageStartupMessages(library(varSelRF))
    suppressPackageStartupMessages(library(caret))
    suppressPackageStartupMessages(library(doMC))
    suppressPackageStartupMessages(library(doParallel))
    # cl <- makePSOCKcluster(8)
    # registerDoParallel(cl)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    inter_sample <- intersect(colnames(feature), rownames(label))
    feature_merge <- feature[signature, ] %>%
        na.omit() %>%
        t() %>%
        as.data.frame() %>%
        merge(., label, by = 0) %>%
        column_to_rownames("Row.names")
    feature_merge[is.na(feature_merge)] <- 0
    feature_merge$Group <- factor(feature_merge$Group)

    ### SVM-RFE 选择特征
    set.seed(seed)
    control <- caret::rfeControl(functions = caretFuncs, number = 5,method='cv')
    doMC::registerDoMC(cores = n_jobs)
    set.seed(seed)
    results <- caret::rfe(feature_merge[, seq(ncol(feature_merge) - 1)],
        feature_merge[, ncol(feature_merge)],
        sizes = seq(ncol(feature_merge) - 1),
        rfeControl = control,
        method = "svmRadial",
        allowParallel = T
    )
    SVM_res <- predictors(results)
    write.table(SVM_res, file = paste0(output_dir, "/SVM_res.txt"), sep = "\t", col.names = NA, quote = FALSE)

    # 绘制结果
    p <- plot(results, type = c("g", "o"))
    pdf(file = paste0(output_dir, "/SVM.pdf"), width = 5, height = 5)
    print(p)
    dev.off()
    return(SVM_res)
}
