#' @TODO 计算样本免疫特征得分，比较样本间免疫特征的差异
#' @title ### 计算样本免疫特征得分，比较样本间免疫特征的差异
#' @details 调用了immune_score、export、characteristics_plot_by_group、characteristics_plot_by_score四个外部函数
#' @description 利用表达谱矩阵计算免疫浸润，根据样本分组，比较不同分组间免疫得分差异；根据样本得分，比较得分与免疫得分的相关性
#' @param exp 输入表达谱矩阵，行为基因，列为样本。需要输入log后的表达矩阵，建议使用FPKM/TPM
#' \> head(exp[,1:5])
#'         TCGA-B7-5818 TCGA-BR-4187 TCGA-BR-4201 TCGA-BR-4253 TCGA-BR-4256
#' MT-CO1      15.18012     15.55806     14.60960     14.63728     15.23528
#' MT-CO3      14.75536     15.19199     14.55337     13.54925     14.30425
#' MT-ND4      14.19637     15.61564     15.80262     14.98329     14.83764
#' MT-CO2      15.10790     15.50514     15.43261     14.52009     14.65806
#' MT-RNR2     14.22690     14.71157     13.48096     13.32553     13.55689
#' MT-CYB      13.28275     14.97007     14.80949     13.47687     13.53390
#' @param arrays 逻辑值，是否为芯片，默认为False
#' @param perm 逻辑值，确定cibersort置换检验的次数，类似蒙特卡罗方法，默认200
#' @param group_list 向量，确定timer方法肿瘤/对照分组情况，such as, group_list = rep("skcm",dim(data)[2])
#' @param tumor 逻辑值，确定quantiseq样本类型，默认为True
#' @param scale_mrna 逻辑值，确定quantiseq是否对不同细胞类型的mRNA含量的校正，默认为TRUE
#' @param outdir 向量，结果输出路径
#' @param ssgsea_geneSets 列表，用于ssgsea分析的基因列表，如果为NULL则默认为常用的28种
#' data <- openxlsx::read.xlsx("/Pub/Data/Data_Center/GeneSet/immune_features/28type_from_dio10.1016_j.celrep.2016.12.019_for_ssGSEA.xlsx", sheet = 1, colNames = T)
#' ssgsea_geneSets <- split(as.matrix(data)[, 1], data[, 2])
#' @param method 免疫得分方法选择，包括"cibersort", "epic", "mcpcounter", "xcell", "estimate", "timer", "quantiseq", "ips", "ssgsea"；如果包含ssgsea，则ssgsea_geneSets不能为空
#' @param Group 样本分组信息，数据框，行名为样本，只提取第一列的信息作为分组列；如果为NULL，则不进行分组比较
#' > head(Group)
#'                 Group
#' TCGA-EJ-5519-01A     A
#' TCGA-HC-7211-01A     A
#' TCGA-Y6-A8TL-01A     A
#' TCGA-EJ-5504-01A     A
#' TCGA-HC-8265-01A     A
#' TCGA-VN-A88O-01A     A
#' @param Score 样本得分信息，数据框，行名为样本，只提取第一列的信息作为得分值；如果为NULL，则不进行得分比较
#' > head(Score)
#'                 Score
#' TCGA-EJ-5519-01A     1.34
#' TCGA-HC-7211-01A     2.56
#' TCGA-Y6-A8TL-01A     1.83
#' TCGA-EJ-5504-01A     3.2
#' TCGA-HC-8265-01A     4.63
#' TCGA-VN-A88O-01A     9.23
#' @param cor_method 向量，相关性方法，默认spearman
#' @param color_fun 向量，颜色代码列表，用于分组的颜色，默认为color_fun2
#' \>color_fun2
#' "#E41A1C" "#377EB8" "#FF7F00" "#4DAF4A" "#F781BF" "#984EA3" "#FFFF33"
#' @return *list*
#' @examples immune_module(
#'     exp = exp, arrays = FALSE, perm = 200, group_list = NULL, cor_method = "spearman",
#'     tumor = TRUE, scale_mrna = TRUE, color_fun = color_fun2, ssgsea_geneSets = ssgsea_geneSets,
#'     method = c("cibersort", "epic", "mcpcounter", "xcell", "estimate", "ips", "ssgsea"),
#'     Group = model_res$Group, Score = model_res$Score, outdir = str_glue("{outdir}/immunocyte_infiltration/")
#' )
#' @author *CY*
#'
immune_module <- function(exp = NULL, arrays = FALSE, perm = 200, group_list = NULL, cor_method = "spearman",
                          tumor = TRUE, scale_mrna = TRUE, color_fun = color_fun2, ssgsea_geneSets = NULL,
                          method = c("cibersort", "epic", "mcpcounter", "xcell", "estimate", "timer", "quantiseq", "ips", "ssgsea"),
                          Group = NULL, Score = NULL, outdir = NULL) {
    if (!dir.exists(outdir)) {
        dir.create(outdir, recursive = TRUE)
    }
    # 计算免疫score
    immune_score_res <- immune_score(
        exp = exp, arrays = arrays, perm = perm, group_list = group_list,
        tumor = tumor, scale_mrna = scale_mrna, method = method, outdir = outdir, ssgsea_geneSets = ssgsea_geneSets
    )
    save(immune_score_res, file = sprintf("%s/immune_score_res.RData", outdir))
    # 绘图
    if (!is.null(Group)) {
        lapply(names(immune_score_res), function(x) {
            characteristics_plot_by_group(characteristics_score = immune_score_res[[x]], Group = Group, outdir = outdir, type = x, color_fun = color_fun)
            return(NULL)
        })
    }
    if (!is.null(Score)) {
        lapply(names(immune_score_res), function(x) {
            characteristics_plot_by_score(characteristics_score = immune_score_res[[x]], Score = Score, outdir = outdir, type = x, cor_method = cor_method)
            return(NULL)
        })
    }
    return(immune_score_res)
}