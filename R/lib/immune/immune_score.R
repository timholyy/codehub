#' @TODO 利用表达谱矩阵计算免疫浸润 by IOBR
#' @title ### 计算免疫得分
#' @param exp 输入表达谱矩阵，行为基因，列为样本。需要输入log后的表达矩阵，建议使用FPKM/TPM
#' \> head(exp[,1:5])
#'         TCGA-B7-5818 TCGA-BR-4187 TCGA-BR-4201 TCGA-BR-4253 TCGA-BR-4256
#' MT-CO1      15.18012     15.55806     14.60960     14.63728     15.23528
#' MT-CO3      14.75536     15.19199     14.55337     13.54925     14.30425
#' MT-ND4      14.19637     15.61564     15.80262     14.98329     14.83764
#' MT-CO2      15.10790     15.50514     15.43261     14.52009     14.65806
#' MT-RNR2     14.22690     14.71157     13.48096     13.32553     13.55689
#' MT-CYB      13.28275     14.97007     14.80949     13.47687     13.53390
#'
#' @param arrays 逻辑值，是否为芯片，默认为False
#' @param perm 逻辑值，确定cibersort置换检验的次数，类似蒙特卡罗方法，默认200
#' @param group_list 向量，确定timer肿瘤/对照分组情况，such as, group_list = rep("skcm",dim(data)[2])
#' @param tumor 逻辑值，确定quantiseq样本类型，默认为True
#' @param scale_mrna 逻辑值，确定quantiseq是否对不同细胞类型的mRNA含量的校正
#' @param outdir 向量，结果输出路径
#' @param ssgsea_geneSets 列表，用于ssgsea分析的基因列表，如果为NULL则默认为常用的28种
#' data <- openxlsx::read.xlsx("/Pub/Users/cuiye/database/geneSet/28type_from_dio10.1016_j.celrep.2016.12.019_for_ssGSEA.xlsx", sheet = 1, colNames = T)
#' ssgsea_geneSets <- split(as.matrix(data)[, 1], data[, 2])
#' @param ssgsea_norm 逻辑向量，当使用ssgsea算法时是否进行标准化，默认为TRUE
#' @param method 免疫得分方法选择，包括"cibersort", "epic", "mcpcounter", "xcell", "estimate", "timer", "quantiseq", "ips", "ssgsea"；如果包含ssgsea，则ssgsea_geneSets不能为空
#' @return *list*
#' @examples
#' @author *CY*
#'
immune_score <- function(exp = NULL, arrays = FALSE, perm = 200, group_list = NULL,
    tumor = TRUE, scale_mrna = TRUE, outdir = NULL, ssgsea_geneSets = NULL, ssgsea_norm = TRUE,
    method = c("cibersort", "epic", "mcpcounter", "xcell", "estimate", "timer", "quantiseq", "ips", "ssgsea")) {
    if (!dir.exists(outdir)) {
        dir.create(outdir, recursive = TRUE)
    }
    characteristics_score_res <- list()
    # 计算免疫signature浸润
    suppressPackageStartupMessages(library(IOBR))
    for (i in method) {
        if (i == "cibersort") {
            res <- deconvo_tme(eset = as.data.frame(exp), method = "cibersort", arrays = arrays, perm = perm) %>%
                dplyr::rename(Sample = ID) %>%
                dplyr::select(Sample:Neutrophils_CIBERSORT)
            colnames(res) <- gsub("_CIBERSORT", "", colnames(res)) # 22种
            colnames(res) <- gsub("_", " ", colnames(res))
            x <- res %>% dplyr::select(-Sample)
            cn <- colnames(x)[apply(x,2,sum)>0]
            res %<>% dplyr::select(Sample,all_of(cn))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "epic") {
            res <- deconvo_tme(eset = as.data.frame(exp), method = "epic", arrays = arrays) %>% dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_EPIC", "", colnames(res)) # 8种
            colnames(res) <- gsub("_", " ", colnames(res))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "mcpcounter") {
            res <- deconvo_tme(eset = exp, method = "mcpcounter") %>% dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_MCPcounter", "", colnames(res)) # 10种
            colnames(res) <- gsub("_", " ", colnames(res))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "xcell") {
            res <- deconvo_tme(eset = as.data.frame(exp), method = "xcell", arrays = arrays) %>% dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_xCell", "", colnames(res)) # 67种
            colnames(res) <- gsub("_", " ", colnames(res))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "estimate") {
            res <- deconvo_tme(eset = as.data.frame(exp), method = "estimate") %>% dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_estimate", "", colnames(res)) # 4种
            colnames(res) <- gsub("_", " ", colnames(res))
            # res <- res %>% dplyr::select(-TumorPurity)
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "timer") {
            res <- deconvo_tme(eset = as.data.frame(exp), method = "timer", group_list = group_list) %>% dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_TIMER", "", colnames(res)) # 6种
            colnames(res) <- gsub("_", " ", colnames(res))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "quantiseq") {
            res <- deconvo_tme(eset = as.data.frame(exp), tumor = tumor, arrays = arrays, scale_mrna = scale_mrna, method = "quantiseq") %>%
                dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_quantiseq", "", colnames(res)) # 11种
            colnames(res) <- gsub("_", " ", colnames(res))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "ips") {
            res <- deconvo_tme(eset = as.data.frame(exp), method = "ips", plot = FALSE) %>% dplyr::rename(Sample = ID)
            colnames(res) <- gsub("_IPS", "", colnames(res)) # 6种
            colnames(res) <- gsub("_", " ", colnames(res))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
        if (i == "ssgsea"|i == "gsva" ) {
            if (is.null(ssgsea_geneSets)) {
                data <- readxl::read_xlsx(str_glue(("{DATAHUB}/Gene_Sets/immune_features/28celltype_gene_PMID28052254.xlsx")),skip=2)
                ssgsea_geneSets <- split(as.matrix(data)[, 1], data[, 2])
            }
            suppressPackageStartupMessages(library(GSVA))
            res <- gsva(
                expr = as.matrix(exp), gset.idx.list = ssgsea_geneSets, kcdf = "Gaussian", method = i,
                abs.ranking = TRUE, min.sz = 2, ssgsea.norm = ssgsea_norm
            ) %>%
                t() %>%
                as.data.frame() %>%
                rownames_to_column(var = "Sample") # 28种
            colnames(res) <- gsub("_", " ", colnames(res))
            x <- res %>% dplyr::select(-Sample)
            cn <- colnames(x)[apply(x,2,sum)>0]
            res %<>% dplyr::select(Sample,all_of(cn))
            write.table(res, file = sprintf("%s/SupplementaryTable_%s.txt", outdir, i), sep = "\t", col.names = TRUE, row.names = FALSE)
            characteristics_score_res[[i]] <- res
        }
    }
    return(characteristics_score_res)
}