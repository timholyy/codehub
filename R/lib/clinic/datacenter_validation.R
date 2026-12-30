#' @TODO 根据指定的癌型，循环遍历数据进行验证
#' @title 循环遍历数据进行验证(PCA方法以及普通的方法)
#' @description
#' @param signature_coef 数据框，包含两列signature和coef，模型的signature以及对应的系数coef；如果是PCA方法，则提供的是用于PCA分析的基因，基因的coef可以随意设置，不影响结果
#' @param cox_tibble 数据框 包括rownames是基因、HR列；用于PCA2方法根据HR筛选基因
#' @param no_roc_pheatmap 逻辑值，是否关闭 ROC 热图（传给 modelscore_km_roc），默认 TRUE
#' @param od 结果输出路径
#' @param cancer 字符串，TCGA癌症简写，比如BRCA，一次只能填写一个
#' @param outcome_list 向量，对哪包含的临床随访信息进行遍历
#' @param version 字符串，版本，默认v1
#' @param roc_time ROC曲线生存时间节点，单位为年
#' @param best_cut 是否最优分组，默认FALSE
#' @param prognostic_independence 逻辑向量，是否进行预后独立性分析，默认FALSE
#' @param factors 字符串向量，用于独立性分析的临床特征,默认为c("Stage", "Age", "Gender")，不需要单独写Score
#' @param method 字符向量，默认lasso，如果使用PCA的方式，则这里写成"PCA或PCA2" #PCA方法是cox基因PC1+PC2，PCA2方法是cox基因HR>1的PC1+PC2减去cox基因HR<1的PC1+PC2
#' @param cohort_list 字符向量，验证集队列向量，默认NULL；如果指定的话，则只对指定队列进行验证
#' @param center 逻辑值，PCA分析的参数，默认为F（异常点多的情况下建议用F）
#' @param xlab 字符串，生存曲线x轴坐标，默认为"days"
#' @param surtime_unit 数值，转换成year的时间刻度，比如说输入的临床信息表里是天，这里则写365、月则写30
#' @param alias_substitution 逻辑值，是否进行别名替换，默认为TRUE
#' @return *list*
#' @examples
#' @author *CY*
#'
datacenter_validation <- function(signature_coef = NULL, od = getwd(), cancer = NULL, cox_tibble = NULL,
                                  no_roc_pheatmap = TRUE,
                                  outcome_list = c("OS", "PFS", "DFS", "DFI", "DSS", "PFI", "MFS", "RFS", "BCR"),
                                  version = "v1", roc_time = c(1, 3, 5), best_cut = FALSE,
                                  prognostic_independence = FALSE, factors = c("Stage", "Age", "Gender"),
                                  method = "lasso", cohort_list = NULL, center = FALSE,# xlab = "days", 
                                  surtime_unit = 365, alias_substitution = TRUE) {
    suppressPackageStartupMessages(library(tidyverse))
    suppressPackageStartupMessages(library(magrittr))
    # 检查目录
    mkdir(od)
    # 基因别名表（原为文件末尾顶层 load(paste0(Code_Center,"/previous_name.RData"))）
    if (alias_substitution && !exists("previous_name")) {
        load(file.path(CODE_DATA, "previous_name.RData"))
    }
    idata <- switch(version,
        v1 = readxl::read_xlsx(file.path(Data_Center, "idata.xlsx")),
        v2 = readxl::read_xlsx(file.path(Data_Center, "idata_v2.xlsx"))
    )
    if (is.null(cohort_list)) {
        valid_filelist <- idata %>%
            dplyr::filter(`癌症名称` %in% cancer) %>%
            dplyr::mutate(filepath = str_glue("{Data_Center}/{`来源数据库`}/{`版本`}/{`数据集名称`}/")) %>%
            dplyr::pull(filepath)
    } else {
        valid_filelist <- idata %>%
            # filter(`癌症名称` == cancer, `数据类型` == "基因表达", `版本` == edition) %>%
            dplyr::filter(`数据集名称` %in% cohort_list) %>%
            dplyr::mutate(filepath = str_glue("{Data_Center}/{`来源数据库`}/{`版本`}/{`数据集名称`}/")) %>%
            dplyr::pull(filepath)
    }
    message("exsit valid num is ", length(valid_filelist))
    # 模型遍历
    suffix <- switch(version,
        v1 = "RData",
        v2 = "Rdata"
    )
    valid_model_res <- map_dfr(valid_filelist, function(valid_filepath) {
        dataset <- basename(valid_filepath) # 原 str_split(...)[[1]][7] 依赖写死路径层级
        load(str_glue("{valid_filepath}/clinical.{suffix}"))
        load(str_glue("{valid_filepath}/expression.{suffix}"))
        # 提取表达谱
        data_exprs <- expression
        # 别名替换
        if (alias_substitution) {
            previous_name <- previous_name %>% dplyr::filter(PreviousORAliasSymbols %in% signature_coef$signature)
            if (nrow(previous_name) > 0) {
                for (i in 1:nrow(previous_name)) {
                    if (any(rownames(data_exprs) == previous_name[i, "PreviousORAliasSymbols"]) & (sum(rownames(data_exprs) == previous_name[i, "ApprovedSymbol"]) < 1)) {
                        rownames(data_exprs)[rownames(data_exprs) == previous_name[i, "PreviousORAliasSymbols"]] <- previous_name[i, "ApprovedSymbol"]
                    }
                }
            }
        }
        # if(any(rownames(data_exprs) == "PLEKHQ1")){
        #     rownames(data_exprs)[rownames(data_exprs) == "PLEKHQ1"] <- "PLEKHO2"
        # }
        # if(any(rownames(data_exprs) == "SCOTIN")){
        #     rownames(data_exprs)[rownames(data_exprs) == "SCOTIN"] <- "SHISA5"
        # }
        # if(any(rownames(data_exprs) == "PTPNS1")){
        #     rownames(data_exprs)[rownames(data_exprs) == "PTPNS1"] <- "SIRPA"
        # }
        if (any(rownames(data_exprs) == "NOP5/NOP58")) {
            rownames(data_exprs)[rownames(data_exprs) == "NOP5/NOP58"] <- "NOP58"
        }
        # if(any(rownames(data_exprs) == "FAM65A")){
        #     rownames(data_exprs)[rownames(data_exprs) == "FAM65A"] <- "RIPOR1"
        # }
        # if(any(rownames(data_exprs) == "MSTP006")){
        #     rownames(data_exprs)[rownames(data_exprs) == "MSTP006"] <- "PGM2"
        # }
        # if(any(rownames(data_exprs) == "C3orf23")){
        #     rownames(data_exprs)[rownames(data_exprs) == "C3orf23"] <- "TCAIM"
        # }

        data_clinical <- clinical %>%
            dplyr::filter(`Sample` %in% colnames(data_exprs), Sample.Type %in% "Tumor") %>%
            dplyr::rename(sample = Sample)
        if (any(colnames(data_clinical) %in% "Age")) {
            data_clinical <- clinical_pro_v2(input_clin = data_clinical, agecol = "Age")
        }
        data_exprs[is.na(data_exprs)] <- 0
        common_sample <- intersect(colnames(data_exprs), data_clinical$sample)
        common_gene <- intersect(rownames(data_exprs), signature_coef$signature)
        next_step <- 0
        if (method == "lasso" & length(common_gene) >= 1) {
            next_step <- 1
        } else if (method == "PCA" & length(common_gene) >= 5) {
            pca_res <- prcomp(x = data_exprs[common_gene, common_sample], retx = F, scale = T, center = center)
            pca_res <- pca_res$rotation %>%
                as.data.frame() %>%
                mutate(PC1PC2 = PC1 + PC2) %>%
                dplyr::select(PC1PC2) %>%
                t()
            signature_coef <- data.frame(signature = "PC1PC2", coef = 1)
            next_step <- 1
        } else if (method == "PCA2" & length(common_gene) >= 5) {
            cox_tibble <- cox_tibble[common_gene, ] # PCA2是风险基因PCA减去保护基因PCA
            HR_high_genes <- cox_tibble %>%
                dplyr::filter(HR > 1) %>%
                rownames()
            HR_low_genes <- cox_tibble %>%
                dplyr::filter(HR < 1) %>%
                rownames()
            pcaH <- princomp(x = train_data$tumor_exprs[HR_high_genes, ]) # 如果样本小与基因数，则报错
            pcaL <- princomp(x = train_data$tumor_exprs[HR_low_genes, ])
            score <- pcaH$scores[, 1] + pcaH$scores[, 2] - pcaL$scores[, 1] - pcaL$scores[, 2]
            pca_res <- data.frame(PC1PC2 = score)
            pca_res %<>% t()
            signature_coef <- tibble(signature = "PC1PC2", coef = 1)
            next_step <- 1
        }
        if (str_detect(method, "PCA") && next_step == 1) {
            exprs <- pca_res
        } else if (next_step == 1) {
            exprs <- data_exprs
        }
        if (next_step == 1) {
            model_res <- map_dfr(outcome_list, function(survival_outcome) {
                if (any(colnames(data_clinical) %in% str_glue("{survival_outcome}.Time")) & any(colnames(data_clinical) %in% str_glue("{survival_outcome}.Status"))) {
                    res <- modelscore_km_roc(
                        signature_coef = signature_coef, outdir = str_glue("{od}/{survival_outcome}/"),
                        exp = exprs, clin = data_clinical,
                        dataset = dataset, roc_time = roc_time,
                        no_roc_pheatmap = no_roc_pheatmap,
                        best_cut = best_cut,
                        timecol = str_glue("{survival_outcome}.Time"), statuscol = str_glue("{survival_outcome}.Status"),
                        xlab = str_glue("{survival_outcome} days")
                    )
                    if (!is.null(res)) {
                        return_res <- res$infor %>% mutate(survival_outcome = survival_outcome, cancer = cancer, common_gene_num = length(common_gene))
                        if (prognostic_independence) {
                            uni_multi_cox(
                                outdir = str_glue("{od}/{survival_outcome}/"), infor = res$Group %>%
                                    rownames_to_column("sample") %>% dplyr::rename(Score = Group) %>%
                                    merge(., data_clinical), factors = c(factors, "Score"), dataset = dataset, coxp = 0.05, w = 10,
                                timecol = str_glue("{survival_outcome}.Time"), statuscol = str_glue("{survival_outcome}.Status")
                            )
                        }
                    } else {
                        return_res <- data.frame()
                    }
                } else {
                    return_res <- data.frame()
                }
                return(return_res)
            })
            return(model_res)
        } else {
            return(data.frame())
        }
    })
    return(valid_model_res)
}
