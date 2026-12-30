rm(list=ls())
# 导入函数
libSources <- list.files("/Pub/Users/cuiye/RCodes/UserCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources,source))
source("config.R",local = TRUE)

# 设置结果路径S
od = "results/6.immunotherapy/"
suppressWarnings(dir.create(od,recursive=TRUE))

# 导入数据
load("results//2.model/signature/cox_res.RData")


cohort_list <- c(
    "PMID32472114", "PMID32948859"
)
valid_filelist <- openxlsx::read.xlsx("/Pub/Data/Data_Center/idata.xlsx") %>%
    filter(`数据集名称` %in% cohort_list) %>%
    mutate(filepath = str_glue("/Pub/Data/Data_Center/{`来源数据库`}/{`版本`}/{`数据集名称`}/")) %>%
    pull(filepath)
survival_outcome_list <- c("OS", "PFS")
immunotherapy_res <- map_dfr(survival_outcome_list, function(survival_outcome) {
    res <- lapply(valid_filelist, function(valid_filepath) {
        dataset <- str_split(string = valid_filepath, pattern = "/")[[1]][7]
        load(str_glue("{valid_filepath}/clinical.RData"))
        load(str_glue("{valid_filepath}/expression.RData"))
        load(str_glue("{valid_filepath}/merged_clinical.RData"))
        # 提取表达谱
        data_exprs <- expression
        data_clinical <- merged_clinical %>% select(-Age, -Sex) %>% 
            filter(`Sample` %in% colnames(data_exprs), Sample.Type %in% "Tumor") %>%
            dplyr::rename(sample = Sample)
        if (any(colnames(data_clinical) %in% "Immunotherapy.Response.Group")) {
            # data_clinical <- data_clinical %>%
            #     mutate(`Response` = case_when(
            #         `ORR` %in% c("CR", "CRPR", "PR") ~ "R",
            #         `ORR` %in% c("SD") & (`PFS.Time` >= 360) ~ "R",
            #         `ORR` %in% c("SD") & (`PFS.Time` < 360) ~ "NoR",
            #         `ORR` %in% c("PD") ~ "NoR"
            #     ))
            data_clinical <- data_clinical %>% 
                mutate(`Response` = `Immunotherapy.Response.Group`)
        }
        data_exprs[is.na(data_exprs)] <- 0
        common_sample <- intersect(colnames(data_exprs), data_clinical$sample)
        common_gene <- intersect(rownames(data_exprs), cox_res$cox_signature)
        # model
        pca_res <- prcomp(x = data_exprs[common_gene, common_sample], retx = F, scale = T, center = F)
        exp <- pca_res$rotation %>%
            as.data.frame() %>%
            mutate(PC1PC2 = PC1 + PC2) %>%
            dplyr::select(PC1PC2) %>%
            t()
        signature_coef <- data.frame(signature = "PC1PC2", coef = 1)
        res <- immunotherapy(
            signature_coef = signature_coef, od = str_glue("{od}/{survival_outcome}"), exp = exp, clin = data_clinical,
            best_cut = FALSE, dataset = dataset, timecol = str_c(survival_outcome, ".Time"), statuscol = str_c(survival_outcome, ".Status"),
            color_fun = color_fun1, immunotherapy.responsecol = c("Response"), km_xlab = str_c(survival_outcome, " days")
        )
    })
    return(res)
})

message(crayon::red("------------6.0 icb end-------------"))


if(F){

# od <- str_glue("{out_home}/output/7.scoring_system_treatment/immunotherapy_1/")
# mkdir(od)
# load("/Pub/Data/Data_Center/data_ICB_secondary/data_clinical_ICB_list.RData")
# load("/Pub/Data/Data_Center/data_ICB_secondary/data_exprs_ICB_list.RData")
# survival_outcome_list <- c("OS", "PFS")
# immunotherapy_res <- map_dfr(survival_outcome_list, function(survival_outcome) {
#     res <- map_dfr(names(data_clinical_ICB_list), function(x) {
#         if (survival_outcome == "OS") {
#             timecol <- str_glue("{survival_outcome}_Time")
#             statucol <- str_glue("{survival_outcome}_Status")
#         } else if (survival_outcome == "PFS") {
#             timecol <- str_glue("{survival_outcome}_time")
#             statucol <- survival_outcome
#         } else {
#             timecol <- "time"
#             statucol <- "statu"
#         }
#         # 提取数据
#         data_exprs <- data_exprs_ICB_list[[x]]
#         data_clinical <- data_clinical_ICB_list[[x]] %>%
#             dplyr::select(PID, any_of(c(timecol, statucol)), Response_infor) %>%
#             filter(`PID` %in% colnames(data_exprs)) %>%
#             dplyr::rename(sample = PID) %>%
#             mutate(use_Response = case_when(
#                 `Response_infor` == 0 ~ "IC0",
#                 `Response_infor` == 1 ~ "IC1",
#                 `Response_infor` == 2 ~ "IC2"
#             ))
#         pca_res <- prcomp(x = data_exprs[cox_res$cox_signature, colnames(data_exprs) %in% data_clinical$sample] %>% na.omit(), retx = F, scale = T, center = F)
#         exp <- pca_res$rotation %>%
#             as.data.frame() %>%
#             mutate(PC1PC2 = PC1 + PC2) %>%
#             dplyr::select(PC1PC2) %>%
#             t()
#         res <- immunotherapy(
#             signature_coef = signature_coef, od = str_glue("{od}/{survival_outcome}"), exp = exp, clin = data_clinical,
#             best_cut = TRUE, dataset = x, timecol = timecol, statuscol = statucol,
#             color_fun = color_fun1, immunotherapy.responsecol = c("use_Response"), km_xlab = str_c(survival_outcome, " days")
#         )
#         if (!is.null(res$infor)) {
#             return(res$infor %>% mutate(survival_outcome = survival_outcome))
#         } else {
#             data.frame()
#         }
#     })
#     return(res)
# })

# od <- str_glue("{out_home}/output/7.scoring_system_treatment/immunotherapy_2/")
# mkdir(od)
# setfile <- list.files("/Pub/Data/Data_Center/Dataset_ICB/", recursive = TRUE, full.names = TRUE, pattern = "\\.RData$")
# survival_outcome_list <- c("OS", "PFS")
# immunotherapy_res <- map_dfr(survival_outcome_list, function(survival_outcome) {
#     res <- lapply(setfile, function(x) {
#         # x <- setfile[4]
#         dataset <- load(x)
#         data_list <- get0(dataset)
#         # 提取数据
#         data_exprs <- data_list$data_exprs
#         data_clinical <- data_list$data_clinical %>%
#             filter(sample %in% colnames(data_exprs))
#         if(any(colnames(data_clinical) %in% "status")){
#             colnames(data_clinical)[colnames(data_clinical) == "status"] <- "raw_status"
#         }
#         if(any(colnames(data_clinical) %in% "time")){
#             colnames(data_clinical)[colnames(data_clinical) == "time"] <- "raw_time"
#         }

#         pca_res <- prcomp(x = data_exprs[cox_res$cox_signature, colnames(data_exprs) %in% data_clinical$sample] %>% na.omit(), retx = F, scale = T, center = F)
#         exp <- pca_res$rotation %>%
#             as.data.frame() %>%
#             mutate(PC1PC2 = PC1 + PC2) %>%
#             dplyr::select(PC1PC2) %>%
#             t()
#         res <- immunotherapy(
#             signature_coef = signature_coef, od = str_glue("{od}/{survival_outcome}"), exp = exp, clin = data_clinical,
#             best_cut = FALSE, dataset = dataset, timecol = str_c(survival_outcome, ".time"), statuscol = survival_outcome,
#             color_fun = color_fun1, immunotherapy.responsecol = c("Response"), km_xlab = str_c(survival_outcome, " days")
#         )
#         # if (!is.null(res$infor)) {
#         #     return(res$infor %>% mutate(survival_outcome = survival_outcome))
#         # } else {
#         #     data.frame()
#         # }
#     })
#     return(res)
# })
}