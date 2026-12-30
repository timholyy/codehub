rm(list = ls())
# 导入函数
libSources <- list.files("/Pub/Users/cuiye/RCodes/UserCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
source("src/0.config.R")

# 设置结果路径
od <- "results/2.model/signature/"
suppressWarnings(dir.create(od, recursive = TRUE))
conflict_prefer("rename", "dplyr")
# 导入数据
load("data/train_data.RData")
load("results/2.model/signature/cox_res.RData")
cox_tibble <- cox_res$coxResult
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(survminer))
model <- parameter_list$model
if (model == "lasso") { # lasso-cox建模
    signature_coef <- lasso_model(
        timecol = paste0(parameter_list$train_survival_outcome[1], ".Time"),
        statuscol = paste0(parameter_list$train_survival_outcome[1], ".Status"),
        signaturelist = cox_res$cox_signature,
        od = od,
        exp = train_data$tumor_exprs,
        clin = train_data$data_clinical,
        signaturetype = "cox_gene"
    )
} else if (model == "multicox" && length(cox_res$cox_signature) < 50) { # 多元cox系数建模
    infor <- train_data$tumor_exprs[cox_res$cox_signature, ] %>%
        t() %>%
        as.data.frame() %>%
        rownames_to_column(., "sample") %>%
        merge(., train_data$data_clinical, by = "sample")
    SUV <- parameter_list$train_survival_outcome[1]
    multi_cox_model <- as.formula(str_glue("Surv({SUV}.Time,{SUV}.Status)~{str_c('`', cox_res$cox_signature, '`', collapse ='+')}")) %>%
        coxph(data = infor)
    signature_coef <- summary(multi_cox_model)$coefficients %>%
        as.data.frame() %>%
        # dplyr::rename(pvalue = `Pr(>|z|)`) %>%
        # filter(pvalue < 0.05) %>%
        rownames_to_column("signature")
} else if (model == "PCA2") {
    HR_high_genes <- cox_tibble %>%
        dplyr::filter(HR > 1) %>%
        rownames()
    HR_low_genes <- cox_tibble %>%
        dplyr::filter(HR < 1) %>%
        rownames()
    p_load(FactoMineR)
    pcaH <- PCA(X = train_data$tumor_exprs[HR_high_genes, ] %>% t(), graph = FALSE, ncp = 2)
    pcaL <- PCA(X = train_data$tumor_exprs[HR_low_genes, ] %>% t(), graph = FALSE, ncp = 2)
    score <- pcaH$ind$contrib[, 1] + pcaH$ind$contrib[, 2] - pcaL$ind$contrib[, 1] - pcaL$ind$contrib[, 2]
    exprs <- data.frame(PC1PC2 = score) %>% t()
} else if (model == "PCA1") {
    pca_res <- prcomp(x = data_exprs[common_gene, common_sample], retx = F, scale = T, center = center)
    exprs <- pca_res$rotation %>%
        as.data.frame() %>%
        mutate(PC1PC2 = PC1 + PC2) %>%
        dplyr::select(PC1PC2) %>%
        t()
} else {
    stop(crayon::bgRed(paste0("不支持所选建模方法:", parameter_list$model, " 或者建模基因过多")))
}

if (str_detect(parameter_list$model, pattern = "PCA")) {
    signature_coef <- tibble(signature = "PC1PC2", coef = 1)
} else {
    exprs <- train_data$tumor_exprs
}
train_model_res <- modelscore_km_roc(
    timecol = paste0(parameter_list$train_survival_outcome[1], ".Time"),
    statuscol = paste0(parameter_list$train_survival_outcome[1], ".Status"),
    signature_coef = signature_coef,
    od = str_glue("{od}/train/"),
    roc_time = parameter_list$roc_time,
    no_roc_pheatmap = F,
    exp = exprs,
    clin = train_data$data_clinical,
    dataset = parameter_list$train_cohort,
    xlab = str_c(parameter_list$train_survival_outcome, " days")
)

save(train_model_res, file = str_glue("{od}/train_model_res.RData"))
save(signature_coef, file = str_glue("{od}/signature_coef.RData"))
# 评分系统的预后独立性
source("src/functions/v_uni_multi_cox.R")
res <- v_uni_multi_cox(
    timecol = paste0(parameter_list$train_survival_outcome[1], ".Time"),
    statuscol = paste0(parameter_list$train_survival_outcome[1], ".Status"),    
    od = str_glue("{od}/train/"),
    infor = train_model_res$Group %>% rownames_to_column("sample") %>% merge(., train_data$data_clinical) %>% rename(Score = Group),
    factors = c(parameter_list$clinical_feature_list, "Score"),
    dataset = parameter_list$train_cohort, coxp = 1, w = 10
)
