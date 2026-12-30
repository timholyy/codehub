infor <- train_data$tumor_exprs[cox_res$cox_signature, ] %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column(., "sample") %>%
    merge(., train_data$data_clinical, by = "sample")
library(survival)
library(survminer)
multi_cox_model <- as.formula(paste0("Surv(time, status) ~", str_c("`", cox_res$cox_signature, "`", collapse = "+"))) %>% coxph(data = infor)
signature_coef <- summary(multi_cox_model)$coefficients %>%
    as.data.frame() %>%
    # dplyr::rename(pvalue = `Pr(>|z|)`) %>%
    # filter(pvalue < 0.05) %>%
    rownames_to_column("signature")
