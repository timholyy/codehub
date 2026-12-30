#' @TODO model evaluation
#' @description 模型效能评估：KM、单因素cox、多因素cox、C-index、RMSTratio、ROC
#' @param score 模型得分，行名为样本
#' @param clinical 临床信息表，包含一列或多列临床指标，以及列名为time和status的生存时间、生存状态列
#' @param columns 临床信息表中的某几列列名，指定用于单因素cox、多因素cox的临床指标
#' @param method 得分分组方式，可选：median, mean, max_stat
#' @param title 数据集编号，用于标注在结果图中
#' @param od 文件保存目录
#' @return list对象，包含样本分组、单因素cox结果数据框、多因素cox结果数据框、AUC、C-index、RMSTratio
#' 生成文件：样本分组、KM、单因素cox结果、多因素cox结果、time-dependent ROC
#' @examples model_evaluation(score = tcga_score, clinical = tcga_data$data_clinical, 
#'              columns = c("Age", "Gender", "Stage"), method = "median", title = "TCGA", od = "./")
#' @author fuxj

model_evaluation <- function(score, clinical, columns, method = "median", title, od){
  if(!dir.exists(od)){
    dir.create(od)
  }
  # 导入R包
  library(tidyverse)
  library(survival)
  library(survminer)
  library(pROC)
  library(Hmisc)
  library(survRM2)
  library(survivalROC)
  library(plyr)
  library(timeROC) # time-dependent ROC（原代码 source 了外部 /Pub/Users/fuxj/.../vis_roc_time.R，该文件不在库内）

  # 合并数据
  dat <- merge(score, clinical, by = "row.names") %>%
    column_to_rownames(var = "Row.names")
  if(method == "median"){
    cut_value <- median(dat[, 1])
  }else if(method == "mean"){
    cut_value <- mean(dat[, 1])
  }else if(method == "max_stat"){
    cut_value <- surv_cutpoint(dat, time = "time", event = "status", variables = colnames(score)[1], minprop = 0.2)$cutpoint$cutpoint
  }
  dat$group <- cut(dat[, 1], breaks = c(-Inf, cut_value, Inf), labels = c("Low", "High"))
  write.table(dat, str_glue("{od}/model_group_{title}.txt"), col.names = NA, sep = "\t", quote = F)
  # KMplot
  fit <- survfit(Surv(time, status) ~ group, data = dat)
  plots <- ggsurvplot(fit, data = dat, conf.int = T, pval = TRUE, legend.title = "",
    xlab = "OS time", palette = c("#7AACD5", "#DF5E61"), surv.median.line = "hv", risk.table = T, 
    title = title, cumevents = F, legend.labs = levels(dat$group))
  pdf(str_glue("{od}/KM_{title}.pdf"), height = 5, width = 5, onefile = F)
  print(plots)
  dev.off()
  # unicox
  unicox_frame <- matrix(ncol = 4)
  all_columns <- c(columns, "group")
  for (x in all_columns) {
    x_fit <- as.formula(paste0("Surv(time, status) ~ ", x))
    x_cox <- coxph(x_fit, data = dat)
    x_summary <- summary(x_cox)
    if (nrow(x_summary$coefficients)==1) {
      unicox_frame <- rbind(unicox_frame, c(x_summary$sctest[3], x_summary$coefficients[, 2], x_summary$conf.int[, 3:4]))
      rownames(unicox_frame)[nrow(unicox_frame)] <- rownames(x_summary$coefficients)
    }else{
       unicox_frame <- rbind(unicox_frame, cbind(x_summary$coefficients[, c(5,2)], x_summary$conf.int[, 3:4]))
    }
  }
  unicox_frame <- as.data.frame(unicox_frame[-1, ], row.names = all_columns)
  colnames(unicox_frame) <- c('pvalue', 'HR', 'lower95', 'upper95')
  write.table(unicox_frame, str_glue("{od}/model_unicox_{title}.txt"), col.names = NA, sep = "\t", quote = F)
  # multicox
  fit <- coxph(Surv(time, status) ~ ., data = dat[, c(all_columns, "time", "status")])
  multicox_result <- summary(fit)
  multicox_frame <- data.frame(
    pvalue = multicox_result$coefficients[,5],
    HR = multicox_result$conf.int[,1],
    lower95 = multicox_result$conf.int[,3],
    upper95 = multicox_result$conf.int[,4]
  )
  write.table(multicox_frame, str_glue("{od}/model_multicox_{title}.txt"), col.names = NA, sep = "\t", quote = F)
  # time-dependent ROC（原调用 vis_roc_time.R 的 do_roc_time()/plot_roc_time()，改为直接用 timeROC 计算并画图）
  td_times <- c(365, 1095, 1825)
  roc_res <- timeROC::timeROC(
    T = dat$time, delta = dat$status, marker = dat[, 1], cause = 1,
    weighting = "marginal", times = td_times, ROC = TRUE, iid = FALSE
  )
  roc_df <- do.call(rbind, lapply(seq_along(td_times), function(i) {
    data.frame(fpr = roc_res$FP[, i], tpr = roc_res$TP[, i],
               year = paste0("AUC at ", td_times[i] / 365, " year = ", round(roc_res$AUC[i], 3)))
  }))
  p_roc <- ggplot(roc_df, aes(x = fpr, y = tpr, colour = year)) +
    geom_line(linewidth = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey") +
    scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3")) +
    labs(x = "1-Specificity", y = "Sensitivity", colour = NULL) +
    theme_bw() + theme(legend.position = c(0.65, 0.2), legend.background = element_blank())
  ggsave(str_glue("{od}/model_ROC_{title}.pdf"), p_roc, width = 5, height = 4)
  # basic ROC
  auc_res <- roc(dat[, "status"] ~ dat[, 1])
  # C-index
  cindex_res <- rcorr.cens(x = dat[, 1], S = Surv(dat[, "time"], dat[, "status"]))
  # RMST ratio
  dat <- dat %>% mutate(class = ifelse(group == "Low", 0, 1))
  rmst_res <- rmst2(time = dat[, "time"], status = dat[, "status"], arm = dat[, "class"])
  rmst_ratio_res <- rmst_res$RMST.arm1$rmst[1]/rmst_res$RMST.arm0$rmst[1]
  # return
  res <- list(group = dat, unicox = unicox_frame, multicox = multicox_frame, 
    auc = auc_res, cindex = cindex_res[1], rmst = rmst_ratio_res)
  return(res)
}

