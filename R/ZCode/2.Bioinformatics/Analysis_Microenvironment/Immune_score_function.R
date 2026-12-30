#' @TODO 利用表达谱矩阵计算免疫浸润 by IOBR
#' @param  input_exprs 输入表达谱矩阵，行为基因，列为样本。需要输入未log2+1的表达矩阵，建议使用TPM，如果是count使用IOBR::count2tpm转化
# > head(input_exprs[,1:5])
#         TCGA-B7-5818 TCGA-BR-4187 TCGA-BR-4201 TCGA-BR-4253 TCGA-BR-4256
# MT-CO1      15.18012     15.55806     14.60960     14.63728     15.23528
# MT-CO3      14.75536     15.19199     14.55337     13.54925     14.30425
# MT-ND4      14.19637     15.61564     15.80262     14.98329     14.83764
# MT-CO2      15.10790     15.50514     15.43261     14.52009     14.65806
# MT-RNR2     14.22690     14.71157     13.48096     13.32553     13.55689
# MT-CYB      13.28275     14.97007     14.80949     13.47687     13.53390
#
#' @param  arrays 逻辑值，是否为芯片，默认为False
#' @param  perm 逻辑值，确定cibersort置换检验的次数，类似蒙特卡罗方法，默认200
#' @param  group_list 向量，确定timer肿瘤/对照分组情况，such as, group_list = rep("skcm",dim(data)[2])
#' @param  tumor 逻辑值，确定quantiseq样本类型，默认为True
#' @param  scale_mrna 逻辑值，确定quantiseq是否对不同细胞类型的mRNA含量的校正
#
#' @returnType list
#' @return 八种常用免疫浸润计算结果
#' 
#' @author XYT
#' 

Immune_score <- function(input_exprs = NULL, arrays = F, perm = 200, group_list = NULL,
                         tumor = T, scale_mrna = T) {
  library(IOBR)
  Immune_score_res <- list()
  cibersort_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "cibersort", arrays = arrays, perm = perm) 
  epic_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "epic", arrays = arrays)
  mcp_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "mcpcounter")
  xcell_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "xcell",arrays = arrays)
  estimate_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "estimate")
  timer_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "timer", group_list = group_list)
  quantiseq_res <- deconvo_tme(eset = as.data.frame(input_exprs), tumor = tumor, arrays = arrays, scale_mrna = scale_mrna, method = "quantiseq")
  ips_res <- deconvo_tme(eset = as.data.frame(input_exprs), method = "ips", plot= FALSE)
  Immune_score_res <- list("cibersort" = cibersort_res, "epic" = epic_res, "mcp" = mcp_res, "xcell" = xcell_res, 
                           "estimate" = estimate_res, "timer" = timer_res, "quantiseq" =  quantiseq_res, "ips" = ips_res)
  return(Immune_score_res)
}
