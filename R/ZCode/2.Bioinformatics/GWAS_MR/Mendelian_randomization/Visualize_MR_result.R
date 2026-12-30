#' @TODO 对TwosampleMR产生的MR结果画出散点图和森林图
# 森林图包括单个SNP对MR结果的效应及灵敏性分析
#' @param input_obj 输入TwosampleMR产生的MR结果list
# $mr_result
#   id.exposure id.outcome   outcome exposure                    method nsnp
# 1      kHRGlo     yiRcro psoriasis      IBD                  MR Egger    7
# 2      kHRGlo     yiRcro psoriasis      IBD           Weighted median    7
# 3      kHRGlo     yiRcro psoriasis      IBD Inverse variance weighted    7
# 4      kHRGlo     yiRcro psoriasis      IBD               Simple mode    7
# 5      kHRGlo     yiRcro psoriasis      IBD             Weighted mode    7
#            b         se       pval
# 1 0.49648998 0.17015569 0.03309603
# 2 0.07437460 0.05933342 0.21002286
# 3 0.08829314 0.09193824 0.33687771
# 4 0.08950145 0.10121740 0.41059145
# 5 0.10176047 0.10473637 0.36877865
# $mr_matrix
#          SNP effect_allele.exposure other_allele.exposure effect_allele.outcome
# 1 rs10737482                      T                     C                     T
# 2 rs11209026                      A                     G                     A
# 3  rs1801274                      A                     G                     A
# 4  rs2836883                      A                     G                     A
# 5  rs3024505                      A                     G                     A
# 6 rs77619009                      G                     A                     G
# 7  rs9271441                      T                     C                     T
# $F_matrix
#                SNP eaf.exposure beta.exposure se.exposure samplesize.exposure
# 25692   rs10737482      0.38560    -0.1299948     0.01848              380560
# 83244   rs11209026      0.06702    -0.4081186     0.04208              383397
# 176561   rs1801274      0.46690     0.1266327     0.01771              383397
# 245225   rs3024505      0.15450     0.1731126     0.02310              383397
# 1572006 rs77619009      0.05519     0.3371863     0.03364              382379
# 1575703  rs9271441      0.37990     0.1432342     0.01811              376678
# 3995130  rs2836883      0.26680    -0.1747106     0.02090              380718
#                   R2         F
# 25692   0.0001300075  49.47526
# 83244   0.0002452822  94.03974
# 176561  0.0001333361  51.12025
# 245225  0.0001464607  56.15216
# 1572006 0.0002626756 100.44083
# 1575703 0.0001660405  62.54330
# 3995130 0.0001835113  69.86550
#' @param height 输出PDF的高度
#' @param width 输出PDF的宽度
#' @param out_dir 输出pdf的路径 "~/Projects/pdf/"
#' @returnType pdf
#' @return 

#' @author ZGW
#'
Visualize_MR_result <- function(input_obj = NULL, height = 10, width = 10, out_dir = NULL){

   # 导入R包
   library(TwoSampleMR)

   # 进行敏感性分析
   mydata <- input_obj[[2]]
   single <- mr_leaveoneout(mydata)
   # 去除重复SNP
   single <- single[!duplicated(single$SNP),]
   # 绘制pdf
   pdf(paste0(out_dir, "sensitive.pdf"), width = width, height = height)
   single_plot <- mr_leaveoneout_plot(single)
   print(single_plot)
   dev.off()
   # 绘制散点图
   pdf(paste0(out_dir, "scatter_plot.pdf"), width = width, height = height)
   scatter_plot <- mr_scatter_plot(input_obj[[1]], mydata)
   print(scatter_plot)
   dev.off()
   # 绘制森林图
   pdf(paste0(out_dir, "forest_plot.pdf"), width = width, height = height)
   res_single <- mr_singlesnp(mydata)
   res_single <- res_single[!duplicated(res_single$SNP),]
   forest_plot <- mr_forest_plot(res_single)
   print(forest_plot)
   dev.off()
   # 绘制漏斗图（与异质性相关）
   pdf(paste0(out_dir, "funnel_plot.pdf"), width = width, height = height)
   funnel_plot <- mr_funnel_plot(res_single)
   print(funnel_plot)
   dev.off()
}