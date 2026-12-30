#' @TODO 对TwosampleMR产生的MR结果进行检验和校正
# 包括异质性检验及随机效应模型校正，敏感性分析， 多效性检验（含截距校正和mr_presso校正） 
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
#' @param mr_presso 是否进行mr_presso多效性校正，TRUE为进行，FALSE为不进行
#' @param random_num mr_presso多效性校正随机次数，mr_presso为TRUE时有效
#' @param sig_pvalue mr_presso多效性校正判断SNP是否为outlier的P值，mr_presso为TRUE时有效
#' @returnType list
#' @return res
# > res
# $het
#   id.exposure  id.outcome
# 1    ieu-b-33 ukb-b-10537
# 2    ieu-b-33 ukb-b-10537
# $ivw_mre
#   id.exposure  id.outcome
# 1    ieu-b-33 ukb-b-10537
# $pleio
#  id.exposure  id.outcome
# 1    ieu-b-33 ukb-b-10537
# $mr_presso
#        Exposure       MR Analysis Causal Estimate           Sd   T-stat
# 1 beta.exposure               Raw    0.0013469648 0.0005731725 2.350016
# 2 beta.exposure Outlier-corrected    0.0009223282 0.0005308182 1.737559
#      P-value
# 1 0.01905500
# 2 0.08274661
#' @author ZGW
#'

Correct_MR_result <- function(input_obj = NULL, mr_presso = TRUE, random_num = 1000, sig_pvalue = 0.05){

    # 导入R包
    library(TwoSampleMR)
    library(MRPRESSO)

    # 赋值
    mydata <- input_obj[[2]]
    # 异质性检验
    het <- mr_heterogeneity(mydata)
    # 构建随机效应模型校正
    ivw_mre <- mr(mydata,method_list=c('mr_ivw_mre'))
    # 多效性检验
    pleio <- mr_pleiotropy_test(mydata)
    # 记录结果
    res <- list(het = het, ivw_mre = ivw_mre, pleio = pleio)
    # 进行mr_presso检验
    if(mr_presso){
        mr_presso <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", 
            SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = mydata, NbDistribution = random_num,
            SignifThreshold = sig_pvalue)
        res <- list(het = het, ivw_mre = ivw_mre, pleio = pleio, mr_presso = mr_presso)
    }
    return(res)
}

