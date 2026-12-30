#' @TODO 进行五种方法（MR-egger,IVW,Weight median,Simple mode, Weighted mode）的两样本孟德尔随机研究(使用该函数必须在联网状态)
#' @param var_exposure 输入暴露矩阵的GWAS结果，至少包含以下几列，且列名必须为指定列名，为NULL时代表使用IEU数据库里的数据
# "SNP"， "BETA", "phenotype", "SE", "A1", "A2", "EAF", "P_adj", "CHR", "BP", "NMISS"
# "SNP" 代表SNP记录列，"BETA" 代表某个SNP对表型的GWAS回归BETA值， "phenotype"代表GWAS对应的表型， "SE" 代表某个SNP对表型的GWAS回归标准差值
# "A1" 代表SNP效应等位基因，"A2" 代表SNP参考等位基因， "EAF"代表SNP效应等位基因频率， "P_adj" 代表某个SNP对表型的GWAS校正后的P值
# "CHR" 代表SNP所在染色体位置，"BP" 代表SNP在染色提上的物理位置, "NMISS" 代表参与GWAS的样本总数
# > head(ApoA_GWAS_result)
#   CHR         SNP     BP A1 TEST  NMISS       BETA        SE       L95      U95
# 1   1   rs3131972 752721  A  ADD 333733 -1.901e-05 0.0008511 -0.001687 0.001649
# 2   1   rs3115859 754503  G  ADD 331650 -2.492e-05 0.0008549 -0.001700 0.001651
# 3   1   rs3131966 754964  C  ADD 331027 -1.242e-04 0.0008568 -0.001803 0.001555
# 4   1  rs60320384 769223  G  ADD 332769  6.442e-04 0.0009136 -0.001146 0.002435
# 5   1   rs7518545 769963  A  ADD 332197 -5.125e-04 0.0010010 -0.002475 0.001450
# 6   1 rs371458725 770886  A  ADD 330693 -4.176e-04 0.0010130 -0.002403 0.001568
#       STAT      P     P_adj phenotype    EAF A2  
# 1 -0.02233 0.9822 0.9957207      ApoA 0.1590  G
# 2 -0.02915 0.9767 0.9944002      ApoA 0.1576  A
# 3 -0.14490 0.8848 0.9717295      ApoA 0.1569  T
# 4  0.70520 0.4807 0.8233260      ApoA 0.1279  C
# 5 -0.51180 0.6088 0.8822359      ApoA 0.1033  G
# 6 -0.41230 0.6801 0.9092737      ApoA 0.1012  G
#' @param var_outcome 输入结局矩阵的GWAS结果，至少包含以下几列，且列名必须为指定列名，为NULL时代表使用IEU数据库里的数据
# "SNP"， "BETA", "phenotype", "SE", "A1", "A2", "EAF", "P_adj"， "CHR", "BP"， "NMISS"
# "SNP" 代表SNP记录列，"BETA" 代表某个SNP对表型的GWAS回归BETA值， "phenotype"代表GWAS对应的表型， "SE" 代表某个SNP对表型的GWAS回归标准差值
# "A1" 代表SNP效应等位基因，"A2" 代表SNP参考等位基因， "EAF"代表SNP效应等位基因频率， "P_adj" 代表某个SNP对表型的GWAS校正后的P值
# "CHR" 代表SNP所在染色体位置，"BP" 代表SNP在染色提上的物理位置， "NMISS" 代表参与GWAS的样本总数
# > head(ApoA_GWAS_result)
#   CHR         SNP     BP A1 TEST  NMISS       BETA        SE       L95      U95
# 1   1   rs3131972 752721  A  ADD 333733 -1.901e-05 0.0008511 -0.001687 0.001649
# 2   1   rs3115859 754503  G  ADD 331650 -2.492e-05 0.0008549 -0.001700 0.001651
# 3   1   rs3131966 754964  C  ADD 331027 -1.242e-04 0.0008568 -0.001803 0.001555
# 4   1  rs60320384 769223  G  ADD 332769  6.442e-04 0.0009136 -0.001146 0.002435
# 5   1   rs7518545 769963  A  ADD 332197 -5.125e-04 0.0010010 -0.002475 0.001450
# 6   1 rs371458725 770886  A  ADD 330693 -4.176e-04 0.0010130 -0.002403 0.001568
#       STAT      P     P_adj phenotype    EAF A2  
# 1 -0.02233 0.9822 0.9957207      ApoA 0.1590  G
# 2 -0.02915 0.9767 0.9944002      ApoA 0.1576  A
# 3 -0.14490 0.8848 0.9717295      ApoA 0.1569  T
# 4  0.70520 0.4807 0.8233260      ApoA 0.1279  C
# 5 -0.51180 0.6088 0.8822359      ApoA 0.1033  G
# 6 -0.41230 0.6801 0.9092737      ApoA 0.1012  G
#' @param exposure_id 在IEU数据库中暴露变量的编号，var_exposure为NULL时候使用
#' @param outcome_id 在IEU数据库中结局变量的编号，var_outcome为NULL时候使用
#' @param proxy 当暴露GWAS数据的SNP无法在结局中找到时，是否使用代理SNP来补充，var_outcome为NULL时候使用
#' @param proxy_r2 指定使用代理SNP与原SNP的相关性r2的最小值，proxy为TRUE时使用
#' @param exp_pvalue 指定进行MR纳入暴露相关SNP的校正后P值最大值
#' @param out_pvalue 指定结局变量中认为SNP与表型数据显著相关的P值
#' @param out_eaf 指定结局变量中SNP次级等位基因频率的最小值，当小于该值时结局变量的SNP不参与后续分析，默认0.3,var_outcome为NULL时候使用
#' @param Link_diseq 是否去除连锁不平衡,为TRUE表示去除连锁不平衡
#' @param LD_r2 去除连锁不平衡的关联强度，Link_diseq为TRUE时使用
#' @param LD_range 去除连锁不平衡的碱基范围，Link_diseq为TRUE时使用
#' @param population 暴露变量GWAS结果的种族，欧洲人为"EUR"，亚洲人为"EAS",Link_diseq为TRUE时使用
#' @param harmonise_action 将暴露GWAS结果与结局GWAS结果的等位基因对齐，可选参数2或3
# 2 代表保留对回文结构的等位基因的频率推测后可能变异一致的SNP
# 3 代表去除所有存在回文结构的SNP
# 两种方法均可使用，3的SNP纳入标准更加严苛
#' @param F_value 对所有SNP的F统计量的最低值，低于该值的SNP将被删除
# F值的计算参考Genetically Determined Uric Acid and the Risk of Cardiovascular and
# Neurovascular Diseases: A Mendelian Randomization Study of Outcomes Investigated in Randomized Trials
#' @returnType list()
#' @return res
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
#   other_allele.outcome beta.exposure beta.outcome eaf.exposure eaf.outcome
# 1                    C    -0.1299948 -0.004912044      0.38560     0.38560
# 2                    G    -0.4081186 -0.148036079      0.06702     0.06702
# 3                    G     0.1266327 -0.019692633      0.46690     0.46690
# 4                    G    -0.1747106 -0.007024615      0.26680     0.26680
# 5                    G     0.1731126  0.045928932      0.15450     0.15450
# 6                    A     0.3371863  0.040181790      0.05519     0.05519
# 7                    C     0.1432342 -0.047825629      0.37990     0.37990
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
#' @author ZGW
#'
TwosampleMR <- function(var_exposure = NULL, var_outcome = NULL, exposure_id = NULL, outcome_id = NULL, proxy = FALSE, proxy_r2 = 0.8,
    exposure_pval = 5e-8, out_pvalue = 5e-8, out_eaf = 0.3, Link_diseq = TRUE, LD_r2 = 0.001, LD_range = 10000, population = "EUR", 
    harmonise_action = 2, F_value = 10){

    # 导入R包
    library(TwoSampleMR)

    # 暴露GWAS是否使用本地数据
    if(!is.null(var_exposure)){
        # 导入本地数据
        exp_dat <- format_data(
            var_exposure,
            type ='exposure',
            snp_col = "SNP",
            beta_col = "BETA",
            phenotype_col = "phenotype",
            se_col = "SE",
            effect_allele_col ="A1",
            other_allele_col = "A2",
            samplesize_col = "NMISS",
            eaf_col = "EAF",
            pval_col = "P_adj",
            chr_col = "CHR",
            pos_col = "BP")    
    }else{
        # 提取IEU数据库数据
        exp_dat <- extract_instruments(outcomes= exposure_id, access_token = NULL, clump = FALSE, p1 = exposure_pval)
    }
    # 选择P值合适的SNP
    exp_dat <- exp_dat[which(exp_dat[,"pval.exposure"] < exposure_pval),]
    # 去除连锁不平衡
    if(Link_diseq){
        exp_dat <- clump_data(exp_dat, clump_r2 = LD_r2, clump_kb = LD_range, pop = population)
    }
    
    # 结局GWAS是否使用本地数据
    if(!is.null(var_outcome)){
        # 导入本地数据
        out_dat <- format_data(
            dat = var_outcome,
            type = "outcome",
            snps = exp_dat$SNP,
            header = TRUE,
            phenotype_col = "phenotype",
            snp_col = "SNP",
            beta_col = "BETA",
            se_col = "SE",
            effect_allele_col = "A1",
            other_allele_col = "A2",
            pval_col = "P_adj",
            eaf_col = "EAF",
            chr_col = "CHR",
            pos_col = "BP")
    }else{
        # 提取IEU数据库数据
        if(proxy){
        out_dat <- extract_outcome_data(snps = exp_dat$SNP, outcomes = outcome_id, proxies = TRUE, maf_threshold = out_eaf, 
            rsq = proxy_r2, access_token = NULL)
        }else{
        out_dat <- extract_outcome_data(snps = exp_dat$SNP, outcomes = outcome_id, proxies = FALSE, maf_threshold = out_eaf, 
            access_token = NULL)
        }
    }

    # 删除掉与结局变量有直接关系的SNP
    out_dat <- out_dat[which(out_dat[,"pval.outcome"] > out_pvalue),]
    exp_dat <- exp_dat[exp_dat[,"SNP"] %in% out_dat[,"SNP"],]

    # 对齐效应等位基因
    mydata <- harmonise_data(
        exposure_dat = exp_dat,
        outcome_dat = out_dat,
        action= harmonise_action)

    # 计算F值排除弱工具偏倚
    # F=R2*(N-2)/1-R2
    # SD = SE×N1/2
    # R2=2×（1-MAF）×MAF×beta2/[2×beta2×MAF×(1-MAF)+ SE2×2×N×MAF×(1-MAF)]
    F_matrix <- exp_dat[,c("SNP","eaf.exposure","beta.exposure","se.exposure","samplesize.exposure")]
    # 提取需要运算的SNP
    excol_snp <- mydata[mydata[,"mr_keep"] %in% TRUE, "SNP"]
    F_matrix <- F_matrix[F_matrix[,"SNP"] %in% excol_snp,]
    F_matrix[,"R2"] <- 2*(1-F_matrix[,"eaf.exposure"])*F_matrix[,"eaf.exposure"]*(F_matrix[,"beta.exposure"]^2)/(2*(F_matrix[,"beta.exposure"]^2)*F_matrix[,"eaf.exposure"]*(1-F_matrix[,"eaf.exposure"]) + (F_matrix[,"se.exposure"]^2)*2*F_matrix[,"samplesize.exposure"]*F_matrix[,"eaf.exposure"]*(1-F_matrix[,"eaf.exposure"]))
    # 计算F值
    F_matrix[,"F"] <- F_matrix[,"R2"]*(F_matrix[,"samplesize.exposure"]-2)/1-F_matrix[,"R2"]
    # 提取F值大于F_value的SNP
    ex_snp <- unique(F_matrix[which(F_matrix[,"F"] > F_value), "SNP"])
    mydata <- mydata[mydata[,"SNP"] %in% ex_snp, ]
    # 进行MR运算
    res <- mr(mydata)
    res_list <- list(mr_result = res, mr_matrix = mydata, F_matrix = F_matrix)
    # 返回
    return(res_list)
}