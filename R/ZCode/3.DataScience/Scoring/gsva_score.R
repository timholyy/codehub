#' @TODO 利用表达谱矩阵计算单样本的功能分数(gsva, ssGSEA, .etc )
#' @param  input_exprs 输入表达谱矩阵，行为基因，列为样本。注意，输入数据需要是log2-tansformed的表达谱
# > head(input_exprs[,1:5])
#          TCGA-2H-A9GF TCGA-2H-A9GG TCGA-2H-A9GH TCGA-2H-A9GI TCGA-2H-A9GJ
# TSPAN6       5.004943   3.58700011    5.0951912     4.508508     3.215358
# TNMD         0.000000   0.02981764    0.1360245     0.000000     0.000000
# DPM1         6.673115   5.91552925    7.2030887     7.457765     6.684375
# SCYL3        3.351985   3.12962940    3.3247608     2.710817     3.109504
# C1orf112     3.028832   1.87609742    3.3166785     2.614008     2.651700
# FGR          2.907087   1.98251828    3.5919612     2.530642     1.681671
#
#' @param  gene_set_list 输入需要计算的signature gene set list。注意，表达谱矩阵的基因和gene set的基因表达方式需要一致，即都是ENTREZ ID或者都是SYMBOL
# > head(gene_set_list)
# $HALLMARK_TNFA_SIGNALING_VIA_NFKB
#   [1] "3726"   "2920"   "467"    "4792"   "7128"   "5743"   "2919"   "8870"  
#   [9] "9308"   "6364"   "2921"   "23764"  "4791"   "7127"   "1839"   "1316"  
# $HALLMARK_HYPOXIA
#   [1] "5230"   "5163"   "2632"   "5211"   "226"    "2026"   "5236"   "10397" 
#   [9] "3099"   "230"    "2821"   "4601"   "6513"   "5033"   "133"    "8974"  
#
#' @param  gmtfile GSEA gmt file路径。当gene_set_list=NULL时，此参数有效
#' @param  method 计算单样本signature score的方法，GSEA gmt file路径。当gene_set_list=NULL时，此参数有效
#' @param  kcdf 当method="gsva"时，此参数有效。如果使用的是log2-tansformed的表达谱，则设置为kcdf="Gaussian"。如果是read counts，则kcdf="Poisson"
#' @param  ssgsea.norm 当method="ssgsea"时，此参数有效。是否对得到的signature score进行标准化。默认TRUE。
# ssgsea.norm: Logical, set to ‘TRUE’ (default) with ‘method="ssgsea"’
#           runs the SSGSEA method from Barbie et al. (2009) normalizing
#           the scores by the absolute difference between the minimum and
#           the maximum, as described in their paper. When
#           ‘ssgsea.norm=FALSE’ this last normalization step is skipped.
#
#' @returnType matrix
#' @return 单样本signature score矩阵
# > head(gsva_res[,1:5])
#                                     TCGA-2H-A9GF TCGA-2H-A9GG TCGA-2H-A9GH
# HALLMARK_TNFA_SIGNALING_VIA_NFKB       0.9633644    0.9593100    0.9691231
# HALLMARK_HYPOXIA                       0.9078420    0.9113883    0.9117891
# HALLMARK_CHOLESTEROL_HOMEOSTASIS       1.0061030    1.0091510    1.0585005
# HALLMARK_MITOTIC_SPINDLE               1.0318785    0.9816467    1.0364585
# HALLMARK_WNT_BETA_CATENIN_SIGNALING    0.9529567    0.8770113    0.8454463
# HALLMARK_TGF_BETA_SIGNALING            1.0623011    1.0417404    1.0581794
#'
#' @author ZGX
#
gsva_score <- function(input_exprs=NULL, gene_set_list=NULL, gmtfile=NULL, 
    method="ssgsea", kcdf="Gaussian", ssgsea.norm=TRUE, threads=8){
    # gmtfile="~/Documents/Data/Gene_Set/MsigDB/h.all.v7.0.symbols.gmt"
    library(clusterProfiler)
    library(stringi)
    library(GSVA)
    if(is.null(gene_set_list)){
        TERM2GENE_set <- read.gmt(gmtfile)
        gene_set_list <- split(TERM2GENE_set[, 2], f=TERM2GENE_set[, 1])
        gene_set_list <- lapply(gene_set_list, unique)
    }
    gsva_res <- gsva(expr=as.matrix(input_exprs), gset.idx.list=gene_set_list, 
        method=method, kcdf=kcdf, ssgsea.norm=ssgsea.norm, parallel.sz=threads)
    return(gsva_res)
}
