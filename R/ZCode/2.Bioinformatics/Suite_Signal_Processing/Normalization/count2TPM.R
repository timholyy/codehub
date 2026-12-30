#' @TODO 将RNA-seq raw count matrix转换为TPM
#' @param count_matrix 原始count矩阵，数值型，行名为基因，列为样本
# > head(count_matrix)
#               A2A_A1 A2A_A2 A2A_A3 A2A_A4 A2A_IMQ1 A2A_IMQ2 A2A_IMQ3 A2A_IMQ4
# Plekhg2         3282   2968   3097   3456     2245     3527     2797     3455
# Plekhg3         9005   8802   4621   5297     3376     8302     3798     5195
# Plekhg1         9646   8727   5945   6694     3681     9740     3560     5823
# Plekhg6         3026   2936   2400   2462     2176     3072     2622     3552
# 4930592I03Rik      0      0      0     14       22       15        3       13
# Plekhg4           14     60     24     32       20       47       13       39
#' @param eff_length 基因有效长度矩阵，对于gene level来说，有效长度为“非重叠外显子”长度的加和
# 可通过extract_ExonLength.R函数处理得到
# 已处理的人类的eff_length (19000+ 基因)
# 可通过导入~/RCodes/CodeLib/2.Bioinformatics/processSignal/Normalization/genename_length3.0.Rdata
#
# > head(eff_length)
#          id    name length
# 1         1    A1BG   1758
# 2        10    NAT2   1315
# 3       100     ADA   1520
# 4      1000    CDH2   4456
# 5     10000    AKT3   7326
# 6 100008586 GAGE12F    251
#' @param rownames_type 原始count矩阵的行名是什么。可选的值是eff_length矩阵的列明。以上面的为例，则为id或name
# 注意，rownames_type指定的那一列不能有重复的值
#' @returnType data.frame
#' @return 转换后的表达谱矩阵
# > head(data_TPM)
#             A2A_A1    A2A_A2     A2A_A3     A2A_A4   A2A_IMQ1   A2A_IMQ2
# Plekhg2 17.4971075 16.999664 23.8993507 22.9525705 16.4687967 21.4039930
# Plekhg3 12.5793135 13.210016  9.3438618  9.2179237  6.4892350 13.2013276
# Plekhg1  2.9449206  2.862464  2.6272138  2.5459036  1.5463578  3.3849086
# Plekhg6 11.5614605 12.051708 13.2730959 11.7182224 11.4398546 13.3606210
# Plekhg4  0.1011561  0.465762  0.2510109  0.2880341  0.1988437  0.3865659
# Plekhg5  7.8484879  9.827018 10.0609549  9.7611375  9.3751255 11.2300453
#' @author ZGX
#
count2TPM <- function(count_matrix=NULL, eff_length=NULL, rownames_type="name"){
  # 定义数据转换的核心函数
  count2TPM_core <- function(counts=NULL, effLen=NULL){
    rate <- log(counts) - log(effLen)
    denom <- log(sum(exp(rate)))
    exp(rate - denom + log(1e6))
  }
  # load(sprintf("%s/genename_length3.0.Rdata",filePath));
  # 确保数据为matrix型
  count <- as.matrix(count_matrix)
  # 提取count矩阵和注释数据共有的基因
  rownames(eff_length) <- eff_length[, rownames_type]
  com_genes <- intersect(rownames(count), rownames(eff_length))
  # 提取共有基因的count和长度
  count <- count[com_genes, ]
  Length <- eff_length[com_genes, "length"]

  # 计算TPM
  data_TPM <- apply(count, 2, function(x){
    countDf <- data.frame(count = as.integer(x), length = as.integer(Length))
    countDf$effLength <- countDf$length
    countDf$tpm <- with(countDf, count2TPM_core(count, effLength))
    return(countDf$tpm)
  })
  # 修改行名和数据类型
  rownames(data_TPM) <- rownames(count)
  data_TPM <- as.data.frame(data_TPM)
  return(data_TPM)
}


