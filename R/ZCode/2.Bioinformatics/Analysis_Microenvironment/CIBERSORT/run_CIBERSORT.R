#' @TODO 基于表达谱，使用CIBERSORT方法，推断免疫浸润比例
#' @param input_expr 输入区间集合
# 要求不能有缺失值，不能有双引号,
# RNA测序数据不要经过log转换或者其他标准化
# 行为基因，列为样本，且第一列为基因
#' @param input_signature 输入区间集合
# 行为基因，列为细胞类型，且第一列为基因
#' @param inputfile_expr CIBERSORT直接读取的表达矩阵文件
#' @param inputfile_signature CIBERSORT直接读取的signature矩阵文件
# 可使用官方给出的LM22.txt，但要强调的是 LM22仅仅在两个芯片平台上验证过，RNA-seq平台未验证，
# 并且，如果用这个，必须保证你的Mixture文件的ID也用的HUGO。 
# 该文件已经存储于
# "CodeLib/2.Bioinformatics/Deconv_Exprs/CIBERSORT/LM22.txt"
#' @param tmp_dir 临时文件存储目录，例如"~/cibersort_tmp/"
#' @returnType data.frame
#' @return 
#'
#' @author ZGX
#
run_CIBERSORT <- function(input_expr=NULL, input_signature=NULL, inputfile_expr=NULL, inputfile_signature=NULL, tmp_dir="cibersort_tmp/"){
    # 确定输入的表达谱
    if(is.null(inputfile_expr)){
        inputfile_expr <- paste0(tmp_dir, "input_expr.txt")
        checkDir(dirname(inputfile_expr))
        writeTable(data=input_expr, outfile=inputfile_expr, append=FALSE, col.names=TRUE, row.names=FALSE, na="0")
    }
    # 确定输入的signature文件
    if(is.null(inputfile_signature)){
        inputfile_signature <- paste0(tmp_dir, "input_signature.txt")
        checkDir(dirname(inputfile_signature))
        writeTable(data=input_signature, outfile=inputfile_signature, append=FALSE, col.names=TRUE, row.names=FALSE, na="0")
    }
    # 计算
    results <- CIBERSORT(sig_matrix=inputfile_signature, mixture_file=inputfile_expr, 
      perm=1000, QN=TRUE, absolute=FALSE, abs_method='sig.score')
    #   In R:
    #       source('CIBERSORT.R')
    #       results <- CIBERSORT('sig_matrix_file.txt','mixture_file.txt', perm, QN, absolute, abs_method)
    #
    #       Options:
    #       i)   perm = No. permutations; set to >=100 to calculate p-values (default = 0)
    #       ii)  QN = Quantile normalization of input mixture (default = TRUE)
    #       iii) absolute = Run CIBERSORT in absolute mode (default = FALSE)
    #               - note that cell subsets will be scaled by their absolute levels and will not be
    #                 represented as fractions (to derive the default output, normalize absolute
    #                 levels such that they sum to 1 for each mixture sample)
    #               - the sum of all cell subsets in each mixture sample will be added to the ouput
    #                 ('Absolute score'). If LM22 is used, this score will capture total immune content.
    #       iv)  abs_method = if absolute is set to TRUE, choose method: 'no.sumto1' or 'sig.score'
    #               - sig.score = for each mixture sample, define S as the median expression
    #                 level of all genes in the signature matrix divided by the median expression
    #                 level of all genes in the mixture. Multiple cell subset fractions by S.
    #               - no.sumto1 = remove sum to 1 constraint
    #
    # Input: signature matrix and mixture file, formatted as specified at http://cibersort.stanford.edu/tutorial.php
    # Output: matrix object containing all results and tabular data written to disk 'CIBERSORT-Results.txt'
    # License: http://cibersort.stanford.edu/CIBERSORT_License.txt
    return(results)
}