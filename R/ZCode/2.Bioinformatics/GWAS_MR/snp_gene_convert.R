#' @TODO biomaRt 将SNP的rs编号映射到基因上
#' @param input_obj 输入SNPrs编号的字符向量
# [1] "rs12324" "rs35454" "rs576768"
#' @param dataset 选择数据集，可以用在选定mart后可以用listDatasets()，默认为人的SNP数据集"hsapiens_snp"
#' @param out_type 输出类型，可选择ENSG编号或者Gene symbol
#' @returnType Dataframe with rs ids and symbol or ENSG.
#' @return res
#   SNP        Gene    
#1  rs12324    ENSG12242435  
#2  rs12324    ENSG12242435   
#' @author ZGW
#' 

snp_gene_convert <- function(input_obj = NULL, dataset = "hsapiens_snp", out_type = c("ENSG", "symbol")){
    
    #导入R包
    library(biomaRt)
    # 定义mart和数据集
    mart.snp <- useMart("ENSEMBL_MART_SNP",dataset) 
    # 进行编号的映射
    snp_matrix <- getBM(attributes = c("refsnp_id", "ensembl_gene_stable_id"),
        filters  = "snp_filter", values = input_obj, mart = mart.snp)
    # 提取在数据库中有对应基因的SNP
    snp_matrix <- snp_matrix[grep("^ENSG.*",snp_matrix[,"ensembl_gene_stable_id"]),]
    # 需要转换的格式
    # ENSG id
    if(out_type == "ENSG"){
        # 定义返回矩阵
        res <- snp_matrix
    }
    # 基因Symbol
    if(out_type == "symbol"){
        # 使用idconvert转换
        symbol_matrix <- id_convert(input = snp_matrix[,2], from="ENSEMBL", to="SYMBOL", database="org.Hs.eg.db", 
            homo_gene_file="~/Data/mouse.human.homology.genes.csv")  
        # 合并矩阵
        snp_symbol <- merge(snp_matrix, symbol_matrix, by.x = "ensembl_gene_stable_id", by.y = "ENSEMBL")
        # 修改列名
        snp_symbol <- snp_symbol[,-1]
        # 定义返回矩阵
        res <- snp_symbol
    }
    # 修改列名
    colnames(res) <- c("SNP", "Gene")
    # 返回
    return(res)
}
