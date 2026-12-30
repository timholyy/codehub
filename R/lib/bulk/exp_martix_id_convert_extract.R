#' @TODO ID转换
#' @title ### 表达矩阵ID转换以及提取处理
#' @description 表达矩阵Ensembl_ID转换成symbol，相同的symbol取中位值/均值/最大值等，type选取提取的表达谱类型，包括protein_coding、lncRNA、miRNA等
#' @param input 输入的表达量矩阵，基因在行，样本在列
#' @param type 提取的表达谱类型，包括protein_coding、lncRNA、miRNA等；如果为NULL，则保留全部类型的表达数据
#' @param fun 多个探针对应一个基因，取值方式；字符串，重复向量的处理方式，默认median，可以是mean/max等等
#' @param gene_map data.frame，id、gene_name、gene_type的对应关系；
#' 如果type不为NULL，至少包含id、gene_name、gene_type三列；
#' 如果type为NULL，只要包含id、gene_name两列
#' \>head(gene_map)
#' id  gene_name   gene_type
#' xxx  xxx     xxx
#' @return *matrix*
#' @examples exp_martix_id_convert_extract(input = exp, gene_map = gene_map)
#' @author *CY*
#'
exp_martix_id_convert_extract <- function(input = NULL, type = c("protein_coding"), gene_map = NULL, fun = "median") {
    if (!is.null(type)) {
        gene_map <- gene_map %>% filter(gene_type %in% type)
    }
    # ID转换以及取值
    exp <- input %>%
        as.data.frame() %>%
        rownames_to_column(var = "Ensembl_ID") %>%
        merge(., gene_map[, c("id", "gene_name")], by.x = "Ensembl_ID", by.y = "id") %>%
        dplyr::select(-Ensembl_ID) %>% 
        exp_martix_aggregate(input_exp = ., rownames_type = "gene_name", fun = fun)
    return(exp)
}
