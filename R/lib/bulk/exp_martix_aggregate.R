#' @TODO 表达矩阵进行均值/中位数/最大值等等处理
#' @title ### 表达矩阵重复行处理
#' @description 根据表达矩阵中的某一列，对其它列进行处理
#' @param input_exp 数据框，要求只能包含一列非数值变量
#' @param rownames_type 字符串，数据框中用于识别重复向量
#' @param fun 字符串，重复向量的处理方式，默认median，可以是mean/max等等,如果是delete，则删除所有重复基因
#' @return *data.frame*
#' @examples exp <- exp_martix_aggregate(input_exp = data_exp, rownames_type = "Gene_Symbol", fun = "median")
#' @author *CY*
#' @export 
#'
exp_martix_aggregate <- function(input_exp = NULL, rownames_type = "Gene_Symbol", fun = "median") {
    input_exp <- input_exp %>%
        as.data.frame() %>%
        dplyr::rename(gene = all_of(rownames_type))
    repeat_list <- input_exp$gene %>%
        table() %>%
        as.data.frame() %>%
        filter(Freq > 1) %>%
        pull(1) %>%
        as.character()
    if (length(repeat_list) > 0) {
        repeat_exp <- input_exp[input_exp$gene %in% repeat_list, ]

        if (fun == "delete") {
            process_exp <- data.frame()
        } else {
            process_exp <- aggregate(repeat_exp %>% dplyr::select(-gene), by = list(repeat_exp$gene), FUN = fun, na.rm = TRUE) %>% dplyr::rename(gene = `Group.1`)
        }

        exp <- rbind.data.frame(input_exp[!input_exp$gene %in% repeat_list, ], process_exp)
        rownames(exp) <- NULL
        exp <- exp %>% column_to_rownames("gene")
    } else {
        exp <- input_exp %>%
            as.data.frame() %>%
            column_to_rownames("gene")
    }
    return(exp)
}
