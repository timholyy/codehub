#' @TODO 提取gtf文件中id,name,type的对应关系
#' @title ### 根据gtf文件提取id,name,type的对应关系
#' @param input gtf文件路径
#' @param type 提取的类型，gene or transcript，默认gene
#' @return *data.frame*
#' @examples gene_map <- get_map() 
#' @author *CY*
#'
get_map <- function(input = file.path(Data_Center, "Annotation/gencode.v38.annotation.gtf"), type = "gene") {
    # 读入gtf文件
    if (is.character(input)) {
        if (!file.exists(input)) stop("Bad input file.")
        message("Treat input as file")
        input <- data.table::fread(input, header = FALSE)
    } else {
        data.table::setDT(input)
    }

    input <- input[input[[3]] == type, ]
    if (type == "gene") {
        # 模式匹配 提取id（不含版本）
        pattern_id <- "^gene_id \"(ENSG[0-9]+).*\";.*"
        # 模式匹配 提取id（含版本）
        pattern_id1 <- "^gene_id \"(ENSG[0-9]+.*?)\";.*"
        # 模式匹配 提取gene_name
        pattern_name <- ".*gene_name \"([^;]+)\";.*"
        # 模式匹配 提取gene_type
        pattern_type <- ".*gene_type \"([^;]+)\";.*"
    }else{
        # 模式匹配 提取id（不含版本）
        pattern_id <- ".*transcript_id \"(ENST[0-9]+).*\";.*"
        # 模式匹配 提取id（含版本）
        pattern_id1 <- ".*transcript_id \"(ENST[0-9]+.*?)\";.*"
        # 模式匹配 提取gene_name
        pattern_name <- ".*gene_name \"([^;]+)\";.*"
        # 模式匹配 提取gene_type
        pattern_type <- ".*gene_type \"([^;]+)\";.*"
    }
    
    id <- sub(pattern_id, "\\1", input[[9]])
    id1 <- sub(pattern_id1, "\\1", input[[9]])
    gene_name <- sub(pattern_name, "\\1", input[[9]])
    gene_type <- sub(pattern_type, "\\1", input[[9]])

    # 返回存储id gene_name gene_type对应关系的数据框
    id_name_type <- data.frame(
        id = id,
        id1 = id1,
        gene_name = gene_name,
        gene_type = gene_type,
        seqnames = input[[1]],
        start = input[[4]],
        end = input[[5]],
        stringsAsFactors = FALSE
    )
    return(id_name_type)
}
