#' @TODO 提取gmt文件中的通路
#' @title ### 根据关键词匹配gmt文件中的通路
#' @param gmt_file msigdb数据库中的gmt文件
#' @param key 字符串向量，关键词，一个或者多个
#' @param database 字符串向量，从gmt的哪些库里进行检索，一般用HALLMARK/KEGG/GO/REACTOME；当为NULL时，不进行选库
#' @return *character vector*
#' @examples pathway <- key_match_path_ingmt(key = "REPLICATION")
#' @author *CY*
#'
key_match_path_ingmt <- function(gmt_file = file.path(DATAHUB, "GeneSet/MsigDB/v7.5.1/msigdb.v7.5.1.symbols.gmt"),
                                 key = NULL, database = c("HALLMARK", "KEGG", "GO", "REACTOME")) {
    gmt <- readLines(gmt_file)
    res <- strsplit(gmt, "\t")
    names(res) <- vapply(res, function(x) x[1], character(1))
    gmt <- lapply(res, "[", -c(1:2))
    path <- lapply(key, function(y) {
        if (!is.null(database)) {
            pattern <- paste("^", database, sep = "", collapse = "|")
            select_gmt <- gmt[grepl(pattern = pattern, x = names(gmt), ignore.case = TRUE)]
        } else {
            select_gmt <- gmt
        }
        names(select_gmt)[grepl(pattern = y, x = names(select_gmt), ignore.case = TRUE)]
    }) %>% unlist()
    message(paste0("match path num ", length(path)))
    return(path)
}
