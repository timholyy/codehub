#' @TODO 提取gmt文件中的基因
#' @title ### 根据通路名称提取gmt文件中的基因
#' @param gmt_file msigdb数据库中的gmt文件
#' @param path 通路名称
#' @return *vector*
#' @examples x_gene <- path_match_gene_ingmt(path = "KEGG_DNA_REPLICATION")
#' @author *CY*
#'
path_match_gene_ingmt <- function(gmt_file = file.path(DATAHUB, "GeneSet/MsigDB/v7.5.1/msigdb.v7.5.1.symbols.gmt"), path = NULL) {
    res <- readLines(gmt_file) %>% strsplit("\t")
    names(res) <- vapply(res, function(x) x[1], character(1))
    gmt <- lapply(res, "[", -c(1:2))
    gene <- rapply(gmt[(names(gmt) %in% path)], function(x) {
        return(x)
    }) %>% unique()
    message(paste0("match gene num ", length(gene)))
    return(gene)
}
