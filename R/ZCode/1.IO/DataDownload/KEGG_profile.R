#' @TODO 下载KEGG通路数据及其对应的基因
#' @param species 物种，默认人类
#' @param pathway_id 利用clusterProfiler package下载全部通路下载哪一个通路，输入通路 ID，例如 "hsa04151"
# 如果pathway_id=NULL，则利用KEGGprofile package下载全部通路
#' @returnType data.frame
#' @return 
# > head(res)
#          Pathway_ID Pathway_Name                                      
# hsa00010 "hsa00010" "Glycolysis / Gluconeogenesis"            
# hsa00020 "hsa00020" "Citrate cycle (TCA cycle)"               
# hsa00030 "hsa00030" "Pentose phosphate pathway"               
# hsa00040 "hsa00040" "Pentose and glucuronate interconversions"
# hsa00051 "hsa00051" "Fructose and mannose metabolism"         
# hsa00052 "hsa00052" "Galactose metabolism"                    
#          Genes                                                                                                                                                                                                                                                                                                                                              
# hsa00010 "10327,124,125,126,127,128,130,130589,131,160287,1737,1738,2023,2026"
# hsa00020 "1431,1737,1738,1743,2271,3417,3418,3419,3420,3421,4190,4191"
# hsa00030 "132158,2203,221823,226,229,22934,230,2539,25796,2821,414328"
# hsa00040 "10327,10720,10941,231,27294,2990,51084,51181,54490,54575,54576"
# hsa00051 "197258,2203,226,229,230,231,26007,2762,29925,29926,3098,3099"
# hsa00052 "130589,231,2538,2548,2582,2584,2592,2595,2645,2683,2717,2720"
#
#' @author ZGX
#
download_KEGG_profile <- function(species="hsa", pathway_id=NULL){
  res <- NA
  if(is.null(pathway_id)){
    library(KEGGprofile)
    # 下载 list，包含 keggpathway2gene，pathway2name
    latest_pathway_profile <- download_latest_pathway(species)
    # 发现这两个元素的长度不一致
    # 而且为了更方便使用，整合这两个元素为一个矩阵
    keggpathway2gene <- latest_pathway_profile$keggpathway2gene
    # length, 317, 2017-04-21
    pathway2name <- latest_pathway_profile$pathway2name
    # length, 512, 2017-04-21
    # 将通路合并，每个通路中的基因以逗号分隔，paste 为一个字符串
    keggpathway2gene <- lapply(keggpathway2gene, paste, collapse=",")
    # 重命名 pathway2name，以匹配 keggpathway2gene
    names(pathway2name) <- paste0(species, names(pathway2name))
    exIdx <- which(names(pathway2name) %in% names(keggpathway2gene))
    pathway2name <- pathway2name[exIdx]
    keggpathway2gene <- keggpathway2gene[order(names(keggpathway2gene))]
    pathwayId <- names(keggpathway2gene)
    pathway2name <- pathway2name[order(names(pathway2name))]
    pathwayArr <- cbind(pathwayId, pathway2name, unlist(keggpathway2gene))
    colnames(pathwayArr) <- c("Pathway_ID", "Pathway_Name", "Genes")
    res <- pathwayArr
    # res <- list(pathway2gene=keggpathway2gene, pathway2name=pathway2name, pathwayArr=pathwayArr)
  }else{
    library(clusterProfiler)
    res <- bitr_kegg(pathway_id, "Path", "ncbi-geneid", species)
    # Path ncbi-geneid
  }
  return(res)
}

