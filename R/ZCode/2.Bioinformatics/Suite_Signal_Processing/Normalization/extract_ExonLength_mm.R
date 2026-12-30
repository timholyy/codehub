#' @TODO 根据输入的gtf文件 提取gene_id gene_name gene_type 以及每个基因的非重叠exon长度(适用于mouse)
#' @param input_file gtf文件完整路径
#' gtf文件可以从GENCODE中下载 https://www.gencodegenes.org/， 或可以去Ensembl下载references/Mus_musculus/Ensembl/GRCm38/Mus_musculus.GRCm38.99.gtf
#'
#' @returnType data.frame
#' @return 
# > head(gene_exon)
# gene_id gene_name      gene_type exon_length
# 1 ENSMUSG00000000001     Gnai3 protein_coding        3262
# 2 ENSMUSG00000000003      Pbsn protein_coding         902
# 3 ENSMUSG00000000028     Cdc45 protein_coding        3506
# 4 ENSMUSG00000000031       H19         lncRNA        2460
# 5 ENSMUSG00000000037     Scml2 protein_coding        6397
# 6 ENSMUSG00000000049      Apoh protein_coding        1594

#' 
#' @author LX
#' 
extract_ExonLength_mm <- function(input_file = NULL){
  library(GenomicFeatures)
  ###get_map函数从gtf文件中提取gene_id和gene_name
  get_map <- function(input) {
  #读入gtf文件
  if (is.character(input)) {
    if(!file.exists(input)) stop("Bad input file.")
    message("Treat input as file")
    input <- data.table::fread(input, header = FALSE)
  } else {
    data.table::setDT(input)
  }
  
  input <- input[input[[3]] == "gene", ]
  #模式匹配 提取gene_id（不含版本）
  pattern_id <- "^gene_id \"(ENSMUSG[0-9]+).*\";.*"
  #模式匹配 提取gene_id（含版本）
  pattern_id1 <- "^gene_id \"(ENSMUSG[0-9]+.*?)\";.*"
  #模式匹配 提取gene_name
  pattern_name <- ".*gene_name \"([^;]+)\";.*"
  #模式匹配 提取gene_type
  if(grepl("gene_type",input[[9]])){
    pattern_type <- ".*gene_type \"(.*?)\";.*"
  }
  if(grepl("gene_biotype",input[[9]])){
    pattern_type <- ".*gene_biotype \"(.*?)\";.*"
  }
  
  
  gene_id <- sub(pattern_id, "\\1", input[[9]])
  gene_id1 <- sub(pattern_id1, "\\1", input[[9]])
  gene_name <- sub(pattern_name, "\\1", input[[9]])
  gene_type <- sub(pattern_type, "\\1", input[[9]])

  #返回存储gene_id gene_name对应关系的数据框
  gene_id_name <- data.frame(gene_id = gene_id,
             gene_id1 = gene_id1,
             gene_name = gene_name,
			 gene_type = gene_type,
             stringsAsFactors = FALSE)
  return(gene_id_name)
  }

  #生成gene_id gene_name关系的数据框
  gene_id_name <- get_map(input_file)

  txdb <- makeTxDbFromGFF(input_file,format="gtf")
  # then collect the exons per gene id
  exons.list.per.gene <- exonsBy(txdb,by="gene")
  # then for each gene, reduce all the exons to a set of non overlapping exons, calculate their lengths (widths) and sum then
  exonic.gene.sizes <- sum(width(reduce(exons.list.per.gene)))

  gene_exon <- data.frame(gene_id1=names(exonic.gene.sizes),exon_length=exonic.gene.sizes,stringsAsFactors=FALSE);

  #使用gene_id1将两个数据框进行合并
  gene_exon <- merge(gene_id_name,gene_exon,by="gene_id1")
  gene_exon <- gene_exon[,c("gene_id","gene_name","gene_type","exon_length")]
  return(gene_exon)
}



