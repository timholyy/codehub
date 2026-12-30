#' @TODO 根据输入的gtf文件 提取gene_id gene_name gene_type 以及每个基因的非重叠exon长度（适用于Homo_sapiens）
#' @param input_file gtf文件完整路径
#' gtf文件可以从GENCODE中下载 https://www.gencodegenes.org/， 或可以去Ensembl下载references/Homo_sapiens/Ensembl/GRCh38/Homo_sapiens.GRCh38.99.gtf
#'
#' @returnType data.frame
#' @return 
# > head(gene_exon)
          # gene_id gene_name exon_length
# 1 ENSG00000000003    TSPAN6        4536
# 2 ENSG00000000005      TNMD        1476
# 3 ENSG00000000419      DPM1        9276
# 4 ENSG00000000457     SCYL3        6883
# 5 ENSG00000000460  C1orf112        5970
#' 
#' @author LX
#' 
extract_ExonLength_hs <- function(input_file = NULL){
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
  pattern_id <- "^gene_id \"(ENSG[0-9]+).*\";.*"
  #模式匹配 提取gene_id（含版本）
  pattern_id1 <- "^gene_id \"(ENSG[0-9]+.*?)\";.*"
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



