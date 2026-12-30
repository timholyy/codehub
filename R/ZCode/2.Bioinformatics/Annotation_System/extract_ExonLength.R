# #' @TODO 根据输入的gtf文件 提取gene_id gene_name 以及每个基因的非重叠exon长度
# #' @param input_file gtf文件完整路径
# #' @param species 指定物种，默认人类，c("human", "mouse")
# #' @param rm_dup_name 是否删除所有name重复的基因
# #' @returnType data.frame
# #' @return
# #' @author LX, ZGX

# extract_ExonLength <- function(input_file=NULL, species="human", rm_dup_name=TRUE){
#   library(GenomicFeatures)
#   ###get_map函数从gtf文件中提取gene_id和gene_name
#   get_map = function(input) {
#   #读入gtf文件
#   if (is.character(input)) {
#     if(!file.exists(input)) stop("Bad input file.")
#     message("Treat input as file")
#     input = data.table::fread(input, header = FALSE)
#   } else {
#     data.table::setDT(input)
#   }
  
#   input = input[input[[3]] == "gene", ]
#   if(species=="human"){
#     # 模式匹配 提取gene_id（不含版本）
#     pattern_id = "^gene_id \"(ENSG[0-9]+).*\";.*"
#     #模式匹配 提取gene_id（含版本）
#     pattern_id1 = "^gene_id \"(ENSG[0-9]+.*?)\";.*"
#   }
#   if(species=="mouse"){
#     # 模式匹配 提取gene_id（不含版本）
#     pattern_id = "^gene_id \"(ENSMUSG[0-9]+).*\";.*"
#     #模式匹配 提取gene_id（含版本）
#     pattern_id1 = "^gene_id \"(ENSMUSG[0-9]+.*?)\";.*"
#   }
  
#   #模式匹配 提取gene_name
#   pattern_name = ".*gene_name \"([^;]+)\";.*"
  
#   gene_id = sub(pattern_id, "\\1", input[[9]])
#   gene_id1 = sub(pattern_id1, "\\1", input[[9]])
#   gene_name = sub(pattern_name, "\\1", input[[9]])

#   #返回存储gene_id gene_name对应关系的数据框
#   gene_id_name <- data.frame(gene_id = gene_id,
#              gene_id1 = gene_id1,
#              gene_name = gene_name,
#              stringsAsFactors = FALSE)
#   return(gene_id_name);
#   }

#   #生成gene_id gene_name关系的数据框
#   gene_id_name <- get_map(input_file);

#   txdb <- makeTxDbFromGFF(input_file,format="gtf")
#   # then collect the exons per gene id
#   exons.list.per.gene <- exonsBy(txdb,by="gene")
#   # then for each gene, reduce all the exons to a set of non overlapping exons, calculate their lengths (widths) and sum then
#   exonic.gene.sizes <- sum(width(reduce(exons.list.per.gene)))

#   gene_exon <- data.frame(gene_id1=names(exonic.gene.sizes),exon_length=exonic.gene.sizes,stringsAsFactors=FALSE);

#   #使用gene_id1将两个数据框进行合并
#   gene_exon <- merge(gene_id_name,gene_exon,by="gene_id1");
#   gene_exon <- gene_exon[,c("gene_id","gene_name","exon_length")];
#   colnames(gene_exon) <- c("id","name","length")



#   if(rm_dup_name){
#     dup_names <- unique(as.character(gene_exon[duplicated(gene_exon[, "name"]), "name"]))
#     gene_exon <- gene_exon[which(!(gene_exon[, "name"] %in% dup_names)), ]
#   }

#   return(gene_exon);
# }



