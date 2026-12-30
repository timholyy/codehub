
#' @TODO 基于GSE ID获取SRA ID等信息，从而配合downloadSRA.R下载测序数据
#' @param  GSE_ID 输入GSE ID，例如c("GSE3141", "GSE142582")
#' @param  SRAmetadb_sqlite_file SRAmetadb.sqlite文件的存储路径，一般不用改变该参数。
#' 函数会检查该路径，如果文件不存在则调用init_SRAmetadb进行下载
#' @returnType data.frame
#' @return
# > head(res[1:2,])
#   sra_ID SRR_bamFile SRX_bamFile SRX_fastqFTP  run_ID run_alias run_accession
# 1      0        <NA>        <NA>         <NA> 9151093      <NA>    SRR1076496
# 2      0        <NA>        <NA>         <NA> 9151093      <NA>    SRR1076496
#   run_date updated_date    spots       bases run_center experiment_name
# 1     <NA>   2020-03-08 48020818 13915330043       <NA>            <NA>
# 2     <NA>   2019-12-27 47984285 13905346552       <NA>            <NA>
#   run_url_link run_entrez_link run_attribute experiment_ID experiment_alias
# 1         <NA>            <NA>          <NA>       7531982       GSM4232382
# 2         <NA>            <NA>          <NA>       7531983       GSM4232383
#   experiment_accession                                       experiment_title
# 1           SRX7438916 GSM4232382: Healthy rep1 [NN_1]; Homo sapiens; RNA-Seq
# 2           SRX7438917 GSM4232383: Healthy rep2 [NN_2]; Homo sapiens; RNA-Seq
#   study_name sample_name design_description library_name library_strategy
# 1  GSE142582        <NA>               <NA>         <NA>          RNA-Seq
# 2  GSE142582        <NA>               <NA>         <NA>          RNA-Seq
#   library_source library_selection library_layout
# 1 TRANSCRIPTOMIC              cDNA      SINGLE - 
# 2 TRANSCRIPTOMIC              cDNA      SINGLE - 
#'
#' @author ZGX
#

get_info_SRA <- function(GSE_ID=NULL, SRAmetadb_sqlite_file="~/Data/GEO/SRAmetadb.sqlite"){
	library(SRAdb)
	# 初始化GEOmetadb
	print("Initializing SRAmetadb ...")
    init_SRAmetadb(SRAmetadb_sqlite_file=SRAmetadb_sqlite_file)
	# 连接GEOmetadb.sqlite
	print("Connecting SRAmetadb ...")
    sra_con <- dbConnect(SQLite(), SRAmetadb_sqlite_file)
	# > dbListTables(sra_con)
	# [1] "col_desc"        "experiment"      "fastq"           "metaInfo"       
	# [5] "run"             "sample"          "sra"             "sra_ft"         
	# [9] "sra_ft_content"  "sra_ft_segdir"   "sra_ft_segments" "study"          
	# [13] "submission"  
	# dbListFields(sra_con,'sra')
    search_values <- paste0("('", paste(GSE_ID, collapse="','"), "')")
	res <- dbGetQuery(sra_con, paste0("select * from sra where study_name in ", search_values))
	dbDisconnect(sra_con)
	return(res)
}

