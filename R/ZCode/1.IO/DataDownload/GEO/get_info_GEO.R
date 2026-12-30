
#' @TODO 基于GSE ID获取GSM样本的描述信息，包括title，生存数据等信息
#' @param  GSE_ID 输入GSE ID，例如c("GSE3141", "GSE142582")
#' @param  GEOmetadb_sqlite_file GEOmetadb.sqlite文件的存储路径，一般不用改变该参数。
#' 函数会检查该路径，如果文件不存在则调用init_GEOmetadb进行下载
#' 
#' @returnType data.frame
#' @return
# > head(info_gsm)
#      ID  title      gsm series_id    gpl                status submission_date
# 1 58917 97-949 GSM70125   GSE3141 GPL570 Public on Nov 07 2005      2005-08-16
# 2 58918 98-292 GSM70126   GSE3141 GPL570 Public on Nov 07 2005      2005-08-16
# 3 58919 98-679 GSM70127   GSE3141 GPL570 Public on Nov 07 2005      2005-08-16
# 4 58920  99-77 GSM70128   GSE3141 GPL570 Public on Nov 07 2005      2005-08-16
# 5 58921  99-55 GSM70129   GSE3141 GPL570 Public on Nov 07 2005      2005-08-16
# 6 58922 98-985 GSM70130   GSE3141 GPL570 Public on Nov 07 2005      2005-08-16
#   last_update_date type                     source_name_ch1 organism_ch1
# 1       2014-08-18  RNA frozen tissue of primary lung tumor Homo sapiens
# 2       2014-08-18  RNA frozen tissue of primary lung tumor Homo sapiens
# 3       2014-08-18  RNA frozen tissue of primary lung tumor Homo sapiens
# 4       2014-08-18  RNA frozen tissue of primary lung tumor Homo sapiens
# 5       2014-08-18  RNA frozen tissue of primary lung tumor Homo sapiens
# 6       2014-08-18  RNA frozen tissue of primary lung tumor Homo sapiens
#                                                           characteristics_ch1
# 1 97-949: Cell type: S; Surv(months): 57.83333333; STATUS(0=alive, 1=dead): 0
# 2 98-292: Cell type: S; Surv(months): 66.03333333; STATUS(0=alive, 1=dead): 0
# 3 98-679: Cell type: A; Surv(months): 59.83333333; STATUS(0=alive, 1=dead): 0
# 4  99-77: Cell type: S; Surv(months): 13.96666667; STATUS(0=alive, 1=dead): 0
# 5         99-55: Cell type: A; Surv(months): 11.6; STATUS(0=alive, 1=dead): 1
# 6        98-985: Cell type: A; Surv(months): 34.8; STATUS(0=alive, 1=dead): 0
#   molecule_ch1 label_ch1 treatment_protocol_ch1 extract_protocol_ch1
# 1    total RNA    biotin                   <NA>                 <NA>
# 2    total RNA    biotin                   <NA>                 <NA>
# 3    total RNA    biotin                   <NA>                 <NA>
# 4    total RNA    biotin                   <NA>                 <NA>
# 5    total RNA    biotin                   <NA>                 <NA>
# 6    total RNA    biotin                   <NA>                 <NA>
#   label_protocol_ch1 source_name_ch2 organism_ch2 characteristics_ch2
# 1               <NA>            <NA>         <NA>                <NA>
# 2               <NA>            <NA>         <NA>                <NA>
# 3               <NA>            <NA>         <NA>                <NA>
# 4               <NA>            <NA>         <NA>                <NA>
# 5               <NA>            <NA>         <NA>                <NA>
# 6               <NA>            <NA>         <NA>                <NA>
#   molecule_ch2 label_ch2 treatment_protocol_ch2 extract_protocol_ch2
# 1         <NA>      <NA>                   <NA>                 <NA>
# 2         <NA>      <NA>                   <NA>                 <NA>
# 3         <NA>      <NA>                   <NA>                 <NA>
# 4         <NA>      <NA>                   <NA>                 <NA>
# 5         <NA>      <NA>                   <NA>                 <NA>
# 6         <NA>      <NA>                   <NA>                 <NA>
#   label_protocol_ch2 hyb_protocol                          description
# 1               <NA>         <NA> frozen tissue of primary lung tumors
# 2               <NA>         <NA> frozen tissue of primary lung tumors
# 3               <NA>         <NA> frozen tissue of primary lung tumors
# 4               <NA>         <NA> frozen tissue of primary lung tumors
# 5               <NA>         <NA> frozen tissue of primary lung tumors
# 6               <NA>         <NA> frozen tissue of primary lung tumors
#                           data_processing
# 1 Affymetrix Microarray Suite version 5.0
# 2 Affymetrix Microarray Suite version 5.0
# 3 Affymetrix Microarray Suite version 5.0
# 4 Affymetrix Microarray Suite version 5.0
# 5 Affymetrix Microarray Suite version 5.0
# 6 Affymetrix Microarray Suite version 5.0
#'
#' @author ZGX
#
get_info_GEO <- function(GSE_ID=NULL, GEOmetadb_sqlite_file="~/Data/GEO/GEOmetadb.sqlite"){
	# GSE_ID = "GSE3141"
	library(GEOmetadb)
    # 初始化GEOmetadb
	print("Initializing GEOmetadb ...")
    init_GEOmetadb(GEOmetadb_sqlite_file=GEOmetadb_sqlite_file)
	# 连接GEOmetadb.sqlite
	print("Connecting GEOmetadb ...")
    sql_con <- dbConnect(SQLite(), GEOmetadb_sqlite_file)
    # > dbListTables(sql_con)
    #  [1] "gds"               "gds_subset"        "geoConvert"       
    #  [4] "geodb_column_desc" "gpl"               "gse"              
    #  [7] "gse_gpl"           "gse_gsm"           "gsm"              
    # [10] "metaInfo"          "sMatrix"          
    # dbListFields(con,'metaInfo')
	# 获取特定GSE ID包含的全部GSM ID
	# data_gse2gsm <- dbGetQuery(sql_con, paste0("select * from gse_gsm where gse='", GSE_ID, "'"))
	# GSM_ID <- unique(as.character(data_gse2gsm[,"gsm"]))
	# 获取特定GSE ID包含的全部GSM info
	print("Searching information for input GSE ID from GEOmetadb ...")
	# info_gsm <- dbGetQuery(sql_con, paste0("select * from gsm where series_id='", GSE_ID, "'"))
	search_values <- paste0("('", paste(GSE_ID, collapse="','"), "')")
	info_gsm <- dbGetQuery(sql_con, paste0("select * from gsm where series_id in ", search_values))
	dbDisconnect(sql_con)
	return(info_gsm)
}


