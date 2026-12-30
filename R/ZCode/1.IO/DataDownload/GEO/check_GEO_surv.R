#' @TODO 在GEO中，查询所有具有surv数据的数据集
#' @param outfile 输出文件
#' @param organism_ch1 设定物种限制
#' @param GEOmetadb_sqlite_file GEOmetadb.sqlite文件的存储路径，一般不用改变该参数。
#'
#' @returnType data.frame
#' @return 
# 注意，这种方法获得的数据集肯定不是全部的，但应该是大部分
# 根据搜索逻辑，至少有两个造成遗漏的设定
# 根据organism_ch1筛选物种：实际上，有可能会有organism_ch2字段的，为了防止出错，这里只设置了organism_ch1
# 在characteristics_ch1和characteristics_ch2字段中，根据surv筛选生存数据：有可能会有organism_ch3字段（不确定）？有时候可能不会使用surv这种标记，而是其他的
# > head(res)
#   series_id      gsm    gpl type molecule_ch1
# 1   GSE3141 GSM70125 GPL570  RNA    total RNA
# 2   GSE3141 GSM70126 GPL570  RNA    total RNA
# 3   GSE3141 GSM70127 GPL570  RNA    total RNA
# 4   GSE3141 GSM70128 GPL570  RNA    total RNA
# 5   GSE3141 GSM70129 GPL570  RNA    total RNA
# 6   GSE3141 GSM70130 GPL570  RNA    total RNA
#                       source_name_ch1                          description
# 1 frozen tissue of primary lung tumor frozen tissue of primary lung tumors
# 2 frozen tissue of primary lung tumor frozen tissue of primary lung tumors
# 3 frozen tissue of primary lung tumor frozen tissue of primary lung tumors
# 4 frozen tissue of primary lung tumor frozen tissue of primary lung tumors
# 5 frozen tissue of primary lung tumor frozen tissue of primary lung tumors
# 6 frozen tissue of primary lung tumor frozen tissue of primary lung tumors
#
#' @author ZGX
#
check_GEO_surv <- function(outfile="surv_gse.txt", organism_ch1="Homo sapiens", GEOmetadb_sqlite_file="~/Data/GEO/GEOmetadb.sqlite"){
	library(GEOmetadb)
	# 初始化GEOmetadb
	print("Initializing GEOmetadb ...")
    init_GEOmetadb(GEOmetadb_sqlite_file=GEOmetadb_sqlite_file)
    # 连接GEOmetadb.sqlite
	print("Connecting GEOmetadb ...")
    sql_con <- dbConnect(SQLite(), GEOmetadb_sqlite_file)
	# 提取具有生存数据的描述性信息
	print("Searching all dataset with survival data from GEOmetadb ...")
	info_ch1 <- dbGetQuery(sql_con, paste0("select * from gsm where organism_ch1='", organism_ch1, "' AND characteristics_ch1 like '%surv%' limit 1,10"))
	info_ch1 <- dbGetQuery(sql_con, paste0("select series_id, gsm, gpl, type, molecule_ch1, source_name_ch1, description from gsm where organism_ch1='", organism_ch1, "' AND characteristics_ch1 like '%surv%'"))
	info_ch2 <- dbGetQuery(sql_con, paste0("select series_id, gsm, gpl, type, molecule_ch1, source_name_ch1, description from gsm where organism_ch1='", organism_ch1, "' AND characteristics_ch2 like '%surv%'"))
	dbDisconnect(sql_con)
	# 提取具有生存数据的GSE ID
	# surv_gse_ch1 <- dbGetQuery(sql_con, "select series_id from gsm where characteristics_ch1 like '%surv%'")
	# surv_gse_ch2 <- dbGetQuery(sql_con, "select series_id from gsm where characteristics_ch2 like '%surv%'")
	surv_gse <- union(unique(unlist(strsplit(unique(as.character(info_ch1[,"series_id"])), split=","))),
		unique(unlist(strsplit(unique(as.character(info_ch2[,"series_id"])), split=","))))
	print(paste("Totally,", length(surv_gse), "datasets may contain survival data"))
	# 整合数据
	res <- rbind(info_ch1, info_ch2)
	# 输出到文件
	writeTable(res, outfile)
	print(paste("All information has been output in file:", outfile))
	return(res)
}
