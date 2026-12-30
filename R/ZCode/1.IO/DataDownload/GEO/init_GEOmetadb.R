#' @TODO 初始化GEOmetadb sqlite
#' @param GEOmetadb_sqlite_file GEOmetadb.sqlite文件的存储路径。函数会首先检索该目录是否存在GEOmetadb.sqlite.gz文件，如果没有就会自动下载
#'
#' @returnType NULL
#' @return NULL
#' @author ZGX
#
init_GEOmetadb <- function(GEOmetadb_sqlite_file="~/Data/GEO/GEOmetadb.sqlite"){
	library(GEOmetadb)
	checkDir(dirname(GEOmetadb_sqlite_file))
	GEOmetadb_sqlite_file_gz <- paste0(GEOmetadb_sqlite_file, ".gz")
	if(!file.exists(GEOmetadb_sqlite_file)){
		if(!file.exists(GEOmetadb_sqlite_file_gz)){
			print(paste("SQL file not found:", GEOmetadb_sqlite_file))
			print("Downloading SQL file for GEOmetadb...")
			getSQLiteFile(destdir=dirname(GEOmetadb_sqlite_file_gz), destfile=basename(GEOmetadb_sqlite_file_gz))
		}
		decompress(input_files=GEOmetadb_sqlite_file_gz, type="gz")
	}
}
