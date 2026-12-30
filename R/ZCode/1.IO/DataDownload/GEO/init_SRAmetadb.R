#' @TODO 初始化GEOmetadb sqlite
#' @param SRAmetadb_sqlite_file GEOmetadb.sqlite文件的存储路径。函数会首先检索该目录是否存在GEOmetadb.sqlite.gz文件，如果没有就会自动下载
#'
#' @returnType NULL
#' @return NULL
#' @author ZGX
#
init_SRAmetadb <- function(SRAmetadb_sqlite_file="~/Data/GEO/SRAmetadb.sqlite"){
	library(SRAdb)
	checkDir(dirname(SRAmetadb_sqlite_file))
	SRAmetadb_sqlite_file_gz <- paste0(SRAmetadb_sqlite_file, ".gz")
	if(!file.exists(SRAmetadb_sqlite_file)){
		if(!file.exists(SRAmetadb_sqlite_file_gz)){
			print(paste("SQL file not found:", SRAmetadb_sqlite_file))
			print("Downloading SQL file for SRAmetadb...")
			getSRAdbFile(destdir=dirname(SRAmetadb_sqlite_file_gz), destfile=basename(SRAmetadb_sqlite_file_gz))
		}
		decompress(input_files=SRAmetadb_sqlite_file_gz, type="gz")
	}
}
