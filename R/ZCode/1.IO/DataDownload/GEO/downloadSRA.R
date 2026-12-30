#' @TODO 下载sra文件，有时NCBI SRA 上面的文件没有实体路径，所以用之前的方法就无法下载了
#' @TODO 这里根据官方文档的使用方法， 利用 prefetch -- ascp 整合的方法达到下载目的
#' @param  srr_id 需要下载的 SRR ID，字符型向量
#' @param  outDir 输出目录，实际输出为 $outDir/srr_id/srr_id.sra
#' @param  rewriteConfig 是否重写"~/.ncbi/user-settings.mkfg"，首次运行一定要重写该配置文件，可以设置为FALSE。默认TRUE。
#' @param  asperaDir aspera目录，保持默认即可
#' @param  ncbi_dir_tmp sra-toolkit输出目录，即下载sra文件的临时存储目录，保持默认即可
#' @param  proxy 是否启用代理，默认FALSE
#' @returnType list
#' @return
#' 下载状态downloadStat=0为成功下载
#' 文件移动状态mvStat=0为成功移动到outDir
#' downloadCmd, mvCmd为下载和文件转移命令
#'
#' @author ZGX
#
# Step-by-Step guide for downloading very large datasets to a supercomputer using the SRA Toolkit
#
# prefetch, For downloading the SRA files themselves from NCBI
# vdb-config, Must use this to configure the toolkit and specify the location of the dbGaP private key
# sra-validate, Tool that performs a checksum on SRA to ensure transfer of data was successful
# fastq-dump, For converting the SRA files into the FASTQ format for easy use
# Anisimov Launcher, Blue Waters tool that launches multiple jobs in parallel
# Aspera, Download tool
# Note1: This protocol assumes you are downloading dbGaP data. If not, skip the private key
# configuration steps.
# Note2: We designed this Guide for downloads to Blue Waters. With small adjustments, it should be
# applicable to other clusters.
#
downloadSRA <- function(srr_id=NULL, outDir=NULL, rewriteConfig=TRUE, only_cmd=TRUE, asperaDir="~/.aspera/connect/", ncbi_dir_tmp="~/ncbi/sra/", proxy=FALSE){
  # 获取输出路径，并确保存在且可写
  checkDir(outDir)
  # 检查user-settings.mkfg
	# Step 1: vdb-config to setup
	#
	# vdb-config to setup a config file named '$HOME/.ncbi/user-settings.mkfg'.
	# But its much easier to create and edit this file with a text editor or on the command line.
  if(rewriteConfig){
    print("Checking NCBI config file, and rewrite it ...")
    check_ncbi_config(outdir=outDir, ncbi_config="~/.ncbi/user-settings.mkfg")
  }
	# 如果一个sra文件需要refseq的文件，而这些文件不存在的话
	# 那么prefetch将会自动的下载这些文件
	# Step 2: download refseq
	#
	# To convert an SRA file to the FASTQ format, fastq-dump must normally download reference data
	# stored in a refseq database at NCBI. However, this creates a bottleneck when trying to scale up
	# conversions of many files, as the reference data end up being downloaded repeatedly for every file
	# batch.
	#
	# To circumvent this bottleneck, we manually downloaded all the reference files located at
	# https://ftp.ncbi.nlm.nih.gov/sra/refseq/. While this is a large download of ~40GB, it only needs to be
	# done once. Furthermore, the SRA Toolkit is configured to download any missing reference files if it
	# cannot find them later during the SRA to FASTQ conversion stage. Thus, if new reference files are
	# added to the repository between your bulk reference download and the actual data conversion, you
	# should still get correct results when running fastq-dump.

  # 拼接ascp及其open key路径
  path_ascp <- paste0(asperaDir, "bin/ascp")
  path_ascp_key <- paste0(asperaDir, "etc/asperaweb_id_dsa.openssh")
  set_ascp <- paste(path_ascp, path_ascp_key, sep="|")
  # 拼接下载命令
  downloadCmd <- paste0("prefetch -a '", set_ascp, "' ", srr_id)
  # pastePath <- function(prefix=NULL, suffix=NULL){
  #   path <- paste(prefix, suffix, sep="/")
  #   path <- gsub("//", "/", path)
  #   return(path)
  # }

  if(proxy)
    downloadCmd <- paste("proxychains4", downloadCmd)


  # downloadCmd <- paste(downloadCmd, "-O", outDir)
  # 获取sra文件路径
  # srafile <- paste0(ncbi_dir_tmp, srr_id, ".sra")
  # # 拼接文件移动命令
  # mvCmd <- paste("mv", srafile, outDir)
  # 运行
  if(only_cmd){
    return(downloadCmd)
  }else{
    print(paste("Downloading", srr_id, "..."))
    downloadStat <- system(downloadCmd)
    print(paste("Output directory is", outDir))
    mvStat <- system(mvCmd)
    reList <- list(downloadStat=downloadStat, mvStat=mvStat, downloadCmd=downloadCmd, mvCmd=mvCmd)
    return(reList)
  }
}

#' @TODO 确保使用正确的NCBI设置
#' @param  ncbi_config NCBI配置文件路径，保持默认直接运行即可 check_ncbi_config()
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
check_ncbi_config <- function(outdir=NULL, ncbi_config="~/.ncbi/user-settings.mkfg"){
  # 检查目录存在
  checkDir(dirname(ncbi_config))
  # 检查文件是否已经存在
  if(file.exists("~/.ncbi/user-settings.mkfg")){
    # 备份config文件
    configBackup <- paste("mv", ncbi_config, paste0(ncbi_config, ".bk"))
  }
  # 写出新的config文件
  write('## auto-generated configuration file - DO NOT EDIT ##', ncbi_config)
  write('/config/default = "false"', ncbi_config, append=TRUE)
  write('/krypto/pwfile = "/vdb-passwd"', ncbi_config, append=TRUE)
  # write('/repository/user/default-path = "/lustre/liuh"', ncbi_config, append=TRUE)
  write(paste0('/repository/user/main/public/root = "', outdir, '"'), ncbi_config, append=TRUE)
  # write(paste0('/repository/user/main/public/root = "/lustre/liuh/ncbi"'), ncbi_config, append=TRUE)
}

# 检查下载的sra文件的完整性
# Performs basic validation to ensure the integrity of a downloaded SRA data file.
# If all tables and columns are reported as "ok" and "consistent", then the data are correct.
# If any aspect of the file fails validation, it should be re-acquired from the SRA.
checkSRA <- function(srr_id=NULL, srafile=NULL){
  checkCmd <- paste("vdb-validate", srafile)
  # vdb-validate [options] <accession>
  runStat <- system(checkCmd)
  resList <- list(runStat=runStat, checkCmd=checkCmd)
  return(resList)
}

# vdb-validate /IJob/J36/Data/SRP114962/SRR5969354/SRR5969354.sra

# # =======================================================================
# # 注意，getDownloadCmd很久没有维护了，且发现一些SRA文件下载不了
# # 改用downloadSRA.R
# # =======================================================================

# # 2014-11-6

# # 下载数据，用此可方便的在linux系统中使用，转换完成后仅需扔到console中就不用管了#
# # 输入table即可
# # 例如
# # RNA-seq	MCF7	GSE38790	GSM949585	SRR514045
# # RNA-seq	T-47D	GSE38790	GSM949586	SRR514046
# # RNA-seq	SUM159PT	GSE38790	GSM949588	SRR514048

# # 如此，将产生三个文件
# # mkdirCmd，创建目录用，cd到特定的目录，然后运行其中的内容即可，
# # asperaCmd，下载数据用，比如说是在/home/sda中运行的mkdirCmd，那么保持目录不变，运行asperaCmd即可
# # splitSignal，标记用的文件，可以不要这个文件。把里面的东西复制到asperaCmd中，这样就能知道目前大概下载多少了

# #####################################################################################
# #missData <- read.table("/sda/projects/LnChrom/highThroughputMissData.csv", stringsAsFactors=FALSE)
# #missDataArr <- apply(missData, 2, trimws)

# #statiData <- read.table("/sda/projects/LnChrom/highThroughputSatisifiedData.csv", stringsAsFactors=FALSE)
# #statiData <- apply(statiData, 2, trimws)
# #filePath <- apply(statiData, 1, getDir_ChIP, input=TRUE)
# #checkDir(unique(as.character(filePath)))
# #write(unique(getDownloadCmd_ChIP(statiData, input=TRUE, axel=TRUE)), "downloadCmd_satiData")
# # prefixStrAspera <- "ascp -i $ASPERA/etc/asperaweb_id_dsa.openssh -QT -k1 -l300m anonftp@ftp.ncbi.nlm.nih.gov:/sra/sra-instant/reads/ByRun/sra/SRR/"
# # rsync指令前缀，所有SRR数据均用此
# # prefixStrRsync <- "rsync -aP rsync://ftp.ncbi.nlm.nih.gov:/sra/sra-instant/reads/ByRun/sra/SRR/"
# # prefixStrAxel <- ""
# #controlOligoData <- read.table("/sda/projects/LnChrom/highThroughputMissData_controlOligo.csv", stringsAsFactors=FALSE)
# #controlOligoData <- apply(controlOligoData, 2, trimws)
# #filePath <- apply(controlOligoData, 1, getDir_ChIP, input=FALSE)
# #checkDir(unique(as.character(filePath)))
# #write(unique(getDownloadCmd_ChIP(controlOligoData, input=FALSE, axel=TRUE)), "downloadCmd_controlOligo")
# # prefixStrAspera <- "ascp -i $ASPERA/etc/asperaweb_id_dsa.openssh -QT -l300m anonftp@ftp-private.ncbi.nlm.nih.gov:/sra/sra-instant/reads/ByRun/sra/SRR/"
# # rsync
# getDownloadCmd <- function(x, outfile=NULL, input=FALSE, aspera=TRUE, axel=FALSE, prefixStr=NULL){
#   res <- ""
#   if(is.character(x)){
#     res <- getDownloadCmd4Char(x, axel=axel, aspera=aspera)
#   }else{
#     res <- getDownloadCmd4Arr(x, input=input, axel=axel, prefixStr=prefixStr)
#   }
#   if(!is.null(outfile)){
#     write(res, outfile)
#   }
#   return(res)
# }

# ## 获得Aspera运行指令函数
# getDownloadCmd4Arr <- function(x, input=FALSE, axel=TRUE, prefixStr=NULL){
#   filePath <- apply(x, 1, getDir, input=input)
#   # 具有 input 的情况
#   if(input){
#     # 获得 URL 中关于 SRR 的字符串
#     sraStr_chip <- getSRR(x[,"SRR"])
#     sraStr_input <- getSRR(x[,"SRR_input"])
#     #得到aspera运行指令
#     if(axel){
#       resultStr1 <- paste(paste("axel -n 30 ftp://ftp.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByRun/sra/SRR/", sraStr_chip, sep=""), " -o ", filePath[1,], x[,"SRR"], ".sra", sep="")
#       resultStr2 <- paste(paste("axel -n 30 ftp://ftp.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByRun/sra/SRR/", sraStr_input, sep=""), " -o ", filePath[2,], x[,"SRR_input"], ".sra", sep="")
#     }else{
#       resultStr1 <- paste(paste(prefixStr, sraStr_chip, sep=""), filePath[1,])
#       resultStr2 <- paste(paste(prefixStr, sraStr_input, sep=""), filePath[2,])
#     }
#     resultStr <- unique(c(resultStr1, resultStr2))
#   }else{
#     # 获得 URL 中关于 SRR 的字符串
#     sraStr <- getSRR(x[,"SRR"])
#     # 拼接 Linux 下载指令
#     if(axel){
#       resultStr <- paste(paste("axel -n 30 ftp://ftp.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByRun/sra/SRR/", sraStr, sep=""), " -o ", filePath, x[,"SRR"], ".sra", sep="")
#     }else{
#       resultStr <- paste(paste(prefixStr, sraStr, sep=""), filePath)
#     }
#   }
#   resultStr
# }

# getDownloadCmd4Char <- function(x, axel=FALSE, aspera=TRUE){
#   # filePath <- apply(x, 1, getDir, input=input)
#   prefix <- ""
#   suffixPath <- ""
#   runCmd <- ""
#   if(aspera){
#     if(all(startsWith("SRP", x))){
#       suffixPath <- getSuffixPath(x, srr=FALSE)
#       prefix <- "ascp -i $ASPERA_HOME/etc/asperaweb_id_dsa.openssh -QT -l300m anonftp@ftp-trace.ncbi.nlm.nih.gov:sra/sra-instant/analysis/ByStudy/SRP/"

#     }else{
#       suffixPath <- getSuffixPath(x, srr=TRUE)
#       prefix <- "ascp -i $ASPERA_HOME/etc/asperaweb_id_dsa.openssh -QT -l300m anonftp@ftp-trace.ncbi.nlm.nih.gov:sra/sra-instant/reads/ByRun/sra/SRR/"
#     }
#     runCmd <- paste0(prefix, suffixPath)
#     outDir <- paste0("./", x, "/")
#     runCmd <- paste(runCmd, outDir)

#   }else{

#   }
#   return(runCmd)
# }
# #
# #
# ## 获得存储路径
# # 要求输入的变量包含如下信息
# # Cell	Method	Target	GSE	GSM	SRR	GSM_input	SRR_input	Type	Layout	ReadLength
# # U2OS	ChIRP-Seq	DINO	GSE76418	GSM2011201	SRR3066461	GSM2011205	SRR3066465	even	SINGLE	36
# # U2OS	ChIRP-Seq	DINO	GSE76418	GSM2011202	SRR3066462	GSM2011205	SRR3066465	odd	SINGLE	36
# # 具有 input，则返回 list
# # 包含 chip 和 input 路径
# # 其中 chip 路径上能够匹配 input 样本
# # Human/HUVEC/EZH2/GSE29611_GSM1003518_GSM733715/1.SRA
# # 没有 input，则返回 chip 路径
# # Human/HUVEC/EZH2/GSE29611_GSM1003518_GSM733715/1.SRA
# getDir <- function(x, input=TRUE){
#   if(input){
#     dirChIP <- paste0(paste(as.character(x[1:5]), collapse="/"), "/1.SRA/")
#     dirInput <- paste0(paste(as.character(x[c(1:2)]), collapse="/"), "/input/", x[7], "/1.SRA/")
#     resultDir <- c(dirChIP, dirInput)
#   }else{
#     resultDir <- paste0(paste(as.character(x[1:4]), collapse="/"), "/1.SRA/")
#   }
#   resultDir
# }
# #
# #
# ## 根据SRR号，获取下载指令尾部，即SRR部分字符串
# #
# # 输入 SRR ID
# # 例如 SRR453391
# # 返回 SRR453/SRR453391/SRR453391.sra
# # 或者返回 SRP002/SRP002535
# getSuffixPath <- function(x, srr=TRUE){
#   suffixPath <- character()
#   if(srr){
#     # 只适用 NCBI SRA 文件的下载
#     # NCBI ftp server 的路径如下
#     # ftp://ftp.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByRun/sra/SRR/SRR453/SRR453391/SRR453391.sra
#     # 返回 SRR453/SRR453391/SRR453391.sra
#     suffixPath <- paste(paste(substr(x, 1, 6), x, x, sep="/"), ".sra", sep="")
#   }else{
#     # NCBI ftp server 的路径如下
#     # ftp://ftp-trace.ncbi.nlm.nih.gov:sra/sra-instant/analysis/ByStudy/SRP/SRP002/SRP002535
#     # 返回 SRP002/SRP002535
#     suffixPath <- paste(substr(x, 1, 6), x, sep="/")
#   }
#   return(suffixPath)
# }



