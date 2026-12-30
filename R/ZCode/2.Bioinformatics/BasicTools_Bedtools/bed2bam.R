#' @TODO 批量处理bed成bam
#' @param 
#' @param 
#' @param 
#' @returnType
#' @return
#'
#' @author ZGX
 
#####
###########################
## 2.Bed文件批量处理成bam文件
###########################
### 1. 批量处理bed成bam
### fileDir：是gz文件的最上级的文件夹，将里面的所有.gz文件解压 

 ###@@@ bedtools 与Samtools连用将Bed文件转为sort的Bam文件
 ### fileDir：是gz文件的最上级的文件夹，将里面的所有.bed文件转成bam
 ### outDir:输出文件的目录，名字自动与输入文件名字一致，只是。bed改成了。bam
bed2bam <- function(inputBED, hg19=TRUE, outDir){
  outBam <- sub(".bed", ".bam", paste(outDir, basename(inputBED), sep="/"));
  out.prefix <- sub(".bam", "",outBam); 
 ## bedtools转成bed->bam
 if(hg19){ ##hg19基因组
  system(command=paste("/pub2/yufl2012/genome/software/bedtools/bedtools-master/bin/bedtools bedtobam -i",
               inputBED, "-g /pub2/yufl2012/genome/software/bedtools/bedtools-master/genomes/human.hg19.genome > ",outBam, sep=" "));
  } else{  ##hg18基因组
   system(command=paste("/pub2/yufl2012/genome/software/bedtools/bedtools-master/bin/bedtools bedtobam -i",
               inputBED, "-g /pub2/yufl2012/genome/software/bedtools/bedtools-master/genomes/human.hg18.genome > ",outBam, sep=" "));
  }			   
 ## Samtools将转换的bam文件sort ------Usage: samtools sort [-on] [-m <maxMem>] <in.bam> <out.prefix>
  system(command= paste("/pub1/xiaoyun/Bin/Samtools sort -m 500000000", outBam, out.prefix, sep=" ")) ;
} 

### @@@ function 2:给定一个目录dir，然后将其中所有的bed文件都转成bam；输出排好序的bam文件
### 如果在输出文件目录下有该bed的目录，那么不建立目录也不转换bam文件
# bed2bam.dealDir <- function(fileDir, hg19=TRUE){
#    bed.files <- list.files(fileDir, all.files = T, full.names = T, recursive = T); ##列出所有文件
#    bed.files <- bed.files[grep(".bed", bed.files)]; ## 提取其中.bed文件
#    ##@@ 对bed文件开始循环转换
#    outDirs <- sub("BED", "BAM", dirname(bed.files));
#    exist.dir <- list.dirs(unique(dirname(outDirs)))
#    for(i in 1:length(bed.files)){
#     if(sum(exist.dir==outDirs[i])==0){ #这个目录不存在，怎建立目录并转换bed到bam；如果目录存在不管是否有文件都不处理了
#         dir.create(outDirs[i]);
#         system(command= paste("chmod 775", outDirs[i], sep=" "));
#         print(i);
#         print(dirname(bed.files[i]));
# 	    print(outDirs[i])
#         outDir1= outDirs[i];
#         bed2bam(inputBED=bed.files[i], hg19= hg19, outDir=outDir1);
# 	 }
#    }
# } 

# bed2bam.dealDir("/pub5/xiaoyun/BigData/Epigenome/H3K27me3/ChIPBED")
# bed2bam.dealDir("/pub5/xiaoyun/BigData/Epigenome/H3K27me3/InputBED")












