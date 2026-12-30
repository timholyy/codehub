quantify_salmon <- function(){

        # ##--------------------------step7:salmon定量--------------------------------------
        # source("/IJob/J25/Process/code/scRNA_pipeline/7.FunctionSalmon.R")
        # salmon.quant(fastqDir = "/IData/SingleCell/scRNAseq/Breast/results/SRP066982/trim_galore", indexPath = "/IJob/J25/Data/salmon/gencode_v28_transcripts_index", outDir = "/IData/SingleCell/scRNAseq/Breast/results/SRP066982/salmon_quant")
        # transcript2gene.quant(quantDir = "/IData/SingleCell/scRNAseq/Breast/results/SRP066982/salmon_quant", outDir = "/IData/SingleCell/scRNAseq/Breast/results/SRP066982/salmon_quant", type = "salmon")

}



#' @TODO 使用salmon对RNA-seq进行定量
# Date:  Fri Apr 13 21:03:30 2018 ------------------------------
# Function: 使用salmon对RNA-seq进行定量
# salmon有多种定量模式，目前采用的是更新且速度更快的quasi-mapping
# 
###################################################################

#' @TODO 建立quasi-mapping模式index文件
#' @param outDir index文件输出绝对路径，如/IJob/J25/Data/salmon/gencode_v28_transcripts_index 
#' @param type index类型，salmon支持两种: quasi和fmd，目前只支持quasi
#' @param k 有效匹配的最小可接受长度，官方文档说明，k设置为31对于read长度为75bp或者更长效果要好，如果用户需要处理更短的read，可以考虑设置一个更小的k值。
#' @param transcriptomeFile 参考转录组文件绝对地址。salmon采用的是参考转录组，不建议使用参考基因组 
#' @param salmonPath salmon软件的可执行文件地址 
#' @returnType salmon quasi-mapping模式的index文件
#' @return index要求的一系列文件
#' 
#' @author 龙志林

salmon.index <- function(outDir, type = "quasi", k = 31, transcriptomeFile = "/IJob/J25/Data/salmon/gencode.v28.transcripts.fa", salmonPath = "/IJob/J25/softwares/Salmon-v0.9.1/bin/salmon"){
        index.command <- paste(salmonPath, "index -t", transcriptomeFile, "-i", outDir, "--type", type, "-k", k, sep = " ")
        system(index.command)
}

#' @TODO salmon定量
#' @param fastqDir fastq文件目录 
#' @param indexPath salmon转录组index文件目录 
#' @param outDir 输出目录 
#' @param fastqType 确认输入格式为直接的fastq文件。默认为FALSE，适合经过trim galore处理过的数据。
#' @param threads 线程数目 
#' @param salmonPath salmon软件的可执行文件地址 
#' @returnType salmon定量产生的信息文件
#' @return 转录本定量结果文件quant.sf
#' 
#' @author 龙志林

#' @note 
#' 目前设定的文件匹配模式是固定的，如果不一定，需要自行更改
#' 对于fastqType为True时，只支持字符开头的模式，如ERR123456、DRR123456/，如果包含特殊字符(如_)，则可能需要进一步确认
salmon.quant <- function(fastqDir, indexPath, outDir, fastqType = FALSE, threads = 20, salmonPath = "/IJob/J25/softwares/Salmon-v0.9.1/bin/salmon"){
        if(!dir.exists(fastqDir)){
                return(cat(fastqDir, "not exist!please check...\n"))
        }
        
        if(!dir.exists(indexPath)){
                return(cat(indexPath, "not exist!please check...\n"))
        }
        #建立大存储目录
        if(!dir.exists(outDir)){
                if(!is.null(outDir)){
                        dir.create(outDir)
                        chomd.command <- paste("chmod 777", outDir, sep = " ")
                        system(chomd.command)
                }
        }
        
        #由于有些数据是混杂single-end和paired-end，所以需要区分出来
        #同时衔接trim galore的输出结果
        if(!fastqType){
                ##双末端
                paired.fastqfile1 <- list.files(fastqDir, pattern="_1_val_1.fq.gz$", full.names=TRUE, recursive=F)
                paired.fastqfile2 <- list.files(fastqDir, pattern="_2_val_2.fq.gz$", full.names=TRUE, recursive=F)
                paired.sampleName <- list.files(fastqDir, pattern="_1_val_1.fq.gz$", full.names=F, recursive=F)
                paired.sampleName <- gsub("_1_val_1.fq.gz$", "", paired.sampleName)
                ##单末端
                single.fastqfile <- list.files(fastqDir, pattern="_trimmed.fq.gz$", full.names=TRUE, recursive=F)
                single.sampleName <- list.files(fastqDir, pattern="_trimmed.fq.gz$", full.names=F, recursive=F)
                single.sampleName <- gsub("_trimmed.fq.gz$", "", single.sampleName) 
        }else{
                ##双末端
                paired.fastqfile1 <- list.files(fastqDir, pattern="_1.fastq.gz$", full.names=TRUE, recursive=F)
                paired.fastqfile2 <- list.files(fastqDir, pattern="_2.fastq.gz$", full.names=TRUE, recursive=F)
                paired.sampleName <- list.files(fastqDir, pattern="_1.fastq.gz$", full.names=F, recursive=F)
                paired.sampleName <- gsub("_1.fastq.gz$", "", paired.sampleName)
                ##单末端，目前只支持SRR/DRR/ERR
                single.fastqfile <- list.files(fastqDir, pattern="[a-zA-Z]+\\d+.fastq.gz$", full.names=TRUE, recursive=F)
                single.sampleName <- list.files(fastqDir, pattern="[a-zA-Z]+\\d+.fastq.gz$", full.names=F, recursive=F)
                single.sampleName <- gsub(".fastq.gz$", "", single.sampleName) 
        }

        if(length(paired.sampleName) > 0){
                cat("文库类型为paired-end\n")
                for(i in 1:length(paired.sampleName)){
                        #构建输出目录
                        sampleDir <- file.path(outDir, paired.sampleName[i])
                        dir.create(sampleDir)
                        chomd.command <- paste("chmod 777", sampleDir, sep = " ")
                        system(chomd.command)
                        
                        paired.command <- paste(salmonPath, "quant -i", indexPath, "-p", threads, "-l A --seqBias --gcBias -1", paired.fastqfile1[i], "-2", paired.fastqfile2[i], "-o", sampleDir, sep = " ")
                        system(paired.command)
                }
        }
        
        if(length(single.sampleName) > 0){
                cat("文库类型为single-end\n")
                for(i in 1:length(single.sampleName)){
                        #构建输出目录
                        sampleDir <- file.path(outDir, single.sampleName[i])
                        dir.create(sampleDir)
                        chomd.command <- paste("chmod 777", sampleDir, sep = " ")
                        system(chomd.command)
                        
                        paired.command <- paste(salmonPath, "quant -i", indexPath, "-p", threads, "-l A --seqBias --gcBias -r", single.fastqfile[i], "-o", sampleDir, sep = " ")
                        system(paired.command)
                }
        }
}

#' @TODO 使用tximport包将salmon定量的转录本表达转换为基因表达水平
#' tximport只是导入salmon定量的转录本TPM和count值，将同一个基因转录本异构体加和，计算出基因水平的TPM和count
#' @param quantDir salmon定量结果目录 
#' @param outDir 结果输出目录 
#' @param type 使用软件类型。目前只支持salmon 
#' @param txOut 计算转录本水平的表达，还是基因水平的上表达。默认为FALSE，即计算基因水平的表达
#' @returnType list
#' @return gene.expression.matrix 包含4个matrix对象：abundance, counts, length和lengthScaledTPM。其中abundance为基因表达TPM矩阵，counts为基因表达count矩阵，length为每个基因的平均转录本长度，lengthScaledTPM为使用library size和转录本长度矫正的估计出的count
#' @author 龙志林

#' @note countsFromAbundance 设置从abundance估计count的方式。tximport默认为no，即直接从定量软件中加和同一个基因转录本count值；scaledTPM，基于library size和定量软件计算出TPM重新估计count；lengthScaledTPM，基于library size、所有样本中平均转录本长度和定量软件计算出TPM重新估计count
#' scaledTPM、lengthScaledTPM两种方式，基于TPM重新估计每个基因的count，而不是直接加和salmon计算的转录本count值，这种方式能够帮助矫正文库差异和转录本长度

# 2026-12-31 说明：本版本假定 gencode 风格转录本名（transcript|gene），直接从 quant.sf 第一列拆 tx2gene，
# 返回 TPM/count/lengthScaledTPM/length 四个矩阵。若需使用自定义 tx2gene（非 gencode 注释）或指定
# countsFromAbundance，请用 quantify_kallisto.R 中的 transcript2gene.quant_kallisto()（原名与本函数冲突，已改名）。
transcript2gene.quant <- function(quantDir, outDir, type = c("none", "salmon", "sailfish", "kallisto", "rsem"), txOut = FALSE){
        if(!dir.exists(quantDir)){
                return(cat(quantDir, "not exist!please check...\n"))
        }
        
        quantFiles <- list.files(quantDir, pattern="^quant.sf$", full.names=TRUE, recursive=T)
        if(length(quantFiles) == 0){
                return(cat(quantDir, "not file exist in !please check...\n"))
        }
        
        sampleName <- list.files(quantDir, pattern="^quant.sf$", full.names=F, recursive=T)
        sampleName <- gsub("/quant.sf", "", sampleName)
        names(quantFiles) <- sampleName
        
        ##由于使用gencode中定量出quant.sf包含转录本和基因名字信息，且样本间是一致的
        ##利用quant.sf中第一列信息，构建tx2gene
        ##同时修改quant.sf中对应信息
        geneInfo <- read.table(file = quantFiles[1], sep = "\t", stringsAsFactors = F, header = T)
        geneInfo <- geneInfo[,1]
        infoMatrix <- sapply(geneInfo, function(x){
                attr <- unlist(strsplit(x, "\\|"))
                return(attr)
        })
        infoMatrix <- t(infoMatrix)
        save(infoMatrix, file = file.path(outDir, "infoMatrix.RData"))
        
        tx2gene <- data.frame(quant.id = rownames(infoMatrix), gene.id = infoMatrix[, 2])
        
        library(tximport)
        library(readr)
        gene.expression.matrix <- tximport(files = quantFiles, type = type, tx2gene = tx2gene, txOut = txOut, countsFromAbundance = "no")
        gene.TPM.matrix <- gene.expression.matrix$abundance
        gene.count.matrix <- gene.expression.matrix$counts
        gene.length.matrix <- gene.expression.matrix$length
        
        gene.expression.matrix <- tximport(files = quantFiles, type = type, tx2gene = tx2gene, txOut = txOut, countsFromAbundance = "lengthScaledTPM")
        gene.lengthScaledTPM.matrix <- gene.expression.matrix$counts
        
        gene.expression.matrix <- list(TPM = gene.TPM.matrix, count = gene.count.matrix, lengthScaledTPM = gene.lengthScaledTPM.matrix, length = gene.length.matrix)
        save(gene.expression.matrix, file = file.path(outDir, "gene.expression.matrix.RData"))
}
