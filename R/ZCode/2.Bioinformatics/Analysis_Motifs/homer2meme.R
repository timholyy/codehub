#' @TODO 转换HOMER motif PWM矩阵为MEME格式
#' @param inFile 输入文件
#' @param outFile 输出文件
#' @returnType
#' @return
#'
#' @author ZGX
motif2meme <- function(inFile=NULL, outFile="newFile.meme"){
    # 是否有输入文件
    stopifnot(is.character(inFile))
    # 读入 motif 文件
    motif.file <- scan(file=inFile,character(0), sep="\n",quote=NULL)
    # 提取 motif header
    motif.index <- grep(pattern="^>",motif.file)
    # motif 数量
    n.motifs <- length(motif.index)
    output.list <- list()
    for (i in 1:n.motifs){
        # motif 的起始和终止行
        index.start <- motif.index[i]+1
        if(i<n.motifs){
            index.end <- motif.index[i+1]-1
        }else{
            index.end <- length(motif.file)
        }
        # 提取该 motif
        this_motif <- motif.file[index.start:index.end]
        # 建立该 motif PWM 矩阵
        this_motif.arr <- matrix(unlist(strsplit(this_motif,split="\t")), byrow=TRUE, ncol=4)
        mode(this_motif.arr) <- "numeric"
        colnames(this_motif.arr) <- c("A", "C","G","T")
        # 提取该 motif header
        header.string <- unlist(strsplit(motif.file[motif.index[i]], split="[\t]"))
        # motif header
        prob.string <- header.string[1]
        # motif p value
        p.idx <- grep("P:", header.string)
        pvalue <- gsub(".*P:", "P:", header.string[p.idx])
        #header.out <- paste(prob.string, pvalue, sep="\t")
        header.out <- prob.string
        # 输入文件流，写出转换格式后的 motif
        output.list[[i]] <- list(header.out, t(this_motif.arr))
    }
    output.list <- unlist(output.list, recursive=FALSE)
    for(i in 1:length(output.list)){
        tmp <- output.list[[i]]
        if(is.matrix(tmp)){
            write.table(tmp, file=outFile, append=TRUE, col.names=FALSE,row.names=FALSE,sep="\t",quote=FALSE)
        }else{
            write(tmp, file=outFile, append=TRUE)
        }
    }
    print("matrix has been converted to MEME")
}
