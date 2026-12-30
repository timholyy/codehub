# 很烂，没优化
getStackBarplot_markdown <- function(stackData, inputCols=set3Col4, horiz=FALSE, legend=TRUE, legendPos="topright", las=2, main=""){
   
    if(horiz){
        coord <- barplot(stackData, col=inputCols, horiz=horiz, beside=FALSE, main=main, cex.axis=0.8, las=2, border=FALSE)
        #text(as.numeric(stackData[1,]), as.numeric(coord), las=las, labels=stackData[2,])
    }else{
        coord <- barplot(stackData, col=inputCols, horiz=horiz, beside=FALSE, main=main, cex.axis=0.8, border=FALSE)
        #text(as.numeric(coord), as.numeric(stackData[1,]), las=las, labels=stackData[2,])
    }
    if(legend)
        legend(legendPos, legend=rownames(stackData), fill=inputCols, border=FALSE)

    print("plot complete")
}



