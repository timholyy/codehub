## 对数据进行总体的summary


# data, list或matrix或data.frame或向量
#	要求具有names
# fileName, 写出的pdf路径
# addText, 是否在每根柱上添加对应的值
# legend, 是否添加legend，
#         虽然是vector时也可以加，但没意义
#         在矩阵时调用，legend为行名
# legendPos, legend位置, topleft, topright .etc
# inputCols, 
# horiz, 是否水平排布
# main, 得到的barplot中的main将是list的names
getBoxplot_markdown <- function(data, addText=FALSE, legend=FALSE, legendPos="topleft", inputCols=set3Col7, horiz=FALSE, outline=FALSE, las=2, main=""){
    #.XColors(xcols)
    # 判断是否是矩阵
    if(is.matrix(data) || is.data.frame(data)){
    # 因为barplot接受的是vectot or matrix
    # 因此若是data.frame，则转换
    if(is.data.frame(data)){
        print("input data.frame, converting...")
        data <- as.matrix(data)
    }
    print("input matrix, plotting...")
    # 获取返回的坐标
    coord <- boxplot(data, col=inputCols, horizontal=horiz, outline=outline, las=las, main=main, cex.axis=0.8)
    # legend为行名
    if(legend)
        legend(legendPos, legend=rownames(data), fill=inputCols, border=FALSE)
    }
    if(is.list(data)){
        coord <- boxplot(data, col=inputCols, horizontal=horiz, outline=outline, las=las, main=main, cex.axis=0.8)
        if(legend)
            legend(legendPos, legend=names(data), fill=inputCols, border=FALSE)
    }
    print("plot complete")
}

