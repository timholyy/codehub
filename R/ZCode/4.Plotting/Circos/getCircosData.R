## 转化 raw.list 为 circos 能用的数据格式
#
# circos.raw.list, 输入的原始数据，需要经过 conv2circosFormat 转换
# type, 每个环的 circos 类型
# cirWidth, 每个环的宽度
# colors, 每个环的颜色
#
getCircosData <- function(circos.raw.list, type="highlight", init.r=0.4, cirWidth=0.12, colors=c("vvlpred", "vvlpgreen", "vvlpblue", "vvlppurple", "vvlporange", "vvlpyellow", "vvlgrey")){
    # 输入list长度，即circos画多少圈
    circos.raw.list.length <- length(circos.raw.list)
    # 校正 type，允许type自循环
    repTime <- circos.raw.list.length/length(type)
    typeVector <- rep(type, repTime)
    # 确定 circos 环的半径坐标
    # init.r <- 1-cirWidth*circos.raw.list.length
    inner.r <- cumsum(c(init.r, rep(cirWidth, (circos.raw.list.length-1))))
    #outter.r <- cumsum(c((init.r+cirWidth), rep(cirWidth,7)))
    outter.r <- cumsum(c((init.r+cirWidth), rep(cirWidth,length(circos.raw.list))))
    circosData <- list()
    for(i in 1:circos.raw.list.length){
        inputData <- circos.raw.list[[i]]
        inputInner.r <- inner.r[i]
        inputOutter.r <- outter.r[i]
        inputType <- typeVector[i]
        inputColor <- colors[i]
	#RSA(inputType, inputData, inputInner.r, inputOutter.r, inputColor)
        print(paste(inputType, inputInner.r, inputOutter.r, inputColor, sep=" "))
	circosData[[i]] <- creat.circos.plot.data.ser(type=inputType, data=inputData, internal.radius=inputInner.r, external.radius=inputOutter.r, stroke_color=inputColor)
        #circosData[[i]] <- RSE(IP("creat.circos.plot.data.ser", type=inputType, data=inputData, internal.radius=inputInner.r, external.radius=inputOutter.r, stroke_color=inputColor))
    }
    return(circosData)
}

