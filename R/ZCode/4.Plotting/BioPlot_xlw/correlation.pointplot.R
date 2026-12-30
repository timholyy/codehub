#' @@ 两个预测子间的散点图
#' @param  scoreMatrix 两个预测子score矩阵, 行为样本，列为预测子
#' @param  
#' @returnType 
#' @return 
#' 
#' @author dragon


correlation.pointplot <- function(scoreMatrix){
        library(ggplot2)
        library(psych)
        
        # 去除NA
        scoreMatrix <- scoreMatrix[complete.cases(scoreMatrix),]
        
        a <- scoreMatrix
        scoreMatrix <- as.data.frame(scoreMatrix)
        colnames(scoreMatrix) <- c("x", "y")
        # 计算相关性
        spearman.res <- cor.test(scoreMatrix[,1], scoreMatrix[,2], method = "spearman")
        pearson.res <- cor.test(scoreMatrix[,1], scoreMatrix[,2], method = "pearson")
        
        # 格式化相关性输出，便于在图上画出
        spearman_label <- paste0("spearman\n", "cor=", round(spearman.res$estimate,3), "\n", "P=", round(spearman.res$p.value, 3))
        pearson_label <- paste0("pearson\n", "cor=", round(pearson.res$estimate,3), "\n", "P=", round(pearson.res$p.value, 3))
        # 适应性输出图位置设置
        position_x1 <- min(scoreMatrix[,1])
        position_x2 <- max(scoreMatrix[,1])
        position_x <- position_x1 + (position_x2 - position_x1)*0.15
        position_y1 <- min(scoreMatrix[,2])
        position_y2 <- max(scoreMatrix[,2])
        position_y <- position_y1 + (position_y2 - position_y1)*0.15
        
        # 散点图
        p <- ggplot(scoreMatrix, aes(x=x, y=y))+ geom_point() + stat_smooth(method=lm) + geom_text(x=position_x1+position_x, y=position_y2*0.9, aes(label=spearman_label), color = "blue") + geom_text(x=position_x2*0.9, y=position_y1+position_y, aes(label=pearson_label), color = "blue") + xlab(colnames(a)[1]) + ylab(colnames(a)[2])
        return(p)
}
