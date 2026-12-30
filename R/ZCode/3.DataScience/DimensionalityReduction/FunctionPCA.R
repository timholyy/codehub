#' @@ PCA分析
#' @param expressionMatrix matrix or data.frame，表达矩阵，行为样本，列为基因
# > head(expressionMatrix[,1:5])
#        ENSMUSG00000064351 ENSMUSG00000076258 ENSMUSG00000064370
# WT_D_1          14490.675           9155.230          10295.560
# WT_D_2          22810.259           8288.294          14189.147
# WT_D_3          10485.336           6961.270           6092.607
# WT_A_6           7018.685           5554.383           3382.150
# WT_A_7          52507.641          17475.779          20262.544
# WT_A_8           4774.657           3642.191           3513.227
# 注意，这里需要输入标准化后的数据，例如TPM等，不能输入count matrix
# 此外，对于表达谱数据，一般会取log2处理，但是这并不是一定的。因为log2处理会导致数据间的差异降低，因此对于不同的数据可能并不一定进行Log-transformed
#
#' @param groupLabel factor，分组变量，指明数据中的分组信息 
#' @param plotFile 字符变量，pdf的绝对存储地址，如 /home/longzl2017/dataScience/DimensionalityReduction/test.pdf
#' @param label 指明图形上点是否给对应出样本名。
#' Allowed values are "none". 
#' "ind" can be used to label only active individuals. 
#' "ind.sup" is for supplementary individuals. 
#' "quali" is for supplementary qualitative variables. 
#' "var" is for active variables. 
#' quanti.sup" is for quantitative supplementary variables.
#' @returnType 图形文件
#' @return 
#' 
#' @author dragon 2018.10.7

#' @note 该函数一般用于分析是否数据存在明显的批次效应---观察PCA结果是否直接存在明显的组别差异情况

FunctionPCA <- function(expressionMatrix=NULL, groupLabel=NULL, plotFile=NULL, label = c("none", "all", "ind", "ind.sup", "quali", "var", "quanti.sup")){
        library("FactoMineR")
        library("factoextra")
        # if(log_transform){
        #         expressionMatrix <- log2(expressionMatrix + 1)
        # }
        # PCA分析要求行为样本，列为变量
        # expressionMatrix <- t(expressionMatrix)
        
        res.pca <- PCA(expressionMatrix, scale.unit = TRUE, graph = F)
        plot1 <- fviz_eig(res.pca)
        # Graph of individuals. Individuals with a similar profile are grouped together.
        plot2 <- fviz_pca_ind(res.pca,
                        axes = c(1, 2),
                        col.ind = "cos2", # Color by the quality of representation
                        gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                        repel = TRUE,     # Avoid text overlapping
                        label = label[1]
        )
        if(is.null(groupLabel)){
                groupLabel <- rep("none", dim(expressionMatrix)[1])
        }
        if(is.factor(groupLabel)){
                groups <- groupLabel
        }else{
                groups <- as.factor(groupLabel)  
        }
	
        # plot3 <- fviz_pca_ind(res.pca,
        #              col.ind = groups, # color by groups
        #              addEllipses = TRUE, # Concentration ellipses
        #              ellipse.type = "confidence",
        #              legend.title = "Groups",
        #              repel = TRUE,
        #              label = label[1]
        # )
        # # # 在绘制的时候出现了如下错误
        # # > plot3
        # # Error in grid.Call.graphics(C_polygon, x$x, x$y, index) : 
        # #   invalid color name 'Col.'

        pca <- prcomp(expressionMatrix)
        pca_1 <- predict(pca)
        pca_1 <- as.data.frame(pca_1)
        pca_1$group <- groups
        pca_data_1_prcomp_2 <- pca_1[,1:2]# 选取的列数为主成分的个数
	# PC1 + PC2 样本分组情况
        plot4 <- ggplot(pca_data_1_prcomp_2, aes(x=PC1, y=PC2, colour=pca_1$group)) + geom_point() + theme_light()
        checkDir(dirname(plotFile))
        pdf(file = plotFile)
        plot(plot1)
        plot(plot2)
        # plot(plot3)
        plot(plot4)
        dev.off()
        
        return(res.pca)
}
