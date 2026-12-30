#' @TODO 利用ggplot输出散点图
#' @param  inputArr 输入矩阵，行为样本，列为特征
# > head(inputArr)
#              RP11-368I23.2 RP11-742D12.2     RAB4B AP000892.6  C12orf5
# TCGA.OR.A5LH     0.0000000    0.33359044 16.213776 0.28175813 8.445155
# TCGA.OR.A5JD     0.1156203    0.24465088  5.765302 0.04238614 2.219944
# TCGA.OR.A5K4     0.0000000    0.29468138  4.125686 0.05463674 1.548918
# TCGA.OR.A5JA     0.0000000    0.58270512 13.587154 0.20471722 5.682489
# TCGA.OR.A5J3     0.0000000    0.06966141 11.962647 0.16731949 9.551126
# TCGA.OR.A5K9     0.0000000    0.44648771 10.019015 0.09532597 5.128867
#' @param  outfile 输出文件路径，如果为NULL，则返回ggplot对象
#' @param  xcol x轴变量
#' @param  ycol y轴变量
#' @param  title 标题
#' @param  color 点的颜色。可以输入字符串，例如"black"。可以输入列名，基于特定的列区分点的颜色，此时color_manual或col_pal_name有效
#' @param  color_manual 指定点的颜色
#' @param  col_pal_name 指定点的颜色
#' @param  add 添加线性回归还是loess回归
#' @param  facet.by 基于哪一列的值，划分多个panel
#' @param  Marginal_Density 是否添加密度图
#' @returnType
#' @return
#'
#' @author ZGX
scatter_ggplot <- function(inputArr=NULL, outfile=NULL, xcol=NULL, ycol=NULL, title = NULL, 
    color="black", color_manual=NULL, col_pal_name="lancet", add=c("reg.line", "loess"), facet.by=NULL, Marginal_Density=FALSE){
    library(ggpubr) 
    scatter_ggobj <- ggscatter(inputArr, x=xcol, y=ycol, color=color, add=add[1], conf.int=TRUE, add.params=list(color = 'blue', fill='lightgray'), title=title)
    if(is.null(color_manual)){
        scatter_ggobj <- scatter_ggobj + color_palette(col_pal_name)
    }else{
        scatter_ggobj <- scatter_ggobj +  scale_color_manual(values = alpha(color_manual, 0.3))
        # scale_color_manual(values=color_manual) + scale_alpha(0.3)
    }
    # exprs_str <- paste0("scatter_ggobj <- ggscatter(inputArr, x=", xcol, ", y=", ycol, ", color=", group, ", add='", add[1], "', conf.int=TRUE, add.params=list(color = 'blue', fill='lightgray')) + color_palette('lancet')")
    # eval(parse(text=exprs_str))
    scatter_ggobj <- scatter_ggobj + stat_cor(method = "pearson")
    # scatter_ggobj <- scatter_ggobj + theme_bw()
    # library(ggExtra)
    # scatter_ggobj + stat_smooth(show.legend=TRUE)
    # ggMarginal(scatter_ggobj, type = "density", size=7)
    # ggMarginal(scatter_ggobj, type = "boxplot", size=9)
    if(Marginal_Density){
        library(cowplot)
        # Marginal densities along x axis
        xdens <- axis_canvas(scatter_ggobj, axis = "x") + geom_density(data=inputArr, aes(x=risk_score_median, fill=dataset), alpha=0.7, size=0.2) + fill_palette("lancet")
        ydens <- axis_canvas(scatter_ggobj, axis = "y", coord_flip = TRUE) + geom_density(data=inputArr, aes(x=OS_time, fill=dataset), alpha=0.7, size=0.2) + coord_flip() + fill_palette("lancet")
        # Marginal densities along y axis
        scatter_ggobj_1 <- insert_xaxis_grob(scatter_ggobj, xdens, grid::unit(.2, "null"), position = "top")
        scatter_ggobj_2 <- insert_yaxis_grob(scatter_ggobj_1, ydens, grid::unit(.2, "null"), position = "right")
        ggsave(filename=outfile, plot=scatter_ggobj_2, device="pdf")
        return(scatter_ggobj_2)
    }
    if(!is.null(facet.by)){
        scatter_ggobj <- scatter_ggobj + facet_wrap(formula(paste0("~", facet.by)))
    }
    # 添加标题并居中
    if(!is.null(title)){
        scatter_ggobj <- scatter_ggobj + labs(title=title)+ theme(plot.title = element_text(hjust = 0.5))
    }
    if(!is.null(outfile)){
        checkDir(dirname(outfile))
        # pdf(outfile)
        # print(scatter_ggobj)
        # dev.off()
        ggsave(filename=outfile, plot=scatter_ggobj, device="pdf")
    }
    
    return(scatter_ggobj)
}


  # library(grid)
  # library(ggplot2)
  # library(lubridate)
  
  # # install.packages("ggplot2")
  # # load package and data
  # options(scipen=999) # turn‐off scientific notation like 1e+48
  # library(ggplot2)
  # theme_set(theme_bw()) # pre‐set the bw theme.
  # data("midwest", package = "ggplot2")
  # # midwest <‐ read.csv("http://goo.gl/G1K41K") # bkup data source
  # # Scatterplot
  # gg <‐ ggplot(midwest, aes(x=area, y=poptotal)) +
  # geom_point(aes(col=state, size=popdensity)) +
  # geom_smooth(method="loess", se=F) +
  # xlim(c(0, 0.1)) +
  # ylim(c(0, 500000)) +
  # labs(subtitle="Area Vs Population",
  # y="Population",
  # x="Area",
  # title="Scatterplot",
  # caption = "Source: midwest")
  # plot(gg)


  # 在散点图上圈出一些点
  # # install 'ggalt' pkg
  # # devtools::install_github("hrbrmstr/ggalt")
  # options(scipen = 999)
  # library(ggplot2)
  # library(ggalt)
  # midwest_select <‐ midwest[midwest$poptotal > 350000 &
  # midwest$poptotal <= 500000 &
  # midwest$area > 0.01 &
  # midwest$area < 0.1, ]
  # # Plot
  # ggplot(midwest, aes(x=area, y=poptotal)) +
  # geom_point(aes(col=state, size=popdensity)) + # draw points
  # geom_smooth(method="loess", se=F) +
  # xlim(c(0, 0.1)) +
  # ylim(c(0, 500000)) + # draw smoothing line
  # geom_encircle(aes(x=area, y=poptotal),
  # data=midwest_select,
  # color="red",
  # size=2,
  # expand=0.08) + # encircle
  # labs(subtitle="Area Vs Population",
  # y="Population",
  # x="Area",
  # title="Scatterplot + Encircle",
  # caption="Source: midwest")

# ========================================================================================================================
# 绘制散点图 -- ggplot
# ========================================================================================================================
# 使用以下测试
# /home/zgx/Documents/Projects/RCodes/Projects/Project-Temp/heatmap_circle/get_cor_heatmap.R
# library(ggstatsplot)
# for(i in signature_cols){
#   for(j in marker_cols){
#     # 设置文件路径
#     outfile <- paste0("Res/scatter/", colnames(raw_data_scale)[i], "_", colnames(raw_data_scale)[j], ".pdf")
#     # 确保目录存在
#     checkDir(dirname(outfile))
#     # 构建ggplot object
#     ggobj <- ggscatterstats(data=raw_data_scale, x=colnames(raw_data_scale)[i], y=colnames(raw_data_scale)[j],
#       type = "robust", # type of test that needs to be run
#       conf.level = 0.95, # confidence level
#       xlab=colnames(raw_data_scale)[i], # label for x axis
#       ylab=colnames(raw_data_scale)[j], # label for y axis
#       line.color = "yellow", # changing regression line color line
#       ggtheme = theme_bw(), # choosing a different theme
#       ggstatsplot.layer = FALSE, # turn off ggstatsplot theme layer
#       marginal.type = "density", # type of marginal distribution to be displayed
#       xfill = "#0072B2", # color fill for x-axis marginal distribution
#       yfill = "#009E73", # color fill for y-axis marginal distribution
#       xalpha = 0.6, # transparency for x-axis marginal distribution
#       yalpha = 0.6, # transparency for y-axis marginal distribution
#       centrality.para = "median", # central tendency lines to be displayed
#       messages = FALSE # turn off messages and notes
#     )
#     # 输出
#     ggsave(ggobj, file=outfile)
#   }
# }


# drawExprs <- paste0('ggobj <- ggscatterstats(data=raw_data_scale, x=', colnames(raw_data_scale)[i], ', y=', colnames(raw_data_scale)[j], ', type = "robust", 
#   conf.level = 0.95, 
#   xlab=colnames(raw_data_scale)[i], 
#   ylab=colnames(raw_data_scale)[j], 
#   line.color = "yellow", 
#   ggtheme = theme_bw(), 
#   ggstatsplot.layer = FALSE, 
#   marginal.type = "density", 
#   xfill = "#0072B2", 
#   yfill = "#009E73", 
#   xalpha = 0.6, 
#   yalpha = 0.6, 
#   centrality.para = "median", 
#   messages = FALSE 
#   )')
# eval(parse(text=drawExprs))





  # # devtools::install_github("hrbrmstr/ggalt")
  # library(ggplot2)
  # library(ggalt)
  # library(ggfortify)
  # theme_set(theme_classic())
  # # Compute data with principal components ‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐
  # df <‐ iris[c(1, 2, 3, 4)]
  # pca_mod <‐ prcomp(df) # compute principal components
  # # Data frame of principal components ‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐
  # df_pc <‐ data.frame(pca_mod$x, Species=iris$Species) # dataframe of principal components
  # df_pc_vir <‐ df_pc[df_pc$Species == "virginica", ] # df for 'virginica'
  # df_pc_set <‐ df_pc[df_pc$Species == "setosa", ] # df for 'setosa'
  # df_pc_ver <‐ df_pc[df_pc$Species == "versicolor", ] # df for 'versicolor'
  # # Plot ‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐‐
  # ggplot(df_pc, aes(PC1, PC2, col=Species)) +
  # geom_point(aes(shape=Species), size=2) + # draw points
  # labs(title="Iris Clustering",
  # subtitle="With principal components PC1 and PC2 as X and Y axis",
  # caption="Source: Iris") +
  # coord_cartesian(xlim = 1.2 * c(min(df_pc$PC1), max(df_pc$PC1)),
  # ylim = 1.2 * c(min(df_pc$PC2), max(df_pc$PC2))) + # change axis limits
  # geom_encircle(data = df_pc_vir, aes(x=PC1, y=PC2)) + # draw circles
  # geom_encircle(data = df_pc_set, aes(x=PC1, y=PC2)) +
  # geom_encircle(data = df_pc_ver, aes(x=PC1, y=PC2))





  # 当散点图中的点有很多重叠时，可以通过重叠越多，点越大的方式进行可视化
  # # load package and data
  # library(ggplot2)
  # data(mpg, package="ggplot2")
  # # mpg <‐ read.csv("http://goo.gl/uEeRGu")
  # # Scatterplot
  # theme_set(theme_bw()) # pre‐set the bw theme.
  # g <‐ ggplot(mpg, aes(cty, hwy))
  # g + geom_count(col="tomato3", show.legend=F) +
  # labs(subtitle="mpg: city vs highway mileage",
  # y="hwy",
  # x="cty",
  # title="Counts Plot")
