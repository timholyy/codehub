####################################################################################
# 整体功能简介：
# 该函数可以根据基因突变对样本进行分类，绘制相应的KM生存曲线，以及进行logrank检验
###################################################################################
# 重要使用函数简介
# 代码中共包括三个函数：
# 1）grouping.bymutation.singleMarker：用于处理按某个基因突变将样本分成两类的函数
# 2）grouping.bymutation.twoMarker：用于处理按某个基因或者多个基因突变将样本分成至少三类
# 3）plot.surv：用于绘制KM曲线以及进行logrank检验
###################################################################################
#  论坛网址：http://210.46.85.145/showtopic-2216.aspx

###################################################################################
# 创建作者: 赵二杰
# 日期：2018/08/28
###################################################################################


###################################################################################
# 修改日志
###################################################################################
# 1) 日期：2018/10/19               修改者：赵二杰
#    简要修改内容：添加函数说明，函数内容未改动
# 
# 
###################################################################################
# 2) 日期：2019/5/11               修改者：许力文
#    简要修改内容：添加plot.surv的函数返回值，返回log-rank检验P值
# 为了计算返回的P值，在构造生存对象时增加了一个对象 km.diff
# 
###################################################################################

###################################################################################
#函数一 grouping.bymutation.singleMarker
#' @description 依据单个基因是否突变对样本进行分类
#' @param markers marker基因的名字
#' @param clinical.data  干净的临床数据，每行代表一个样本，每列代表样本的不同临床信息
#' @param mutation.data  干净的突变数据，每行代表一个突变，每列代表突变的相关信息
#' @return 返回的是带有标签的临床数据，最后一列sample.label为分类标签，是通过这个函数产生的，必须为factor
grouping.bymutation.singleMarker <- function(markers, 
                                  clinical.data, 
                                  mutation.data
)
{
  #STEP 1:处理markers，要求markers必须有效
  markers <- intersect(markers ,unique(mutation.data$Gene_Symbol));
  if(length(markers) == 0)
  {
    stop("所选则的marker并未出现在突变谱中！")
  }
  
  #STEP 2:处理样本，保留在突变数据和临床数据中共同出现的样本
  common.sample <- intersect(unique(mutation.data$Patient_ID), clinical.data$Patient_ID );
  clinical.data <- clinical.data[clinical.data$Patient_ID %in% common.sample, ];
  mutation.data <- mutation.data[mutation.data$Patient_ID %in% common.sample, ];
  
  #STEP 3:对样本进行分类，根据是否突变将样本分为突变型和野生型
  label <- c(paste(markers[1], "WT",sep = " "),paste(markers[1], "mut",sep = " "));
  mut.sample <- unique(mutation.data[mutation.data$Gene_Symbol %in% markers,"Patient_ID"]);
  clinical.data$'sample.label' <- factor(label[as.numeric(clinical.data$Patient_ID %in% mut.sample)+1], levels = label);
  return(clinical.data)
}


#函数二 grouping.bymutation.twoMarkers
#' @description 依据两个marker基因是否突变对样本进行分类
#' @param markers marker基因的名字
#' @param clinical.data  干净的临床数据，每行代表一个样本，每列代表样本的不同临床信息，至少包含三列：Patient_ID表示临床样本ID；event表示结局事件；time表示样本的结局事件时间
#' @param mutation.data  干净的突变数据，每行代表一个突变，每列代表突变的相关信息，至少包含两列：Gene_Symbol表示发生突变的基因名；Patient_ID表示对应突变所在的样本ID（必须与临床信息的样本ID一致）
#' @return 返回的是带有标签的临床数据，最后一列sample.label为分类标签，是通过这个函数产生的，必须为factor
grouping.bymutation.twoMarkers <- function(markers, 
                                           mutation.data, 
                                           clinical.data
)
{
  
    #STEP 1:处理markers，要求markers必须有效
    markers <- intersect(markers ,unique(mutation.data$Gene_Symbol));
    if(length(markers) == 0)
    {
        stop("所选则的marker并未出现在突变谱中！")
    }
  
  
    #STEP 2:处理样本，保留在突变数据和临床数据中共同出现的样本
    common.sample <- intersect(unique(mutation.data$Patient_ID), clinical.data$Patient_ID );
    clinical.data <- clinical.data[clinical.data$Patient_ID %in% common.sample, ];
    mutation.data <- mutation.data[mutation.data$Patient_ID %in% common.sample, ];
  
  
    #STEP 3: 依据特定的方法将样本分类，分配分类标签
  
    mut.sample1 <- unique(mutation.data[mutation.data$Gene_Symbol %in% markers[1],"Patient_ID"]);
    mut.sample2 <- unique(mutation.data[mutation.data$Gene_Symbol %in% markers[2],"Patient_ID"]);
    
    label1 <- c(paste(markers[1],"WT",sep = ""),paste(markers[1],"mut",sep = ""));
    label2 <- c(paste(markers[2],"WT",sep = ""),paste(markers[2],"mut",sep = ""));
    
    sample.label1 <- factor(label1[as.numeric(clinical.data$Patient_ID %in% mut.sample1)+1], levels = label1);
    sample.label2 <- factor(label2[as.numeric(clinical.data$Patient_ID %in% mut.sample2)+1], levels = label2);
    sample.label <- paste(sample.label1, sample.label2, sep="&");  
  
    #STEP 4：更换样本标签格式为常用的类型，并添加标签到clinical.data中，记作sample.label 

    label.level <- c("WT", paste("only", markers[1],"mut"), paste("only", markers[2],"mut"), paste(markers[1],"and", markers[2],"mut"));
    
    sample.label[which(sample.label == paste(markers[1],"WT","&",markers[2],"WT",sep = ""))] <- label.level[1]
    sample.label[which(sample.label == paste(markers[1],"WT","&",markers[2],"mut",sep = ""))] <- label.level[3];
    sample.label[which(sample.label == paste(markers[1],"mut","&",markers[2],"WT",sep = ""))] <- label.level[2];
    sample.label[which(sample.label == paste(markers[1],"mut","&",markers[2],"mut",sep = ""))] <- label.level[4];
    
    clinical.data$sample.label <- factor(sample.label, levels = label.level);
  
    return(clinical.data)
}


#函数三 plot.surv
#' @description 绘制KM曲线并且进行logrank检验
#' @param clinical.data 具有分类标签的临床数据信息，至少包含四列：Patient_ID表示临床样本ID；event表示样本事件结局(数值型或逻辑型)；time表示样本事件的时间（数值型）；最后一列是通过上面的分类函数产生的分类标签sample.label，必须是factor
#' @param upper.time: 数值型，生存时间上限，必须与clinical.data中的单位一致，默认为NULL；如果使用，超过年限的样本将被去掉
#' @param xscale：字符型，允许的选项包括"d_m"，"d_y"，"m_d"，"m_y"，"y_d"和"y_m"，其中d =天，m =月和y =年。 例如，xscale =“d_m”会将x轴单位从几天转换为几个月
#' @param unit.xlabel: x轴label展示的时间单位，四种选择：c("year", "month", "week", "day"),分别代表年，月，周，天，必须与最终图中展示使用的时间单位一致
#' @param surv.median.line: 在中位生存期时绘制水平/垂直线的字符向量，允许的值包括c（"none"，"hv"，"h"，"v"）中的一个，v：垂直，h：水平
#' @param risk.table: 逻辑向量，是否绘制risk.table，默认为TRUE
#' @param pval: 逻辑向量，是否给出log rank p值，默认为TRUE
#' @param survival.event: 结局事件的类型，允许的值包括c(“Overall Survival”, “Progress Free Survival”)等
#' @param main: 主标题的名字

plot.surv <- function(clinical.data,
                      upper.time=NULL,
                      xscale = c( "d_m", "d_y", "m_d", "m_y", "y_d", "y_m"),#用于转换x轴坐标刻度
                      unit.xlabel = c("year", "month", "week", "day"),#所用生存时间的单位,
                      surv.median.line = c("none", "hv", "h", "v"),#是否画出中位生存时间，默认不给出
                      risk.table = c(TRUE, FALSE),#是否显示risk table
                      pval = c(TRUE, FALSE),#是否给出log-rank的p值
                      conf.int = c(FALSE, TRUE),#是否画出置信区间
                      main=NULL,#主标题名字
                      survival.event=c("Overall Survival", "Progress Free Survival")#事件类型
)
{
    options(stringsAsFactors = FALSE);
    
    #载入生存分析包
    require(survival);
    require(survminer);
    require(RColorBrewer);
    require(gridExtra);
    
    survival.event <- survival.event[1];
    unit.xlabel <- unit.xlabel[1];
    
    #去除生存时间超过upper.time的样本
    if(!is.null(upper.time))
    {
        clinical.data <- clinical.data[clinical.data$time <= upper.time,]
    };
    
    #选择日期格式 
    xSL <- data.frame(xScale=c(1,7,30,365.25),xLab=c("Days","Weeks","Months","Years"), stringsAsFactors=FALSE)
    switch(unit.xlabel, year={xScale <- 365.25;}, month={xScale <- 30;}, week={xScale <- 7;}, day={xScale <- 1})
    xLab <- xSL[which(xSL[,1]==xScale),2];
    
    #构造颜色
    t.name <- levels(clinical.data$sample.label);
    colors <- c("#808080","#EA4335","#4285F4","#FBBC05","#34A853","#000000");#顺序：灰，红，蓝，黄，绿，黑
    t.col <- colors[1:length(t.name)];
    
    #构造生存对象
    km.curves <- survfit(Surv(time, event)~sample.label, data=clinical.data);
    km.diff<-survdiff(Surv(time, event)~sample.label, data=clinical.data);
    
    #构造生存图像中图例显示文字
    legend.content <- substr(names(km.curves$strata),start = 14,stop = 1000);
    
    #ggsurvplot绘制生存图像
    ggsurv <- ggsurvplot(
                         km.curves,               # survfit object with calculated statistics.
                         data = clinical.data,             # data used to fit survival curves.
                         palette = t.col,
                         
                         #图的主题构架
                         risk.table = risk.table[1],       # show risk table.
                         pval = pval[1],             # show p-value of log-rank test.
                         surv.median.line = surv.median.line[1],  # add the median survival pointer.
                         title = main,     #主标题名字
                         font.main = 15,       #主标题字体大小              
                         xlab = paste("Time","in",xLab,sep = " "),   # customize X axis label.
                         ylab = survival.event,   # customize Y axis label.
                         
                         #图例设置
                         legend.title = "", #图例标题，一般不用，设为空
                         legend.labs = legend.content, #图例文字描述
                         legend = c(0.8,0.9), #图例的位置，取值在【0,1】之间
                         font.legend = 9,     #图例字体大小
                         
                         #risk table设置
                         tables.theme = theme_cleantable(),#table主题
                         risk.table.title = "No. at risk:",#table标题
                         risk.table.y.text.col = T, # 使用颜色代替Y轴文字
                         risk.table.y.text = FALSE, # Y轴不使用文字注释
                         tables.height = 0.15,      # table的高度
                         risk.table.fontsize = 3    # risk table内文字的大小
                        );
    ggsurv$plot <- ggsurv$plot + theme(plot.title = element_text(hjust = 0.5), plot.margin = unit(c(5.5, 5.5, 5.5, 50), "points"));#图的标题居中
    ggsurv$table <- ggsurv$table + theme(plot.title = element_text(hjust = -0.04), plot.margin = unit(c(5.5, 5.5, 5.5, 50), "points"));#图的标题居中

    #判断分类的类数，如果只有两类，就不必计算两两之间的log rank p值
    if(length(t.name) > 2)
    {
    
    #计算pairwise的log rank的p值
    res <- pairwise_survdiff(Surv(time, event)~sample.label, data=clinical.data);
    pairwise.pvalue <- round(res$p.value, digits = 4);
    pairwise.pvalue[which(pairwise.pvalue < 0.0001)] <- "<0.0001";
    pairwise.pvalue[is.na(pairwise.pvalue)] <- "-"
    
    #添加表格
    tt <- ttheme_minimal(
                         core = list(fg_params = list(col = "black"),bg_params = list(fill = NA, col = "black")),
                         colhead = list(fg_params = list(col = NA),bg_params = list(fill = t.col, col = "black")),
                         rowhead = list(fg_params = list(col = NA, hjust = 1),bg_params = list(fill = c("white",t.col[-1]), col = "black"))
                        );
    pairwise.table <- tableGrob(pairwise.pvalue, theme = tt);
    ggarrange(ggarrange(ggsurv$plot, ggsurv$table,nrow=2,heights=c(2,0.5)), pairwise.table, nrow=2,heights = c(2,0.5),labels = c("","p from pairwise comparisons"), hjust = 0, font.label = list(size = 15, face = "plain"))
    }
    else
    {
    print(ggsurv)
    }
    return(1 -pchisq(km.diff$chisq,length(km.diff$n)-1))
}
