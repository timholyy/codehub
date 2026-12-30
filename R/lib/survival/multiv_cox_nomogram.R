#' @TODO 构建多元cox回归模型，绘制诺莫图
#' @title ### 构建多元cox回归模型，绘制诺莫图
#' @param input 输入数据, 数据矩阵包含生存数据以及特征列
#' @param od 结果输出路径
#' @param feat_col 字符串向量，特征列
#' @param time_col 生存时间对应的列名
#' @param status_col 生存状态对应的列名
#' @param time_points 数值向量，计算的时间点，以年为单位；比如0.5,1,2等，可以一个也可以多个
#' @param observation 是否指定样本进行展示，默认为FALSE，不进行展示；若指定，则为TRUE（第一个样本）或者提供指定样本的行名
#' @param surtime_unit time_points转换成时间单位天的刻度，比如年转换成天则365
#' @param title 字符串，绘图的标题
#' @return
#' @examples multiv_cox_nomogram(input = data_infor, od = od, feat_col = c("Score", "Stage")）
#' @author *CY*
#'
multiv_cox_nomogram <- function(input = NULL, od = getwd(), feat_col = NULL, time_col = "time", status_col = "status",
                                time_points = c(1, 3, 5), surtime_unit = 365, observation = FALSE, title = "Nomogram") {
    check_dir(od)
    # 构建多元cox回归模型
    mult_cox_res <- multiv_cox_regression(input = input, od = od, feat_col = feat_col, time_col = time_col, status_col = status_col)
    # 绘图
    pacman::p_load(tidyverse, magrittr, rms, regplot)
    if (is.character(observation) | is.numeric(observation)) {
        regplot(
            reg = mult_cox_res$cox_model, # 绘制列线图的回归方程，可以是来自程序包stats、survival、rms、MASS 和 lme4，可支持的命令有glm,Glm,lm,ols,lrm,survreg,psm,coxph,cph,glm.nb,polr
            plots = c("density", "spikes"), # 指定预测变量的展示图类型，需要同时指定数值型变量和因子变量的绘图类型，默认plots=c("density","boxes") 指定数值型变量为密度图和分类变量为箱线图。
            # 第一项是设置非因子变量的绘图，绘图类型有：“no plot”[不绘图]、“density”[密度图]、“boxes”[盒状图]、“spikes”[尖峰图]、“ecdf”[经验累积分布函数]、“bars”[条形图]、“boxplot”[箱线图]、“violin”[小提琴图]或“bean”；
            # 第二项是因子变量的绘图，绘图类型有："no plot", "boxes", "bars" or "spikes"；
            center = TRUE, # 连续变量和因子变量参考水平在平均值处垂直对齐（TURE）还是在零处对齐（FALSE）
            observation = mult_cox_res$cox_data[observation, ], # 叠加观察。FALSE不进行任何叠加；叠加观察值以红色显示，TRUE为叠加第一行观察值，也可以直接指定任意一行或者按符合回归数据结构的数据框
            title = title, # 绘图的字符串标题。省略则显示回归对象名称+命令作为标题；
            points = TRUE, # 预测变量贡献表示方法，FALSE使用回归分数表示，TRUE则是由 0-100尺度表示。
            # 当TRUE时结果会返回一些数据框的列表，每个数据框对应一个预测变量，会显示该预测变量各水平/取值的得分，列表最后数据框对应的是总分到结果的查找表；
            failtime = time_points * surtime_unit, # 适用于生存模型，用于指定风险概率或生存时间分位数的临界值时间，如果省略或者NULL，则采用生存时间的中位值作为界值。
            # 例如，生存时间为天，failtime=c(366,731,1827)可以指定三个（1年、2年和5年）生存概率尺度，而failtime=c("50%","10%") 指定50%和10%的分位数尺度。
            prfail = TRUE, # 适用于生存模型，用于表明失效事件是发生在参数failtime指定的临界时间点之前还是之后。默认为TRUE表示之前，FALSE为之后。
            # 若为TRUE，则在参数failtime=c(366,731,1827)表示1年、2年和5年的累积发生率，若为FALSE，则表示超过1年、2年和5年的生存概率；
            baseS = NULL, # 适用于coxph和cph命令命令建立的回归，指定基线生存概率
            odds = FALSE, # 对于概率结果，列线图尺度是比值比（TRUE）还是概率（FALSE）
            nsamp = 10000, # 用于绘制协变量分布的随机数据子样本的大小；
            showP = TRUE, # P值是否用星号的标识出来，因子变量只标识最大显著水平；
            rank = NULL, # 各预测变量在列线图中的上下位置，是按系数range（范围）、sd（标准差）或者NULL（主效应顺序）
            subticks = FALSE, # 是否在线轴上显示次要的小刻度；
            interval = NULL, # 绘制置信和预测区间，取值confidence、prediction、NULL；
            clickable = FALSE # 是否激活鼠标对绘图的适时地交互式操作。激活状态时，可以更改分布图类型，也可以通过单击来更改观察值从而有效准确地计算最终得分
        )
    } else {
        regplot(
            reg = mult_cox_res$cox_model, # 绘制列线图的回归方程，可以是来自程序包stats、survival、rms、MASS 和 lme4，可支持的命令有glm,Glm,lm,ols,lrm,survreg,psm,coxph,cph,glm.nb,polr
            plots = c("density", "spikes"), # 指定预测变量的展示图类型，需要同时指定数值型变量和因子变量的绘图类型，默认plots=c("density","boxes") 指定数值型变量为密度图和分类变量为箱线图。
            # 第一项是设置非因子变量的绘图，绘图类型有：“no plot”[不绘图]、“density”[密度图]、“boxes”[盒状图]、“spikes”[尖峰图]、“ecdf”[经验累积分布函数]、“bars”[条形图]、“boxplot”[箱线图]、“violin”[小提琴图]或“bean”；
            # 第二项是因子变量的绘图，绘图类型有："no plot", "boxes", "bars" or "spikes"；
            center = TRUE, # 连续变量和因子变量参考水平在平均值处垂直对齐（TURE）还是在零处对齐（FALSE）
            observation = observation, # 叠加观察。FALSE不进行任何叠加；叠加观察值以红色显示，TRUE为叠加第一行观察值，也可以直接指定任意一行或者按符合回归数据结构的数据框
            title = title, # 绘图的字符串标题。省略则显示回归对象名称+命令作为标题；
            points = TRUE, # 预测变量贡献表示方法，FALSE使用回归分数表示，TRUE则是由 0-100尺度表示。
            # 当TRUE时结果会返回一些数据框的列表，每个数据框对应一个预测变量，会显示该预测变量各水平/取值的得分，列表最后数据框对应的是总分到结果的查找表；
            failtime = time_points * surtime_unit, # 适用于生存模型，用于指定风险概率或生存时间分位数的临界值时间，如果省略或者NULL，则采用生存时间的中位值作为界值。
            # 例如，生存时间为天，failtime=c(366,731,1827)可以指定三个（1年、2年和5年）生存概率尺度，而failtime=c("50%","10%") 指定50%和10%的分位数尺度。
            prfail = TRUE, # 适用于生存模型，用于表明失效事件是发生在参数failtime指定的临界时间点之前还是之后。默认为TRUE表示之前，FALSE为之后。
            # 若为TRUE，则在参数failtime=c(366,731,1827)表示1年、2年和5年的累积发生率，若为FALSE，则表示超过1年、2年和5年的生存概率；
            baseS = NULL, # 适用于coxph和cph命令命令建立的回归，指定基线生存概率
            odds = FALSE, # 对于概率结果，列线图尺度是比值比（TRUE）还是概率（FALSE）
            nsamp = 10000, # 用于绘制协变量分布的随机数据子样本的大小；
            showP = TRUE, # P值是否用星号的标识出来，因子变量只标识最大显著水平；
            rank = NULL, # 各预测变量在列线图中的上下位置，是按系数range（范围）、sd（标准差）或者NULL（主效应顺序）
            subticks = FALSE, # 是否在线轴上显示次要的小刻度；
            interval = NULL, # 绘制置信和预测区间，取值confidence、prediction、NULL；
            clickable = FALSE # 是否激活鼠标对绘图的适时地交互式操作。激活状态时，可以更改分布图类型，也可以通过单击来更改观察值从而有效准确地计算最终得分
        )
    }
}
