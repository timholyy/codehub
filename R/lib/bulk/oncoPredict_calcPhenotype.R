#' @TODO 基于oncoPredict包的calcPhenotype函数预测药物IC50（未经过log处理）
#' @title ### 基于oncoPredict包的calcPhenotype函数预测药物IC50（基于公共数据库的药物数据或者用户自定义的数据作为训练集，去预测测试集的结果）
#' @details 默认的数据库底层数据见路径/Pub/Users/cuiye/database/drug_DataFiles/Training_Data/，值得注意的是CTRP2数据库使用的表达谱是未经过log转换的
#' @param valid_exp 矩阵或者数据框，测试集的表达谱，基因在行样本在列
#' @param train_exp 矩阵或者数据框，训练集的表达谱，基因在行样本在列；默认为NULL，可以用户自定义
#' @param train_ptype 矩阵或者数据框，训练集药物的IC50值，样本或者细胞系在行药物在列；默认为NULL，可以用户自定义
#' @param database 字符串，默认使用的药物数据库，包括CTRP2、GDSC1、GDSC2，默认使用GDSC2，当用户自定义训练集时，此参数不起作用
#' train和database二选一，优先使用train
#' @param od 字符串，输出路径
#' @param drug_list 字符串向量，用于预测的药物列表，默认为NULL，即全部药物（全部药物特别慢）
#' @examples data_ic50 <- oncoPredict_calcPhenotype(valid_exp = train_data$tumor_exprs, database = "GDSC1", drug_list = drug_list, train_exp = NULL, train_ptype = NULL, od = od)
#' @author *CY*
#'
oncoPredict_calcPhenotype <- function(valid_exp = NULL, database = "GDSC2", train_exp = NULL, train_ptype = NULL, od = getwd(),
                                      drug_list = NULL) {
    mkdir(od)
    old_wd <- getwd()
    on.exit(setwd(old_wd), add = TRUE)
    setwd(od)
    library(oncoPredict)
    library(tidyverse)
    if ((!is.null(train_exp) & !is.null(train_ptype)) | !is.null(database)) {
        if ((is.null(train_exp) | is.null(train_ptype)) & !is.null(database)) {
            dir <- str_glue("{DATAHUB}/Drug/Training_Data/")
            train_exp <- readRDS(list.files(path = dir, recursive = TRUE, full.names = TRUE, pattern = str_glue("{database}_Expr"))[1])
            train_ptype <- readRDS(list.files(path = dir, recursive = TRUE, full.names = TRUE, pattern = str_glue("{database}_Res"))[1]) %>% exp()
        }
        if (!is.null(drug_list)) {
            train_ptype <- train_ptype[, colnames(train_ptype) %in% drug_list]
        }
        calcPhenotype(
            trainingExprData = as.matrix(train_exp), # 用于训练的表达谱
            trainingPtype = as.matrix(train_ptype), # 用于训练的药物IC50值，可以根据需求给部分药物的结果，全部药物特别慢
            testExprData = as.matrix(valid_exp), # 我们自己分析所用表达谱
            batchCorrect = "eb", #   "eb" for ComBat
            powerTransformPhenotype = TRUE,
            removeLowVaryingGenes = 0.2,
            minNumSamples = 10,
            printOutput = TRUE,
            removeLowVaringGenesFrom = "rawData"
        )
        result <- read.csv(file = str_glue("{od}/calcPhenotype_Output/DrugPredictions.csv"), row.names = 1)
        return(result)
    } else {
        message("输入参数不全")
    }
}
