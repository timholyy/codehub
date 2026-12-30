#' @TODO 预测药物敏感性基于pRRophetic(2017 last update)




drug_sensitivity_chemo <- function(input=NULL, drug=c("Cisplatin", "Gemcitabine", "Bortezomib")){
  # 安装package pRRophetic
  # ridge需要GSL依赖
  # sudo apt install libgsl-dev
  # BiocManager::install(c('sva', 'car', 'genefilter', 'preprocessCore', 'ridge', 'hms'))
  # 不能直接从Bioconductor安装pRRophetic，得下载压缩包安装
  # 安装包下载地址: https://osf.io/5xvsg/     OSF Storage (United States)--pRRophetic_0.5.tar.gz
  # 或者 wget -o pRRophetic_0.5.tar.gz https://osf.io/dwzce/?action=download
  # 安装
  # install.packages("pRRophetic_0.5.tar.gz", repos = NULL, dependencies = TRUE)
  library(pRRophetic)
  #包中例子数据
  # data("bortezomibData") # exprDataBortezomib

  ###（1）参数设置区
  param  <- list(
    expMat = exprDataBortezomib,					# matrix(numeric),类型的表达谱矩阵,行为基因列为样本，要求基因ID无重复    
    drug = "Bortezomib",	        # 字符串类型，要预测敏感性的药物名称（来自CGP）
    selection = -1,  # duplicate geneID如何处理：默认等于-1，表示询问用户，选择以下三种选项之一；等于1表示进行summarize（取均值）；等于2表示删掉所有的重复基因ID行
    # 1. Summarize duplicated gene ids by their mean value (acceptable in most cases)
    # 2. Disguard all duplicated genes (recommended if unsure)
    # 3. Abort (if you want to deal with duplicate genes ids manually)
    
    # 以下这些参数仅当需要自行训练模型时方需要改动
    tissueType = "all", # 指定是否只在CGP细胞系的一个子集上训练模型，该子集通过选择细胞系来源的组织类型设定，默认选择"all", 可选 "allSolidTumors" (everything except for blood), "blood", "breast", "CNS", "GI tract" ,"lung", "skin", "upper aerodigestive"	
    batchCorrect = "eb", # 如何对训练集和测试集去除批次效应，默认"eb"即采用ComBat, 可选"qn"即quantiles normalization，"none" 即 不作处理。
    removeLowVaryingGenes = 0.2, # 多少比例的 low varying genes 被删掉，默认 20 percent 
    minNumSamples = 10 # How many training and test samples are requried. 
  )
  ###（2）运行区
  test <- pRRopheticPredict(testMatrix = param$expMat, drug = param$drug)
  #结果test是预测得分向量，长度等于样本个数
  # class(test)
  # [1] "numeric"

  ###  
  #' 3.利用pRRophetic包对TI-CD8Sig score得分组耐药性（顺铂Cisplatin，吉他西滨Gemcitabine）进行预测。
  #' 
  ################## Date:  Sat Sep 26 19:56:00 2020 #############
  #
  param  <- list(expMat = exprData, drug = "Cisplatin")
  Cisplatin_sensitivity <- pRRopheticPredict(testMatrix = param$expMat, drug = param$drug)
  param  <- list(expMat = exprData, drug = "Gemcitabine")
  Gemcitabine_sensitivity <- pRRopheticPredict(testMatrix = param$expMat, drug = param$drug)

  # test 与 得分高低两组的标签进行整合
  score.df$Cisplatin_sensitivity <- Cisplatin_sensitivity
  score.df$Gemcitabine_sensitivity <- Gemcitabine_sensitivity

  # ggboxplot画图
}













