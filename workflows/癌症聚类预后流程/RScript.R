#!/usr/local/bin/Rscript

if (!requireNamespace("crayon", quietly = TRUE)) {
  install.packages("crayon", dependencies = TRUE)
}
library(optparse)
library(crayon)
# 描述参数的解析方式
option_list <- list(
	make_option(c("-d", "--workdirectory"), type = "character", action = "store", default = FALSE, help = "工作目录路径"),
    make_option(c("-s", "--step"), type = "character", default = FALSE,
              action = "store", help = "运行哪一步分析，一共9步可选init、precluster、premodel、xgene、model、cluster、score、drug、icb，第precluster和premodel步为主干测试，具体含义见语雀文档")
    )

# 解析参数
opt = parse_args(OptionParser(option_list = option_list, add_help_option =TRUE,
                              usage = "Usage: %prog [options] \nDescription: 分型建模流程!"))

wd <- opt$workdirectory
step <- opt$step

# 获取脚本所在目录（用于 init 步骤复制 src）
script_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a, value = TRUE)
  if (length(m)) normalizePath(dirname(sub("^--file=", "", m[1]))) else normalizePath(getwd())
})

if(step == "init"){
	suppressWarnings(dir.create(wd, recursive = TRUE))
    setwd(wd)
    dir.create("data")
    dir.create("results")
    file.copy(from = file.path(script_dir, "src"), to = wd, overwrite = FALSE, recursive = TRUE)
    message(crayon::blue("----- 项目文件初始化成功------")) 
}else if(step %in% c("precluster","premodel","xgene","model","cluster","score","drug","icb")){
	setwd(wd)
    # 本项目所有提前载入的包和设置
    options(bitmapType = "cairo") # for VS code plot
    # pre-library packages
    if (!requireNamespace("pacman", quietly = TRUE)) {
    install.packages("pacman", dependencies = TRUE)
    }
    library(pacman)
    p_load(tidyverse, magrittr, data.table, conflicted, RCircos)
    conflicted::conflict_prefer("filter", "dplyr", quiet = TRUE)
    switch(step,
        precluster = source("src/module/0.precluster.R"),
        premodel = source("src/module/0.premodel.R"),
        xgene = source("src/module/1.0.xgene特征.R"),
        model = source("src/module/2.0.建模.R"),
        cluster = source("src/module/3.0.cluster.R"),
        score = source("src/module/4.0.score.R"),
        drug = source("src/module/5.不同评分分组的化疗耐药性.R"),
        icb = source("src/module/6.不同评分分组的免疫治疗响应.R")
    )
}else {
    message(crayon::red("--step只支持init、precluster、premodel、xgene、model、cluster、score、drug、icb参数"))
}