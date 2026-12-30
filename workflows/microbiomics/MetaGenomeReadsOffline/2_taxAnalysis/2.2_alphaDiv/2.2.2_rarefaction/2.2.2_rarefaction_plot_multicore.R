suppressPackageStartupMessages(library(vegan))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))
## 读取输入文件
main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  df <- read.table(paste0(indir, "/", table), sep = "\t", header = T, stringsAsFactors = T, check.names = F, row.names = "taxonomy", quote = "")
  df <- df[, -1]
  df$taxonomy <- NULL
  data1 <- data.frame("sample-id" = colnames(df))
  
  # for (i in seq(1, floor((min(colSums(df))) * 0.95), by = floor(((min(colSums(df))) * 0.95) / 9))) {
  #   for (j in 1:10) {
  #     otu_df <- as.data.frame(rrarefy(t(df), i))
  #     var <- paste0("depth-", i, "_iter-", j)
  #     if (index == "Chao1") {
  #       alphadf <- data.frame(estimateR(otu_df)[2, ])
  #       colnames(alphadf) <- var
  #     } else if (index == "Goods_coverage") {
  #       Goods_coverage <- 1 - rowSums(otu_df == 1) / rowSums(otu_df)
  #       alphadf <- data.frame(Goods_coverage)
  #       colnames(alphadf) <- var
  #     } else if (index == "Simpson") {
  #       Simpson <- diversity(otu_df, index = "simpson")
  #       alphadf <- data.frame(Simpson)
  #       colnames(alphadf) <- var
  #     } else if (index == "Pielou_e") {
  #       Shannon <- diversity(otu_df, index = "shannon", base = exp(1))
  #       Observed_species <- estimateR(otu_df)[1, ]
  #       Pielou_e <- Shannon / log(Observed_species, exp(1))
  #       alphadf <- data.frame(Pielou_e)
  #       colnames(alphadf) <- var
  #     } else if (index == "Shannon") {
  #       Shannon <- diversity(otu_df, index = "shannon", base = exp(1))
  #       alphadf <- data.frame(Shannon)
  #       colnames(alphadf) <- var
  #     } else if (index == "Observed_species") {
  #       alphadf <- data.frame(estimateR(otu_df)[1, ])
  #       colnames(alphadf) <- var
  #     }
  #     data1 <- cbind(data1, alphadf)
  #   }
  # }

  if(file.exists("data1.RData")=="TRUE"){
  load("data1.RData")
  }else{
  # 创建一个集群并注册
  cl <- makeCluster(10)
  registerDoParallel(cl)
  for (i in seq(1, floor((min(colSums(df))) * 0.95), by = floor(((min(colSums(df))) * 0.95) / 9))) {
      data2 <- foreach(j = 1:10, .combine = cbind,.packages='vegan',.export=c("index","df")) %dopar% {
        otu_df <- as.data.frame(rrarefy(t(df), i))
        var <- paste0("depth-", i, "_iter-", j)
        if (index == "Chao1") {
          alphadf <- data.frame(estimateR(otu_df)[2, ])
          colnames(alphadf) <- var
        } else if (index == "Goods_coverage") {
          Goods_coverage <- 1 - rowSums(otu_df == 1) / rowSums(otu_df)
          alphadf <- data.frame(Goods_coverage)
          colnames(alphadf) <- var
        } else if (index == "Simpson") {
          Simpson <- diversity(otu_df, index = "simpson")
          alphadf <- data.frame(Simpson)
          colnames(alphadf) <- var
        } else if (index == "Pielou_e") {
          Shannon <- diversity(otu_df, index = "shannon", base = exp(1))
          Observed_species <- estimateR(otu_df)[1, ]
          Pielou_e <- Shannon / log(Observed_species, exp(1))
          alphadf <- data.frame(Pielou_e)
          colnames(alphadf) <- var
        } else if (index == "Shannon") {
          Shannon <- diversity(otu_df, index = "shannon", base = exp(1))
          alphadf <- data.frame(Shannon)
          colnames(alphadf) <- var
        } else if (index == "Observed_species") {
          alphadf <- data.frame(estimateR(otu_df)[1, ])
          colnames(alphadf) <- var
        }
        return(alphadf)
      }
      data1 <- cbind(data1, data2)
    }
  stopImplicitCluster()
  stopCluster(cl)
  save(data1, file = "data1.RData")
  }

  row.names(data1) <- data1[, 1]
  df <- data1[, -1]
  df <- round(df, digits = 4)
  map <- read.table(paste0(mapdir, "/", map), sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", row.names = NULL, colClasses = 'character')
  dff <- df
  for (i in 1:(ncol(df) - 2)) {
    if (any(is.na(dff[, i]))) df[, colnames(dff)[i]] <- NULL
  }
  df <- df[map[, 1], ]
  df$Treat1 <- map[, 3]
  depth <- unique(matrix(unlist(strsplit(colnames(df), split = "-|_"))[1:(4 * (ncol(df) - 2))], ncol = 4, byrow = T)[, 2])
  ## 获取作图数据
  if (type == "sample") {
    data <- data.frame(Treat = as.vector(t(replicate(map[, 1], n = length(depth)))), depth = rep(depth, t = length(map[, 1])))
    df2 <- data
    data$step <- rep(c(1:length(depth)), t = length(map[, 1]))
    df2[, 3:7] <- t(mapply(1:nrow(data), FUN = function(x) {
      boxplot.stats(as.numeric(df[data[x, 1], (10 * data[x, 3] - 9):(10 * data[x, 3])]))$stats
    }))
  } else {
    suppressMessages(library(dplyr))
    df %>%
      as_tibble() %>%
      group_by(Treat1) %>%
      summarise_if(is.numeric, mean) %>%
      data.frame() -> df
    group <- unique(map[, 3])
    data <- data.frame(Treat = as.vector(t(replicate(group, n = length(depth)))), depth = rep(depth, t = length(group)))
    df2 <- data
    data$step <- rep(c(1:length(depth)), t = length(group))
    df2[, 3:7] <- t(mapply(1:nrow(data), FUN = function(x) {
      boxplot.stats(as.numeric(df[data[x, 1], (10 * data[x, 3] - 9):(10 * data[x, 3])]))$stats
    }))
  }
  df2[, 3:7] <- round(df2[, 3:7], digits = 4)
  colnames(df2) <- c("treat", "depth", "min", "lower", "mid", "upper", "max")
  return(list(df1 = dff, df2 = df2)) ## df1为给客户的，df2为绘图用的
}
