suppressPackageStartupMessages(library(vegan))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(magrittr))

# 样本抽平
mk_rarefy <- function(indir, samples, df) {
  
  # 创建一个集群并注册
  cl <- makeCluster(10)
  registerDoParallel(cl)

  # 按照每个样本对应的抽平深度单独抽平
  # even_samples_deps所有样本的不同抽平深度的抽平结果表格
  even_samples_deps <<- list() 
  for (sample in samples) {
    
    # 一个样本的不同抽平深度的抽平结果表格
    even_sample_deps <- data.frame() 
    
    for (i in floor(seq(1, sum(df[, sample]) * 0.95, length.out = 10))) {
      
      # 一个样本在同一个抽平深度重复抽平10次的结果表格
      even_sample_dep_rep <- foreach(j = 1:10, .combine = cbind, .packages = "vegan", .export = c("df")) %dopar% {
        even_sample_dep <- as.data.frame(t(rrarefy(df[, sample], i)))
        colnames(even_sample_dep) <- paste0("depth-", i, "_iter-", j)
        return(even_sample_dep)
      }
      
      # 将每个样本在不同抽平深度的重复10次抽平合并在even_sample_deps变量内
      if (ncol(even_sample_deps) > 0) {
        even_sample_deps <- rbind(even_sample_deps, t(even_sample_dep_rep))
      } else {
        even_sample_deps <- t(even_sample_dep_rep)
      }
      
    }
    # 将所有样本在不同抽平深度的重复10次抽平结果合并放置在even_samples_deps的列表sample内
    even_samples_deps[[sample]] <<- even_sample_deps
  }

  # 按统一抽平深度标准抽平
  even_group_deps <<- list()
  for (sample in samples) {
    
    even_sample_deps <- data.frame()
    
    for (i in floor(seq(1, min(colSums(df)) * 0.95, length.out = 10))) {
      
      even_sample_dep_rep <- foreach(j = 1:10, .combine = cbind, .packages = "vegan", .export = c("df")) %dopar% {
        even_sample_dep <- as.data.frame(t(rrarefy(df[, sample], i)))
        colnames(even_sample_dep) <- paste0("depth-", i, "_iter-", j)
        return(even_sample_dep)
      }
      
      # 将每个样本在不同抽平深度的重复10次抽平合并在even_sample_deps变量内
      if (ncol(even_sample_deps) > 0) {
        even_sample_deps <- rbind(even_sample_deps, t(even_sample_dep_rep))
      } else {
        even_sample_deps <- t(even_sample_dep_rep)
      }
    }
    
    # 将不同抽平深度的重复10次的不同样本合并到even_group_deps
    even_group_deps[[sample]] <<- even_sample_deps
  }
  
  ## 关闭
  stopImplicitCluster()
  stopCluster(cl)
  
  ## 返回抽平后的表格
  all_even_df <<- list()
  all_even_df[["sample"]] <<- even_samples_deps
  all_even_df[["group"]] <<- even_group_deps
  return(all_even_df)
}

# 计算alpha多样性指数
get_alpha <- function(all_even_df, index, sample) {
  if (index == "Chao1") {
    alpha_df <- as.data.frame(estimateR(all_even_df[[sample]])[2, ])
  } else if (index == "Goods_coverage") {
    alpha_df <- as.data.frame(1 - rowSums(all_even_df[[sample]] == 1) / rowSums(all_even_df[[sample]]))
  } else if (index == "Simpson") {
    alpha_df <- as.data.frame(diversity(all_even_df[[sample]], index = "simpson"))
  } else if (index == "Pielou_e") {
    Shannon <- diversity(all_even_df[[sample]], index = "shannon", base = exp(1))
    Observed_species <- estimateR(all_even_df[[sample]])[1, ]
    alpha_df <- as.data.frame(Shannon / log(Observed_species, exp(1)))
  } else if (index == "Shannon") {
    alpha_df <- as.data.frame(diversity(all_even_df[[sample]], index = "shannon", base = exp(1)))
  } else if (index == "Observed_species") {
    alpha_df <- data.frame(estimateR(all_even_df[[sample]])[1, ])
  }
  return(alpha_df)
}

## 读取输入文件
main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  # 读入输入文件数据表格
  #df <- read.table(paste0(indir, "/", table), sep = "\t", header = T, stringsAsFactors = T, check.names = F,  quote = "")
  df <- fread(paste0(indir, "/", table), check.names = F, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  #print(head(df))
  df <- df[, -1]
  rownames(df) <- df[,ncol(df)]
  df[,ncol(df)] <- NULL
  samples <- colnames(df)
  
  # 获取抽平后数据表格
  # if (nchar(rdata) > 0){
  if (file.exists(paste0(indir, "/rarefy.RData"))) {
    load(paste0(indir, "/rarefy.RData"))
  } else {
    all_even_df <- mk_rarefy(indir, samples, df)
    save(all_even_df, file = paste0(outdir, "/rarefy.RData"))
  }
  all_even_df <- all_even_df[[type]]

  # 读取map文件，获取样本信息
  map_df <- read.table(paste0(mapdir, "/", map), sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", row.names = NULL, colClasses = "character")
  samples <- map_df[, 1]
  groups <- map_df[, 3]

  # 按样本绘图，获取绘图数据
  if (type == "sample") {
    
    deps <- Treats <- steps <- c()
    alpha_samples <- data.frame("sample-id" = rownames(all_even_df[[1]]))
    
    for (sample in samples) {
      alpha_sample <- get_alpha(all_even_df, index, sample)
      alpha_samples <- cbind(alpha_samples, alpha_sample)
      # 获取每个样本的抽平深度
      # dep <- rownames(alpha_samples) %>% strsplit(., split = "-|_") %>% unlist() %>% matrix(., ncol = 4, byrow = T) %>% as.data.frame()  %$% .[, 2] %>% unique %>% as.character() %>% as.numeric()
      temp <- rownames(alpha_sample) %>% 
           strsplit(., split = "-|_") %>% 
           unlist()
      
      dep <- temp[ (1:(10*10)) * 4 - 2 ] %>% unique()
      deps <- as.numeric(c(deps, dep))
      # 获取抽平次数
      # step <- rownames(alpha_samples) %>% strsplit(., split = "-|_") %>% unlist() %>% matrix(., ncol = 4, byrow = T) %>% as.data.frame()  %$% .[, 4] %>% unique %>% as.character() %>% as.numeric()
      step <- temp[ (1:(10*10)) * 4 ] %>% unique()
      steps <- as.numeric(c(steps,step)) 
      # 获取10次样本重复
      Treats <- c(Treats, rep(sample, t = 10))
    }
    
    df <- t(alpha_samples[, -1])
    
    treat_dep <- data.frame(Treats = Treats, deps = deps, steps=steps)
    df_result <- treat_dep[,1:2]
   
    # 获取绘图数据stats，合并到df_result内
    # df_result[, 3:7] <- t(mapply(1:nrow(treat_dep), FUN = function(x) {
    #   boxplot.stats(as.numeric(df[treat_dep[x, 1], (10 * treat_dep[x, 3] - 9):(10 * treat_dep[x, 3])]))$stats
    # }))
    
  } else {
    # 按分组绘图，获取绘图数据
    alpha_samples <- data.frame("sample-id" = rownames(all_even_df[[1]]))
    for (sample in samples) {
      alpha_sample <- get_alpha(all_even_df, index, sample)
      alpha_samples <- cbind(alpha_samples, alpha_sample)
    }
    row.names(alpha_samples) <- alpha_samples[, 1]
    # df <- data1[, -1]
    df_group <- as.data.frame(t(alpha_samples[, -1]))
    df_group$Treat1 <- groups
    # 获取抽平深度
    temp <- colnames(df_group) %>% 
      strsplit(., split = "-|_") %>% 
      unlist()
    
    dep <- temp[ (1:(10*10)) * 4 - 2 ] %>% unique()
    # depth <- unique(matrix(unlist(strsplit(colnames(df_group), split = "-|_"))[1:(4 * (ncol(df_group) - 2))], ncol = 4, byrow = T)[, 2])

    df_group %>%
      as_tibble() %>%
      group_by(Treat1) %>%
      summarise_if(is.numeric, mean) %>%
      data.frame() -> df
    
    group <- unique(groups)
    Treat = as.vector(t(replicate(group, n = length(dep))))
    deps = rep(dep, t = length(group))
    steps = rep(c(1:length(dep)), t = length(group))
    treat_dep <- data.frame(Treat = Treat, deps = deps ,steps = steps)
    df_result <- treat_dep[,1:2]

    # df_result[, 3:7] <- t(mapply(1:nrow(treat_dep), FUN = function(x) {
    #   boxplot.stats(as.numeric(df[treat_dep[x, 1], (10 * treat_dep[x, 3] - 9):(10 * treat_dep[x, 3])]))$stats
    # }))
  }
  
  # 获取绘图数据函数
  boxplot_data <- function(x) {
    df[treat_dep[x, 1], (10 * treat_dep[x, 3] - 9):(10 * treat_dep[x, 3])] %>%
      as.numeric() %>%
      boxplot.stats() %$% 
      .$stats
  }
  
  df_result[, 3:7] <- sapply(1:nrow(treat_dep), boxplot_data) %>%
    t() %>%
    round(.,digits = 4)
  colnames(df_result) <- c("treat", "depth", "min", "lower", "mid", "upper", "max")
  return(list(df2 = df_result))
}
