#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6/bin/Rscript
set.seed(666)
#suppressPackageStartupMessages(library(ggplot2))
#suppressPackageStartupMessages(library(ape))
#suppressPackageStartupMessages(library(plyr))
#suppressPackageStartupMessages(library(vegan))
#suppressPackageStartupMessages(library(tidyfst))
#suppressPackageStartupMessages(library(dplyr))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(ape)))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(dplyr)))

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  type <- "t"
  segments <- 101
  prefix <- "pcoa"
  map_d <- read.table(path_join(mapdir, map) , check.names = F, sep = "\t", colClasses = 'character', skip = 1)
  input <- paste(database, "_", level, "_", abundance, ".tsv", sep = "")
  df <- fread(path_join(indir, input), check.names = F, sep = "\t", stringsAsFactors = F,data.table=F)
  df <- select(df,map_d[,1])
  list2 <- list()
  for (i in unique(map_d[, 3])) {
    cell_g <- t(map_d[which(map_d[, 3] %in% i), ][, 2])
    list1 <- sum(df[, which(colnames(df) %in% cell_g[1, ])])
    list2 <- c(list2, list1)
  }
  if (0 %in% list2) {
    return(list(messages = "各分组的丰度数据存在总和为0的情况,做不了该分析"))
    # write.table(a, file = paste0(outdir, "/funcGroupDiff_data.tsv"), sep = "\t", col.names = F, row.names = F, quote = F)
    # json_df <- toJSON(a,pretty=TRUE)
    # cat(json_df,file=paste0(outdir,"/funcGroupDiff_data.json"))
  } else {
    if (database %in% c("KEGG", "MetaCyc") && level %in% c("L1", "L2", "L3","Pathway")) {
      otu_df <- t(df)
    } else {
      otu_df <- (rrarefy(t(df), floor((min(colSums(df))) * 0.95)))
    }
    if (method == "bray_curtis") {
      dist <- vegdist(otu_df, method = "bray")
    } else {
      dist <- vegdist(otu_df, method = "jaccard")
    }
    # sub dist
    dist <- as.matrix(dist)
    sub_dist <<- dist[as.vector(map_d$V1), as.vector(map_d$V1)]

    # change sampleid
    rownames(sub_dist) <- map_d$V2
    colnames(sub_dist) <- map_d$V2

    pcoa <- pcoa(sub_dist, correction = "lingoes", rn = rownames(sub_dist))

    Group <- map_d$V3
    Group <- factor(as.character(map_d$V3), levels = unique(map_d$V3))
    # 判断是否因负的特征值而矫正矩阵
    if (pcoa$correction[2] == 1) {
      name_eig <- "Relative_eig"
      axis.1 <- pcoa$vectors[, 1]
      axis.2 <- pcoa$vectors[, 2]
      if (ncol(pcoa$vectors) >= 3) {
        axis.3 <- pcoa$vectors[, 3]
      }
    } else if (pcoa$correction[2] == 2) {
      name_eig <- "Rel_corr_eig"
      axis.1 <- pcoa$vectors.cor[, 1]
      axis.2 <- pcoa$vectors.cor[, 2]
      if (ncol(pcoa$vectors) >= 3) {
        axis.3 <- pcoa$vectors.cor[, 3]
      }
    }
    if (ncol(pcoa$vectors) >= 3) {
      plot.data <- data.frame(Axis.1 = axis.1, Axis.2 = axis.2, Axis.3 = axis.3, Group = Group)
      plot.var_explained <- round(100 * pcoa$values[1:3, name_eig] / sum(pcoa$values[, name_eig]), digits = 1)
      plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2), mean(df$Axis.3)))
      plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), c(1, 2)])
      plot.hulls2 <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.3), c(1, 3)])
      plot.hulls3 <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.2, df$Axis.3), c(2, 3)])
      plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
      plot.ellipse2 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 3), type, c_level, segments))
      plot.ellipse3 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2, 3), type, c_level, segments))
    } else {
      plot.data <- data.frame(Axis.1 = axis.1, Axis.2 = axis.2, Group = Group)
      plot.var_explained <- round(100 * pcoa$values[1:2, name_eig] / sum(pcoa$values[, name_eig]), digits = 1)
      plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2)))
      plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), c(1, 2)])
      plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
    }
    # write.table(plot.data, file=path_join(outdir, paste(prefix, "_data.xls",sep="")), sep="\t", col.names=F, quote=F)
    # write.table(plot.var_explained, file=path_join(outdir, paste(prefix, "_var.xls",sep="")), sep="\t", col.names=F, quote=F)
    # write.table(plot.hulls, file=path_join(outdir, paste(prefix, "_hulls.xls",sep="")), sep="\t", col.names=F, quote=F)
    # write.table(plot.eclipse, file=path_join(outdir, paste(prefix, "_ellipse.xls",sep="")), sep="\t", col.names=F, quote=F)
    # write.table(plot.centroids, file=path_join(outdir, paste(prefix, "_centroids.xls",sep="")), sep="\t", col.names=F, quote=F)
    if (ncol(pcoa$vectors) >= 3) {
      return(list(
        centroids = plot.centroids,
        data = plot.data,
        ellipse = plot.ellipse,
        ellipse2 = plot.ellipse2,
        ellipse3 = plot.ellipse3,
        hulls = plot.hulls,
        hulls2 = plot.hulls2,
        hulls3 = plot.hulls3,
        var = data.frame(name = c("PC1", "PC2", "PC3"), data = plot.var_explained, row.names = NULL)
      ))
    } else {
      return(list(
        centroids = plot.centroids,
        data = plot.data,
        ellipse = plot.ellipse,
        hulls = plot.hulls,
        var = data.frame(name = c("PC1", "PC2"), data = plot.var_explained, row.names = NULL)
      ))
    }
  }
}
