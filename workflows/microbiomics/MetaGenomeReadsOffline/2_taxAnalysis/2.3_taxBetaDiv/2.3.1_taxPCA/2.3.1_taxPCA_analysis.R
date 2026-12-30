#!/usr/bin/env Rscript

#suppressPackageStartupMessages(library(plyr))
#suppressPackageStartupMessages(library(ggplot2))
#suppressPackageStartupMessages(library(vegan))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(data.table)))

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}

main <- function(conf) {
  if (conf != "") {
    # Main begin
    source(conf)
  } else {
    mapdir <- indir
  }
  type <- "t"
  segments <- 101
  input <- paste("taxa_table_", level, "_", abundance, ".tsv", sep = "")
  input <- path_join(indir, input)
  map_file <- path_join(mapdir, map)

  map_d <- read.table(map_file, header = F, skip = 1, colClasses = "character")
  #df <- read.table(input, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", row.names = NULL)
  df <- fread(input, check.names = F, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  df <- df[, which(colnames(df) %in% map_d[, 1])]
  if (nrow(df) < 2) {
    return(list(messages = "数据行小于2做不了该分析"))
  } else {
    if (abundance != "RC") {
        df <- df
      } else {
        df <- as.data.frame(t(rrarefy(t(df), floor((min(colSums(df))) * 0.95))))
      }
    # mat row > 0
    df <- df[which(rowSums(df) > 0), ]

    # 去掉非法物种，使用Others整合
    Others <- t(data.frame(1 - colSums(df)))
    df <- rbind(df, Others)
    rownames(df)[nrow(df)] <- "Others"

    # global sub data
    sub_df <<- df
    if (nrow(df) < 4) {
      return(list(messages = "物种太少做不了该分析"))
    }
    pca <- prcomp(t(df), scale = F)

    Group <- map_d$V3
    Group <- factor(as.character(map_d$V3), levels = unique(map_d$V3))
    if (ncol(pca$x) >= 3) {
      plot.data <- data.frame(pca$x[, c("PC1", "PC2", "PC3")], Group = Group)
      contribution <- sort(rowSums(abs(pca$rotation[, 1:2] * summary(pca)$importance[2, 1:2])), decreasing = TRUE)
      contributors <- names(contribution)[which(names(contribution) != "Others")]
      plot.rotation <- data.frame("seg1" = pca$rotation[contributors, 1], "seg2" = pca$rotation[contributors, 2], seg3 = pca$rotation[contributors, 3])

      plot.var_explained <- round(100 * summary(pca)$importance["Proportion of Variance", 1:3], digits = 1)
      plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2), mean(df$PC3)))
      plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC2), c(1, 2)])
      plot.hulls2 <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC3), c(1, 3)])
      plot.hulls3 <- ddply(plot.data, "Group", function(df) df[chull(df$PC2, df$PC3), c(2, 3)])
      plot.ellipse <- data.frame(x = 1)
      plot.ellipse2 <- data.frame(x = 1)
      plot.ellipse3 <- data.frame(x = 1)
      tryCatch(
        {
          plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
          plot.ellipse2 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 3), type, c_level, segments))
          plot.ellipse3 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2, 3), type, c_level, segments))
        },
        error = function(e) {
        }
      )
    } else {
      plot.data <- data.frame(pca$x[, c("PC1", "PC2")], Group = Group)
      contribution <- sort(rowSums(abs(pca$rotation[, 1:2] * summary(pca)$importance[2, 1:2])), decreasing = TRUE)
      contributors <- names(contribution)[which(names(contribution) != "Others")]
      plot.rotation <- data.frame("seg1" = pca$rotation[contributors, 1], "seg2" = pca$rotation[contributors, 2])

      plot.var_explained <- round(100 * summary(pca)$importance["Proportion of Variance", 1:2], digits = 1)
      plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2)))
      plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), c(1, 2)])
      plot.ellipse <- data.frame(x = 1)
      tryCatch(
        {
          plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
        },
        error = function(e) {
        }
      )
    }
    if (ncol(pca$x) >= 3) {
      return(list(
        centroids = plot.centroids,
        data = plot.data,
        ellipse = plot.ellipse,
        ellipse2 = plot.ellipse2,
        ellipse3 = plot.ellipse3,
        hulls = plot.hulls,
        hulls2 = plot.hulls2,
        hulls3 = plot.hulls3,
        taxa_score = as.data.frame(plot.rotation),
        var = data.frame(name = names(plot.var_explained), data = plot.var_explained, row.names = NULL)
      ))
    } else {
      return(list(
        centroids = plot.centroids,
        data = plot.data,
        ellipse = plot.ellipse,
        hulls = plot.hulls,
        taxa_score = as.data.frame(plot.rotation),
        var = data.frame(name = c("PC1", "PC2"), data = plot.var_explained, row.names = NULL)
      ))
    }
  }
}
