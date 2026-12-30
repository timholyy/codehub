#!/usr/bin/env Rscript
set.seed(666)
#suppressPackageStartupMessages(library(ggplot2))
#suppressPackageStartupMessages(library(plyr))
#suppressPackageStartupMessages(library(vegan))
#suppressPackageStartupMessages(library(tidyfst))
#suppressPackageStartupMessages(library(dplyr))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(dplyr)))

filter_taxa <- function(mat) {
  # replace [a-z]__
  mat[, 1] <- gsub(".*;.__", "", mat[, 1])
  pattern_del <- "^unclassified|^uncultured|^unidentified|^uncultivated|Other|^Incertae|^Unknow|^[Uu]nassigned"
  # filter taxa
  mat <- mat[which(!grepl(pattern_del, mat[, 1])), ]
  # unique sp
  mat <- aggregate(mat, by = list(Taxon = mat[, 1]), FUN = function(df) df[1])
  rownames(mat) <- mat[, 1]
  mat <- mat[, 3:ncol(mat)]
  return(mat)
}

process_mat <- function(mat, map) {
  mat <- filter_taxa(mat)
  mat <- mat[, as.vector(map$V1)]
  return(mat)
}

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
  input <- paste(indir, "/", database, "_", level, "_", abundance, ".tsv", sep = "")
  map_file <- path_join(mapdir, map)

  map_d <- fread(map_file, header = T, colClasses = "character",data.table=F)
  df <- fread(input, check.names = F, sep = "\t",stringsAsFactors = F,data.table=F)
  df <- select(df,map_d[,1])  

  if (nrow(df) < 2) {
    return(list(messages = "数据行小于2做不了该分析"))
  } else {
    if (abundance == "RC") {
      if (database %in% c("KEGG", "MetaCyc") && level %in% c("L1", "L2", "L3" ,"Pathway")) {
        df <- df
      } else {
        df <- as.data.frame(t(rrarefy(t(df), floor((min(colSums(df))) * 0.95))))
      }
    }
    # Process mat
    # df = process_mat(df, map_d)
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
    } else {
      if (abundance == "RPKM") {
        pca <- prcomp(t(df), scale = T)
      } else {
        pca <- prcomp(t(df), scale = F)
      }
      Group <- map_d[, 3]
      Group <- factor(as.character(map_d[, 3]), levels = unique(map_d[, 3]))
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
        #    plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1,2), type, c_level, segments))
        #    plot.ellipse2 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1,3), type, c_level, segments))
        #    plot.ellipse3 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2,3), type, c_level, segments))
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
        #    plot.rotation <- pca$rotation[,c(1,2,3)]
      } else {
        plot.data <- data.frame(pca$x[, c("PC1", "PC2")], Group = Group)
        contribution <- sort(rowSums(abs(pca$rotation[, 1:2] * summary(pca)$importance[2, 1:2])), decreasing = TRUE)
        contributors <- names(contribution)[which(names(contribution) != "Others")]
        plot.rotation <- data.frame("seg1" = pca$rotation[contributors, 1], "seg2" = pca$rotation[contributors, 2])

        plot.var_explained <- round(100 * summary(pca)$importance["Proportion of Variance", 1:2], digits = 1)
        plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2)))
        plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), c(1, 2)])
        # plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1,2), type, c_level, segments))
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

      # write.table(pca$rotation[,c(1,2)],file=paste(prefix, "_taxa_score.xls", sep=""), sep='\t', row.names=T, col.names=F, quote=F)

      # write.table(plot.data, file=paste(prefix, "_data.xls",sep=""), sep="\t", col.names=F, quote=F)
      # write.table(plot.var_explained, file=paste(prefix, "_var.xls",sep=""), sep="\t", col.names=F, quote=F)

      # write.table(plot.eclipse, file=paste(prefix, "_ellipse.xls",sep=""), sep="\t", col.names=F, quote=F)
      # write.table(plot.centroids, file=paste(prefix, "_centroids.xls",sep=""), sep="\t", col.names=F, quote=F)
    }
  }
}
