#!/usr/bin/env Rscript

set.seed(666)
#suppressPackageStartupMessages(library(ggplot2))
#suppressPackageStartupMessages(library(vegan))
#suppressPackageStartupMessages(library(plyr))
#suppressPackageStartupMessages(library(dplyr))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(data.table)))

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}
prefix <- "nmds"
type <- "t"
segments <- 101
nmds_parse <- function(dist, map_d, k) {
  nmds <- monoMDS(dist, k = k)
  stress <- signif(nmds$stress, 3)

  Group <- map_d$V3
  Group <- factor(as.character(map_d$V3), levels = unique(map_d$V3))

  if (k == 2) {
    NMDS <- data.frame(Axis.1 = nmds$points[, 1], Axis.2 = nmds$points[, 2], Group = Group)
    plot.centroids <- ddply(NMDS, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2)))
    plot.hulls <- ddply(NMDS, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), ])
    #print(NMDS)
    plot.ellipse <- ddply(NMDS, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))

    #plot.ellipse <- list()
    return(list(
      centroids = plot.centroids,
      data = NMDS,
      ellipse = plot.ellipse,
      hulls = plot.hulls,
      stress = data.frame(data = stress, row.names = NULL)
    ))
  } else {
    NMDS <- data.frame(Axis.1 = nmds$points[, 1], Axis.2 = nmds$points[, 2], Axis.3 = nmds$points[, 3], Group = Group)
    plot.centroids <- ddply(NMDS, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2), mean(df$Axis.3)))
    plot.hulls <- ddply(NMDS, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), c(1, 2)])
    plot.hulls2 <- ddply(NMDS, "Group", function(df) df[chull(df$Axis.1, df$Axis.3), c(1, 3)])
    plot.hulls3 <- ddply(NMDS, "Group", function(df) df[chull(df$Axis.2, df$Axis.3), c(2, 3)])
    plot.ellipse <- ddply(NMDS, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
    plot.ellipse2 <- ddply(NMDS, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 3), type, c_level, segments))
    plot.ellipse3 <- ddply(NMDS, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2, 3), type, c_level, segments))

    return(list(
      centroids = plot.centroids,
      data = NMDS,
      ellipse = plot.ellipse,
      ellipse2 = plot.ellipse2,
      ellipse3 = plot.ellipse3,
      hulls = plot.hulls,
      hulls2 = plot.hulls2,
      hulls3 = plot.hulls3,
      stress = data.frame(data = stress, row.names = NULL)
    ))
  }
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  input <- "taxa_table_species_RC.tsv"
  #df <- read.table(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, quote = "", row.names = NULL)
  df <- fread(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  map_d <- read.table(path_join(mapdir, map), sep = "\t", skip = 1, , check.names = F, colClasses = 'character')
  df <- select(df,map_d[,1]) 
  #df$taxonomy <- NULL
  #df <- df[, -1]
  p <- factor(map_d[,3])
  group_samples <- aggregate(map_d[,3], by = list(type = map_d[,3]), length)
  if(length(unique(p)) < 2){
   return(list(messages = "组别小于2做不了该分析")) 
  } else {
   if(length(map_d[,1]) < 5){
   return(list(messages = "总样本数小于5做不了该分析"))
  } else {
   otu_df <- as.data.frame(rrarefy(t(df), floor((min(colSums(df))) * 0.95)))
   if (method == "bray_curtis") {
     dist <- vegdist(otu_df, method = "bray") %>% as.matrix()
   } else {
     dist <- vegdist(otu_df, method = "jaccard") %>% as.matrix()
   }

   # input <- switch(method, bray_curtis = bray_curtis, jaccard = jaccard, unweighted_unifrac = unweighted_unifrac, weighted_unifrac = weighted_unifrac)
   # dist <- read.table(path_join(indir, input),check.names=F)
   # map_d <- read.table(path_join(mapdir, map), sep = "\t", skip = 1, , check.names = F, colClasses = 'character')

   # sub dist
   sub_dist <<- dist[as.vector(map_d$V1), as.vector(map_d$V1)]

  # change sampleid
  rownames(sub_dist) <- map_d$V2
  colnames(sub_dist) <- map_d$V2

  #print(sub_dist)
  #print(map_d)
  #print(nmds_parse(sub_dist, map_d, k))
  return(nmds_parse(sub_dist, map_d, k))

  # write.table(NMDS, file=path_join(outdir, paste(prefix, "_data.xls",sep="")), sep="\t", col.names=F, quote=F)
  # write.table(stress, file=path_join(outdir, paste(prefix, "_stress.xls", sep="")), sep="\t", col.names=F, quote=F)

  # write.table(plot.eclipse, file=path_join(outdir, paste(prefix, "_ellipse.xls",sep="")), sep="\t", col.names=F, quote=F)
  # write.table(plot.centroids, file=path_join(outdir, paste(prefix, "_centroids.xls",sep="")), sep="\t", col.names=F, quote=F)
  }
 }
}
