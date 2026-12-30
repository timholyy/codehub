#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6_new/bin/Rscrip
#suppressPackageStartupMessages(library(mixOmics))
#suppressPackageStartupMessages(library(plyr))
suppressWarnings(suppressMessages(library(mixOmics)))
suppressWarnings(suppressMessages(library(plyr)))
suppressMessages(library(data.table))

## 是否去除注释
filter_taxa <- function(mat) {
  mat[, 1] <- gsub(".*;.__", "", mat[, 1])
  mat <- aggregate(mat, by = list(Taxon = mat[, 1]), FUN = function(df) df[1])
  rownames(mat) <- mat[, 1]
  mat <- mat[, 3:ncol(mat)]
  return(mat)
}

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = ""))
}


PPM_fun <- function(df, y = NULL) {
  apply(df, 2, function(x) {
    x * 1000000 / sum(x)
  })
}

main <- function(conf) {
  if (conf != "") {
    # Main begin
    source(conf)
  } else {
    mapdir <- indir
  }

  map_file <- paste0(mapdir, "/", map)
  #map_d <- read.table(map_file, header = F, skip = 1, row.names = 1, quote = "", colClasses = 'character')
  map_d <- fread(map_file, header = F, skip = 1, quote = "", colClasses = 'character', data.table = F)
  rownames(map_d) <- map_d[,1]
  map_d <- map_d[,-1]


  
  input <- paste0("/", database, "_", level, "_", abundance, ".tsv")
  input <- path_join(indir, input)

  #df <- read.table(input, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", row.names = 1)
  df <- fread(input, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", data.table = F)
  rownames(df) <- df[,1]
  df <- df[,-1]
  
  df <- df[, which(colnames(df) %in% map_d[, 1])]

  desc <- rownames(df)
  # }
  # map_file = paste0(indir,"/", map)
  X <- t(df)
  X <- X[rownames(map_d), , drop = F]
  Y <- map_d$V3
  z <- plsda(X, Y, ncomp = 3)

  plot.data <- data.frame(z$variates$X, Group = Y)
  colnames(plot.data) <- c("PC1", "PC2", "PC3", "Group")
  plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2), mean(df$PC3)))

  plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC2), c(1, 2)])
  plot.hulls2 <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC3), c(1, 3)])
  plot.hulls3 <- ddply(plot.data, "Group", function(df) df[chull(df$PC2, df$PC3), c(2, 3)])

  plot.ellipse <- data.frame(x = 1)
  plot.ellipse2 <- data.frame(x = 1)
  plot.ellipse3 <- data.frame(x = 1)

  # plot.rotation <- data.frame(z$loadings$X)
  # colnames(plot.rotation) <- c("seg1","seg2","seg3")
  plot.var_explained <- data.frame(name = c("PC1", "PC2", "PC3"), data = z$explained_variance$X * 100, row.names = NULL)

  tryCatch(
    {
      type <- "t"
      segments <- 101
      plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
      plot.ellipse2 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 3), type, c_level, segments))
      plot.ellipse3 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2, 3), type, c_level, segments))
    },
    error = function(e) {
    }
  )

  return(list(
    centroids = plot.centroids,
    data = plot.data,
    ellipse_1_2 = plot.ellipse,
    ellipse_1_3 = plot.ellipse2,
    ellipse_2_3 = plot.ellipse3,
    hulls_1_2 = plot.hulls,
    hulls_1_3 = plot.hulls2,
    hulls_2_3 = plot.hulls3,
    var = plot.var_explained
  ))
}
