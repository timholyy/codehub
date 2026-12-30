#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6_new/bin/Rscrip
# /PERSONALBIO/Work/Mb/M06/.conda/envs/meta_R/bin/Rscript
#suppressPackageStartupMessages(library(mixOmics))
#suppressPackageStartupMessages(library(plyr))
#suppressPackageStartupMessages(library(dplyr))
#suppressPackageStartupMessages(library(data.table))
suppressWarnings(suppressMessages(library(mixOmics)))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(data.table)))

## 是否去除注释
filter_taxa <- function(mat) {
  mat[, 1] <- gsub(".*;._", "", mat[, 1])
  mat[, 1] <- gsub(".*;", "", mat[, 1])
  mat <- aggregate(mat, by = list(taxonomy = mat[, 1]), FUN = function(df) df[1])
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
  map_d <- read.table(map_file, header = T, sep = "\t", row.names = 1, quote = "", colClasses = 'character')
  input <- paste0("/taxa_table_", level, "_", abundance, ".tsv")
  input <- path_join(indir, input)
  df <- fread(file = input, select = c("taxonomy", map_d[,1] %>% as.character()), sep = "\t", stringsAsFactors = F, header = TRUE, check.names = F, quote = "")
  df <- df %>% as.data.frame()
  mat <- filter_taxa(df)
  # }

  if (delUnanno) {
    pattern_del <- "Unclassified"
    mat <- mat[which(!grepl(pattern_del, mat[, 1])), ]
  }
  X <- t(mat)
  X <- X[rownames(map_d), , drop = F]
  Y <- map_d$Treat1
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
      segments <- 101
      type <- "t"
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
