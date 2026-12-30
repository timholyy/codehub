#!/usr/bin/env Rcript 
#library(base64enc)
#library(stringr)
suppressWarnings(suppressMessages(library(base64enc)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(ggplot2)))

########################
messages <- ""

## default parameters
rdata <- NULL

# table_name <- "lines.tsv"
# rdata_name <- "SparCC_global.RData"

sample_size <- 1000
sample_retained_prop <- 0.2

use_cores <- 4
pseudocount <- 10^-9
max_nblocks <- 100

nr_breaks <- 100
nr_thresholds <- 121
########################

load_map_from_string <- function(map_str) {
  meta <- read.table(map_str,
    sep = "\t", header = T, stringsAsFactors = F,
    colClasses = "character", row.names = 1
  )
  return(meta)
}

load_otu_from_string <- function(otu_str) {
  otu <- read.table(otu_str,
    sep = "\t", stringsAsFactors = F,
    header = TRUE, comment.char = "@", check.names = F, quote = "", row.names = 1
  )
  return(otu)
}

remove_rare <- function(table, cutoff) {
  row2keep <- apply(table, 1, function(x) sum(!!x) >= cutoff)
  table[row2keep, , drop = F]
}

filter_otu_table <- function(otu_table, meta_data, otu_size, otu_freq, sample_size, sample_retained_prop) {
  library("Matrix", quietly = T)

  idx <- colnames(otu_table) %in% rownames(meta_data)

  # Minimum OTU occur
  otu_table_rare_removed <- remove_rare(table = otu_table[, idx, drop = F], cutoff = max(5, ifelse(is.null(otu_freq), min(20, length(idx) / 5), otu_freq)))
  otu_mat <- Matrix(as.matrix(otu_table_rare_removed), sparse = T)

  # Minimum relative number of retained sequences & minimum sample size
  retained <- colSums(otu_mat) / colSums(otu_table[, idx, drop = F])
  samples <- colnames(otu_mat)[colSums(otu_mat) > sample_size & retained > sample_retained_prop]
  otu_mat <- otu_mat[, samples, drop = F]

  removed_samples <- rownames(meta_data)[!(rownames(meta_data) %in% samples)]
  # if (length(removed_samples) > 0)
  #    messages <<- paste0(
  #        messages, "分组方案中的样本", paste0(removed_samples, collapse = "、"),
  #        "与其余样本之间的共有ASV或OTU过少（总丰度少于1000或原始丰度的20%），程序判断该样本与其余样本的关联性较少，不参与网络分析。"
  #    )

  # Minimum OTU size
  otu_size=min(otu_size,nrow(otu_mat))
  otu_size=sort(rowSums(otu_mat),decreasing = T)[otu_size]
  otus <- rownames(otu_mat)[rowSums(otu_mat) >= otu_size]
  # Prune data accordingly
  if (nrow(otu_mat) > 0) {
    otu_mat <- otu_mat[otus, samples, drop = F]
  }
  otu_mat_rel <- t(t(otu_mat) / colSums(otu_table[, idx, drop = F])[samples])

  return(list(abs = otu_mat, rel = otu_mat_rel))
}

# 优化前
# spearman <- function(otu_mat_list) {
#  occor <- psych::corr.test(t(as.matrix(otu_mat_list$abs)),
#    use = "pairwise",
#    method = "spearman", # 可选pearson
#    adjust = "fdr",
#    alpha = 0.05
#  )

#  r.cutoff <- 0.0
#  p.cutoff <- 0.01

#  r_matrix <- occor$r
#  p_matrix <- occor$p

#   # 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
#  r_matrix[p_matrix > p.cutoff | abs(r_matrix) < r.cutoff] <- 0
#  global.sparcc <- r_matrix
#   print(str(global.sparcc))
#  return(global.sparcc)
# }

#pearson <- function(otu_mat_list) {
#  occor <- psych::corr.test(t(as.matrix(otu_mat_list$abs)),
#    use = "pairwise",
#    method = "pearson", # 可选pearson
#    adjust = "fdr",
#    alpha = 0.05
#  )
#
#  r.cutoff <- 0.0
#  p.cutoff <- 0.01
#
#  r_matrix <- occor$r
#  p_matrix <- occor$p
#
#  ## 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
#  r_matrix[p_matrix > p.cutoff | abs(r_matrix) < r.cutoff] <- 0
#  global.sparcc <- r_matrix
#  return(global.sparcc)
#}

pearson <- function(otu_table,use.cores=4) {
  library(foreach)
  library(doParallel)
  library(abind)
   
  #otu_table2 <- apply(otu_table,2,rank)
  r <- function(rx,ry){
    n <- length(rx)
    lxy <- sum((rx-mean(rx))*(ry-mean(ry)))
    lxx <- sum((rx-mean(rx))^2)
    lyy <- sum((ry-mean(ry))^2)
    r <- lxy/sqrt(lxx*lyy)
    t <- (r * sqrt(n - 2))/sqrt(1 - r^2)
    p <- -2 * expm1(pt(abs(t), (n - 2), log.p = TRUE))
    return(c(r,p))
  }
  arraybind <- function(...){
    abind(...,along = 3,force.array=TRUE)
  }
  nc <- ncol(otu_table)
  registerDoParallel(cores = use.cores)
  corr <- foreach (i = 1:nc,.combine = "arraybind") %dopar%{
    corr1 <- matrix(rep(0,2*nc),nrow = 2,ncol=nc)
    for(j in 1:nc) {
      if(j > i) corr1[,j] <- r(otu_table[,i],otu_table[,j])
    }
    corr <- corr1
  }
  rr <- corr[1,,]
  rr <- rr+t(rr)
  diag(rr) <- 1
  pp <- corr[2,,]
  lp <- lower.tri(pp)
  pa <- pp[lp]
  pa <- p.adjust(pa, "fdr")
  pp[lower.tri(pp, diag = FALSE)] <- pa
  pp <- pp+t(pp)
  rownames(pp) <- colnames(otu_table)
  colnames(pp) <- colnames(otu_table)
  rownames(rr) <- colnames(otu_table)
  colnames(rr) <- colnames(otu_table)

  r_matrix <- rr
  p_matrix <- pp

  #r.cutoff <- 0.0
  #p.cutoff <- 0.01

  ## 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
  #r_matrix[p_matrix > p.cutoff | abs(r_matrix) < r.cutoff] <- 0
  global.sparcc <- r_matrix
  return(list(global.sparcc,p_matrix))

}

# 优化后
spearman <- function(otu_table,use.cores=4){
  library(foreach)
  library(doParallel)
  library(abind)
  #otu_table < otu_table$abs 
  otu_table2 <- apply(otu_table,2,rank)
  r <- function(rx,ry){
    n <- length(rx)
    lxy <- sum((rx-mean(rx))*(ry-mean(ry)))
    lxx <- sum((rx-mean(rx))^2)
    lyy <- sum((ry-mean(ry))^2)
    r <- lxy/sqrt(lxx*lyy)
    t <- (r * sqrt(n - 2))/sqrt(1 - r^2)
    p <- -2 * expm1(pt(abs(t), (n - 2), log.p = TRUE))
    return(c(r,p))
  }
  arraybind <- function(...){
    abind(...,along = 3,force.array=TRUE)
  }
  nc <- ncol(otu_table)
  #nc <- length(otu_table@x)
  registerDoParallel(cores = use.cores)
  corr <- foreach (i = 1:nc,.combine = "arraybind") %dopar%{
    corr1 <- matrix(rep(0,2*nc),nrow = 2,ncol=nc)
    for(j in 1:nc) {
      if(j > i) corr1[,j] <- r(otu_table2[,i],otu_table2[,j])
    }
    corr <- corr1
  }
  rr <- corr[1,,]
  rr <- rr+t(rr)
  diag(rr) <- 1
  pp <- corr[2,,]
  lp <- lower.tri(pp)
  pa <- pp[lp]
  pa <- p.adjust(pa, "fdr")
  pp[lower.tri(pp, diag = FALSE)] <- pa
  pp <- pp+t(pp)
  rownames(pp) <- colnames(otu_table)
  colnames(pp) <- colnames(otu_table)
  rownames(rr) <- colnames(otu_table)
  colnames(rr) <- colnames(otu_table)

  r_matrix <- rr
  p_matrix <- pp

  #r.cutoff <- 0.0
  #p.cutoff <- 0.01

  ## 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
  #r_matrix[p_matrix > p.cutoff | abs(r_matrix) < r.cutoff] <- 0
  global.sparcc <- r_matrix
  return(list(global.sparcc,p_matrix))

#  return(list(r = rr,p = pp))
}


sparcc <- function(otu.table, pseudocount = 10^-9, max.nblocks = 100, use.cores = 4) {
  library("doMC", quietly = T)
  library("doParallel", quietly = T)
  library("bigmemory", quietly = T)
  library("biganalytics", quietly = T)

  # Register cluster
  registerDoMC(cores = use.cores)

  ########################
  # => their correlations to all other OTUs will be (manually) set to 0 later on
  # Add pseudocount to all observed counts (to avoid issues with zeroes in log-space)
  #cat(paste("SparCC preallocation steps =>", Sys.time()), sep = "\n")
  o.t <- otu.table + pseudocount
  otus <- rownames(o.t)
  n.otu <- length(otus)
  nblocks <- min(max.nblocks, floor(n.otu / 3))
  ########################

  ########################
  # Preallocate blocks for parallel processing & Aitchinson's T matrix
  # => based on https://gist.github.com/bobthecat/5024079
  size.split <- floor(n.otu / nblocks)
  if (size.split < 1) {
    size.split <- 1
  }
  my.split <- list()
  length(my.split) <- nblocks
  my.split[1:(nblocks - 1)] <- split(1:(size.split * (nblocks - 1)), rep(1:(nblocks - 1), each = size.split))
  my.split[[nblocks]] <- (size.split * (nblocks - 1)):n.otu
  dat.split <- mclapply(my.split, function(g) {
    o.t[g, ]
  }, mc.cores = use.cores)
  # Get combinations of splits
  my.combs <- expand.grid(1:length(my.split), 1:length(my.split))
  my.combs <- t(apply(my.combs, 1, sort))
  my.combs <- unique(my.combs)
  # Preallocate Aitchinson's T matrix as big.matrix ("shared" in memory, so accessible from w/in foreach loop)
  mat.T <- big.matrix(nrow = n.otu, ncol = n.otu, dimnames = list(otus, otus), shared = T)
  mat.T.desc <- describe(mat.T)
  #cat(paste("Done with preallocations =>", Sys.time()), sep = "\n")
  ########################

  ########################
  # Compute Aitchinson's T matrix
  # => iterate through each block combination, calculate matrix
  # between blocks and store them in the preallocated matrix on both
  # symmetric sides of the diagonal
  #cat(paste("Starting parallel T matrix calculation =>", Sys.time()), sep = "\n")
  results <- foreach(i = 1:nrow(my.combs)) %dopar% {
    # Get current combination
    curr.comb <- my.combs[i, ]
    # Get current data
    g.1 <- my.split[[curr.comb[1]]]
    g.2 <- my.split[[curr.comb[2]]]
    dat.1 <- dat.split[[curr.comb[1]]]
    dat.2 <- dat.split[[curr.comb[2]]]
    # Get current part of Aitchinson's matrix
    curr.T <- apply(dat.1, 1, function(x) {
      apply(dat.2, 1, function(y) {
        var(log(x / y))
      })
    })
    # Store
    curr.mat.T <- attach.big.matrix(mat.T.desc)
    curr.mat.T[g.2, g.1] <- curr.T
    curr.mat.T[g.1, g.2] <- t(curr.T)
    # Return
    TRUE
  }
  #cat(paste("Done with parallel T matrix calculation =>", Sys.time()), sep = "\n")
  ########################

  ########################
  # Compute component variations ("t_i")
  #cat(paste("Computing component variations =>", Sys.time()), sep = "\n")
  var.t <- colsum(mat.T)
  #cat(paste("Done with component variation calculations =>", Sys.time()), sep = "\n")
  # Estimate component variances ("omega_i") from t_i by solving a linear equation system
  #cat(paste("Estimating component variances from linear equation system =>", Sys.time()), sep = "\n")
  # mat.a <- diag(rep(n.otu-2,n.otu))+1;
  mat.a <- matrix(data = 1, nrow = n.otu, ncol = n.otu)
  diag(mat.a) <- n.otu - 1
  omega <- sqrt(solve(a = mat.a, b = var.t))
  #cat(paste("Done with component variation estimation =>", Sys.time()), sep = "\n")
  # Estimate pairwise correlations based on these values
  #cat(paste("Estimating correlations =>", Sys.time()), sep = "\n")
  global.sparcc <- matrix()
  global.sparcc <- foreach(i = 1:n.otu, .combine = rbind, .multicombine = T) %do% {
    (omega[i]^2 + omega^2 - mat.T[i, ]) / (2 * omega[i] * omega)
  }
  rownames(global.sparcc) <- colnames(global.sparcc) <- otus
  #cat(paste("Done with correlation estimation; returning data matrix =>", Sys.time()), sep = "\n")
  ########################

  return(global.sparcc)
}

# modified by RMThreshold::rm.get.threshold
rmt.get.threshold <- function(rand.mat, nr.thresholds = 51, unfold.method = "gaussian",
                              bandwidth = "nrd0", nr.fit.points = 51, dist.method = "LL",
                              nr.breaks = 60, discard.outliers = TRUE, discard.zeros = TRUE,
                              min.mat.dim = 40, max.ev.spacing = 3, interval = NULL, interactive = FALSE,
                              smooth.par = 0.5, plot.comp = FALSE, save.fit = FALSE, plot.spacing = FALSE,
                              wait.seconds = 0) {
  library("RMThreshold", quietly = T)

  if (!is.matrix(rand.mat)) {
    stop("\n\n rm.get.threshold: 'rand.mat' must be a matrix.\n\n")
  }
  if (nrow(rand.mat) != ncol(rand.mat)) {
    stop("\n\n rm.get.threshold: 'rand.mat' must be a quadratic matrix.\n\n")
  }
  if (!isSymmetric(rand.mat)) {
    stop("\n\n rm.get.threshold: 'rand.mat' must be a symmetric matrix.\n\n")
  }
  if (max.ev.spacing <= sqrt(2 / pi)) {
    stop("\n\n rm.get.threshold: 'max.ev.spacing' should not be lower than the abscissa of the peak of the Wigner-Dyson distribution (which is approximately 0.8).\n\n")
  }
  if (max.ev.spacing > 5) {
    cat("\n   WARNING: parameter 'max.ev.spacing' is quite big. Might provoke errors.\n\n")
  }
  if (nrow(rand.mat) < 100) {
    cat("\n   WARNING: matrix 'rand.mat' seems to be quite small for this approach but let's give it a try ...\n\n")
  }
  if (!unfold.method %in% c("gaussian", "spline")) {
    stop("\n\n  rm.get.threshold: parameter 'unfold.method' must be 'gaussian' or 'spline'.\n\n")
  }
  if (!dist.method %in% c("LL", "KLD")) {
    stop("\n\n  rm.get.threshold: parameter 'dist' must be 'LL' (log likelihood) or 'KLD' (Kullback-Leibler).\n\n")
  }
  min.cell <- min(abs(rand.mat[upper.tri(rand.mat, diag = F)]))
  max.cell <- max(abs(rand.mat[upper.tri(rand.mat, diag = F)]))
  if (!is.null(interval)) {
    if (!is.numeric(interval) | (length(interval) != 2)) {
      stop("\n\n rm.get.threshold: 'interval' must be a two-component numeric vector.\n\n")
    }
    request <- ((min(interval) >= min.cell) || (min(interval) ==
      0)) && (max(interval) <= max.cell)
    if (!request) {
      #cat(paste(
      #  "\n  Range of the absolute values of the matrix elements:",
      #  signif(min.cell, 5), " to ", signif(
      #    max.cell,
      #    5
      #  ), "\n\n"
      #))
      stop("\n  rm.get.threshold: parameter 'interval' must be inside the range of the absolute values of the matrix elements.\n\n")
    }
    thresholds <- seq(min(interval), max(interval), len = nr.thresholds)
  } else {
    thresholds <- seq(min.cell, max.cell, len = nr.thresholds)
  }
  N <- nrow(rand.mat)
  #cat(paste("\n ", N, "times", N, "symmetric matrix read.\n\n"))
  results <- list()
  results[["unfold.method"]] <- unfold.method
  results[["dist.method"]] <- dist.method
  results[["tested.thresholds"]] <- numeric(0)
  results[["dist.Wigner"]] <- numeric(0)
  results[["dist.Expon"]] <- numeric(0)
  results[["nr.zeros"]] <- integer(0)
  results[["nr.uniq.ev"]] <- integer(0)
  results[["max.ev.mult"]] <- integer(0)
  results[["nr.spacings"]] <- integer(0)
  results[["nr.small.spacings"]] <- integer(0)
  results[["perc.small.spacings"]] <- integer(0)
  results[["eff.dimension"]] <- integer(0)
  if (plot.comp) {
    results[["comparison.plots"]] <- character(0)
  }
  if (save.fit) {
    results[["cumfit.plots"]] <- character(0)
  }
  if (plot.spacing) {
    results[["space.plots"]] <- character(0)
  }
  if (discard.zeros) {
    results[["rm.dimension"]] <- integer(0)
  }
  if (discard.outliers) {
    results[["nr.outliers.removed"]] <- integer(0)
  }
  results[["p.chi"]] <- integer(0)
  results[["sse.exp"]] <- integer(0)
  results[["ev.spacing"]] <- list()
  for (i in 1:nr.thresholds) {
    loop.start.time <- Sys.time()
    thres <- thresholds[i]
    #cat(paste(" ---> Loop =", i, "  threshold =", signif(
    #  thres,
    #  3
    #), "\n"))
    diagon <- diag(rand.mat)
    rand.mat[which(abs(rand.mat) < abs(thres), arr.ind = T)] <- 0
    diag(rand.mat) <- diagon
    eff.mat <- rm.discard.zeros(rand.mat, silent = T)
    #cat(paste(
    #  "      Effective matrix size =", nrow(eff.mat),
    #  "\n"
    #))
    if (nrow(eff.mat) < min.mat.dim) {
      #cat(paste(
      #  "\n  Remaining number of non-zero rows & columns is below",
      #  min.mat.dim, "...\n  Breaking loop.\n\n"
      #))
      break
    }
    if (discard.zeros) {
      rand.mat <- eff.mat
    }
    if (save.fit) {
      fn.fit <- paste("RMT.Fit", i, "png", sep = ".")
    } else {
      fn.fit <- NULL
    }
    res <- rm.ev.unfold(rand.mat,
      unfold.method = unfold.method,
      bandwidth = bandwidth, nr.fit.points = nr.fit.points,
      discard.outliers = discard.outliers, fn = fn.fit,
      pop.up = FALSE, silent = TRUE
    )
    ev.spacing <- res$ev.spacing
    ev <- res$eigenvalues
    l1 <- length(ev.spacing)
    if (!is.null(max.ev.spacing)) {
      ev.spacing <- ev.spacing[ev.spacing <= max.ev.spacing]
    }
    l2 <- length(ev.spacing)
    #cat(paste(
    #  "      Number of large spacings not considered ( larger than",
    #  max.ev.spacing, ") :", l1 - l2, "\n"
    #))
    epsilon <- max.ev.spacing / 1000
    nr.small.spacings <- sum(ev.spacing < epsilon)
    perc.small.spacings <- nr.small.spacings / length(ev.spacing) *
      100
    #cat(paste(
    #  "      Percentage of small spacings ( <", epsilon,
    #  ") =", round(perc.small.spacings, 2), "\n"
    #))
    p.val.chi.test <- pois.chi.test(ev.spacing,
      nr.breaks = nr.breaks,
      max.ev.spacing = max.ev.spacing
    )
    sse.exp <- rm.sse(ev.spacing)
    results[["eff.dimension"]][i] <- nrow(eff.mat)
    results[["nr.small.spacings"]][i] <- nr.small.spacings
    results[["perc.small.spacings"]][i] <- perc.small.spacings
    results[["nr.spacings"]][i] <- length(ev.spacing)
    results[["cumfit.plots"]][i] <- fn.fit
    results[["tested.thresholds"]][i] <- thres
    results[["nr.zeros"]][i] <- sum(rand.mat == 0)
    results[["nr.uniq.ev"]][i] <- length(unique(ev))
    results[["max.ev.mult"]][i] <- max(table(ev))
    if (discard.zeros) {
      results[["rm.dimension"]][i] <- nrow(rand.mat)
    }
    if (discard.outliers) {
      results[["nr.outliers.removed"]][i] <- res$nr.outliers.removed
    }
    results[["p.chi"]][i] <- p.val.chi.test$pvalue
    results[["chi.sq"]][i] <- p.val.chi.test$chi
    results[["sse.exp"]][i] <- sse.exp
    results[["ev.spacing"]][[i]] <- ev.spacing
    if (plot.spacing) {
      fn <- paste("RMT.Spaceplot", i, "png", sep = ".")
      rm.spacing.scatter(ev.spacing, pop.up = F, fn = fn)
      results[["space.plots"]][i] <- fn
    }
    dres <- rm.get.distance(ev.spacing,
      dist.method = dist.method,
      nr.breaks = nr.breaks
    )
    results[["dist.Wigner"]][i] <- dres$dist.Wigner
    results[["dist.Expon"]][i] <- dres$dist.Expon
    if (plot.comp) {
      fn <- paste("RMT.Spacing", i, "png", sep = ".")
      rm.spacing.distribution(ev.spacing,
        threshold = thres,
        dist.Wigner = dres$dist.Wigner, dist.Expon = dres$dist.Expon,
        fn = fn
      )
      results[["comparison.plots"]][i] <- fn
    }
    loop.end.time <- Sys.time()
    loop.time <- as.numeric(loop.end.time - loop.start.time)
    if (loop.time < wait.seconds) {
      Sys.sleep(wait.seconds - loop.time)
    }
  }
  thresholds <- results[["tested.thresholds"]]
  nr.unique.ev <- results[["nr.uniq.ev"]]
  max.ev.mult <- results[["max.ev.mult"]]
  nr.zeros <- results[["nr.zeros"]]
  nr.spacings <- results[["nr.spacings"]]
  dist.Wigner <- results[["dist.Wigner"]]
  dist.Expon <- results[["dist.Expon"]]
  sum.sq.err <- results[["sse.exp"]]
  if (discard.zeros) {
    mat.dim <- results[["rm.dimension"]]
  }
  rmtres <- as.data.frame(cbind(
    results[["tested.thresholds"]],
    results[["chi.sq"]], results[["p.chi"]], rep(NA, length(results[["p.chi"]]))
  ))
  colnames(rmtres) <- c(
    "Threshold", "Chi-Square", "Pvalue",
    "Choice"
  )
  nn <- 0
  if (nrow(rmtres) == 0) {
    return(NULL)
  }
  for (i in 1:length(rmtres$Pvalue)) {
    if (nn == 0 & max(rmtres$Pvalue[1:i]) > 0.001) {
      rmtres$Choice[i] <- ">0.001"
      nn <- 1
      next
    }
    if (nn == 1 & max(rmtres$Pvalue[1:i]) <= 0.01) {
      next
    }
    if (nn == 1 & max(rmtres$Pvalue[1:i]) > 0.01) {
      rmtres$Choice[i] <- ">0.01"
      nn <- 2
      next
    }
    if (nn == 2 & max(rmtres$Pvalue[1:i]) <= 0.05) {
      next
    }
    if (nn == 2 & max(rmtres$Pvalue[1:i]) > 0.05) {
      rmtres$Choice[i] <- ">0.05"
      break
    }
  }
  return(results)
}

parse_rmt_result <- function(rmt_get, nr_breaks) {
  rmt_data <- data.frame(row.names = 1:length(rmt_get$tested.thresholds))
  rmt_data$tested.threshold <- rmt_get$tested.threshold
  rmt_data$chi.sq <- rmt_get$chi.sq

  rmt_data$"P=0.05" <- rep(qchisq(0.05, nr_breaks, lower.tail = F), length(rmt_get$tested.threshold))
  rmt_data$"P=0.01" <- rep(qchisq(0.01, nr_breaks, lower.tail = F), length(rmt_get$tested.threshold))
  rmt_data$"P=0.001" <- rep(qchisq(0.001, nr_breaks, lower.tail = F), length(rmt_get$tested.threshold))

  rmt_data$p.chi <- rmt_get$p.chi
  rmt_data$remain.nodes <- rmt_get$eff.dimension

  if (max(rmt_data$p.chi) > 0.05) {
    rmt <- rmt_data$tested.threshold[rmt_data$p.chi > 0.05][1]
  } else if (max(rmt_data$p.chi) > 0.01) {
    rmt <- rmt_data$tested.threshold[rmt_data$p.chi > 0.01][1]
  } else if (max(rmt_data$p.chi) > 0.001) {
    rmt <- rmt_data$tested.threshold[rmt_data$p.chi > 0.001][1]
  } else if (max(rmt_data$p.chi) > 0.0001) {
    rmt <- rmt_data$tested.threshold[rmt_data$p.chi > 0.0001][1]
  } else {
    rmt <- 0.6
  }

  return(list(table = rmt_data, rmt = rmt))
}

process <- function(input = input, map = map, otu_size = 500, otu_freq = NULL,
                    pos_r = NULL, neg_r = NULL, rdata = NULL) {
  if (is.null(rdata)) {
    # Load metadata
    meta_data <- load_map_from_string(map)

    # Load raw OTU table
    otu_table <- load_otu_from_string(input)

    otu_mat_list <- filter_otu_table(otu_table, meta_data, otu_size, otu_freq, sample_size, sample_retained_prop)
  
    if (nrow(otu_mat_list$abs) < 3 || ncol(otu_mat_list$abs) < 5) { # otu matrix dimensions can be no less than 3 x 5
      # if(nrow(otu_mat_list$abs) < 3) messages <<- paste0(messages, "共有微生物过于简单（少于3个OTU/ASV）。")
      # messages <<- paste0(messages, "因此无法进行网络分析。")
      messages <<- "共有微生物过于简单，不能进行关联网络分析。"
      return(messages)
    }
    if (method == "sparcc") {
      global.sparcc <- sparcc(otu.table = otu_mat_list$abs, pseudocount = pseudocount, max.nblocks = max_nblocks, use.cores = use_cores)
    } else if (method == "spearman") {
      #global.sparcc <- spearman(otu_mat_list)
      global.spearman <<- spearman(otu_table = t(as.matrix(otu_mat_list$abs)),use.cores = use_cores)
      global.sparcc <- global.spearman[[1]]
      p_matrix <- global.spearman[[2]]
    } else {
      global.pearson <- pearson(otu_table = t(as.matrix(otu_mat_list$abs)),use.cores = use_cores)
      global.sparcc <- global.pearson[[1]]
      p_matrix <- global.pearson[[2]]
    }
    # global.sparcc <- sparcc(otu.table=otu_mat_list$abs, pseudocount=pseudocount, max.nblocks=max_nblocks, use.cores=use_cores)
    ## 开始不一样
    # occor = psych::corr.test(t(as.matrix(otu_mat_list$abs)), use="pairwise",
    #    method="spearman", # 可选pearson
    #    adjust="fdr",
    #    alpha=0.05)

    # r.cutoff=0.0
    # p.cutoff=0.01

    # r_matrix=occor$r
    # p_matrix=occor$p

    ## 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
    # r_matrix[p_matrix>p.cutoff|abs(r_matrix)<r.cutoff]=0
    # global.sparcc <-  r_matrix
    # print(str(global.sparcc))

    ## 不一样的地方结束
    global.sparcc[is.na(global.sparcc)] <- 0

    if (length(which(abs(global.sparcc) > 1)) > 0) {
      cat(paste("Produced sparcc simmilarity greater than 1, we change it to 1. \n
            This may because of the microbes (i.e. ", nrow(otu_mat_list$abs), ") in the data is too simple after filter. \n
            The data is not suggested to use network analysis. \n", sep = ""))
    }

    global.sparcc[upper.tri(global.sparcc)] <- t(global.sparcc)[upper.tri(global.sparcc)] ## bug fix
    global.sparcc[which(global.sparcc > 1)] <- 1
    global.sparcc[which(global.sparcc < -1)] <- -1
    global.sparcc[which(is.na(global.sparcc))] <- 0

    rmt_get <- rmt.get.threshold(
      rand.mat = global.sparcc,
      nr.thresholds = nr_thresholds,
      interval = c(0.30, min(0.90, max(abs(global.sparcc)[abs(global.sparcc) != 1]))), # 0.3 --> 0.9
      discard.zeros = T,
      nr.breaks = nr_breaks,
      discard.outliers = T,
      min.mat.dim = 3
    )

    if (is.null(rmt_get)) {
      messages <<- "共有微生物过于简单，不能进行关联网络分析。"
      return(messages)
    }

    rmt_res <- parse_rmt_result(rmt_get, nr_breaks)

    rmt.sparcc <- global.sparcc
    rmt.sparcc[rmt.sparcc <= ifelse(auto_r, rmt_res$rmt, pos_r) & rmt.sparcc >= -(ifelse(auto_r, rmt_res$rmt, neg_r))] <- 0
      #r.cutoff <- 0.0
    if (method != "sparcc") {
      p.cutoff <- 0.01
       ## 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
      rmt.sparcc[p_matrix > p.cutoff ] <- 0
      print("test")
    }
    
    node.count <- nrow(rm.discard.zeros(rmt.sparcc, silent = T))

    if (node.count < 3) {
      messages <<- "共有微生物过于简单，不能进行关联网络分析。"
      return(messages)
    }

    results <- list(
      otu_abs = otu_mat_list$abs,
      otu_rel = otu_mat_list$rel,
      otu_tax = data.frame(row.names = rownames(otu_table), taxonomy = otu_table$taxonomy),
      meta = meta_data,
      rmt = rmt_res$rmt,
      rmt_table = rmt_res$table,
      global.sparcc = global.sparcc,
      rmt.sparcc = rmt.sparcc,
      node_count = node.count
    )
    # print(str(results))
  } else {
    # load(rdata)
    rawdata.gz <- base64decode(rdata)
    rawdata <- memDecompress(rawdata.gz, "g")
    results <- unserialize(rawdata)
    rmt.sparcc <- results$global.sparcc
    rmt.sparcc[rmt.sparcc <= ifelse(auto_r, results$rmt, pos_r) & rmt.sparcc >= -(ifelse(auto_r, results$rmt, neg_r))] <- 0
    node.count <- nrow(rm.discard.zeros(rmt.sparcc, silent = T))
    results$rmt.sparcc <- rmt.sparcc
    results$node_count <- node.count
  }
  return(results)
}

plyrChunks <- function(d, n) {
  require(plyr, quietly = T)
  is <- seq(from = 1, to = length(d), by = ceiling(n))
  if (tail(is, 1) != length(d)) {
    is <- c(is, length(d))
  }
  chunks <- llply(
    head(seq_along(is), -1),
    function(i) {
      start <- is[i]
      end <- is[i + 1] - 1
      d[start:end]
    }
  )
  lc <- length(chunks)
  td <- tail(d, 1)
  chunks[[lc]] <- c(chunks[[lc]], td)
  return(chunks)
}

###############################################################################
main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  # input <- readChar(input, file.info(input)$size)
  # map <- readChar(map, file.info(map)$size)
  # if(!is.null(rdata)) rdata <- readChar(rdata, file.info(rdata)$size)
  
  input <- paste0(indir, "/", "taxa_table_",level,"_",abundance,".tsv")
  map <- paste0(mapdir, "/", map)

  results <- process(
    input = input, map = map, otu_size = otu_size, otu_freq = otu_freq,
    pos_r = pos_r, neg_r = neg_r, rdata = rdata
  )

  rawdata <- serialize(results, NULL)
  rawdata.gz <- memCompress(rawdata, "g")

  if (length(rawdata.gz) > 100000000) {
    rawdata.gz.chks <- plyrChunks(rawdata.gz, 100000000)
    encoded.chks <- sapply(rawdata.gz.chks, base64encode)
    encoded.chks[str_sub(encoded.chks, -2, -1) == "=="] <- str_sub(encoded.chks[str_sub(encoded.chks, -2, -1) == "=="], 1, -2)
    encoded <- paste(encoded.chks, collapse = "")
  } else {
    encoded <- base64encode(rawdata.gz, 70, "\n")
  }

  if (class(results) == "character") {
    results <- list(rmt_table = results, node_count = "")
  }
  output <- paste0(outdir, "/RMT.pdf")
  rmt<-results$rmt_table
  pdf(output)
  p<-ggplot(data=rmt,aes(x=tested.threshold,y=chi.sq))+
     geom_line()+geom_point()+theme_bw()+theme(legend.position = c(.95, .95),legend.margin = margin(6, 6, 6, 6))+
     geom_hline(yintercept=c(rmt[[3]][1],rmt[[4]][1],rmt[[5]][1]),color=c("#0000FF","#FF0000","#00FF00"),linewidth=1,linetype=2)+
     geom_vline(xintercept=0.6)+
     annotate("text", label = "P=0.05",x = max(rmt$tested.threshold), y = rmt[[3]][1], size = 3, colour = "black")+
     annotate("text", label = "P=0.01",x = max(rmt$tested.threshold), y = rmt[[4]][1], size = 3, colour = "black")+
     annotate("text", label = "P=0.001",x = max(rmt$tested.threshold), y = rmt[[5]][1], size = 3, colour = "black")
  print(p)
  dev.off()
  return(list(results$rmt_table, encoded, results$node_count, results$rmt))
}


argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  dta <- main(argv[1])
  #write.table(dta[[1]], "example/output/lines.tsv", row.names = F, sep = "\t", quote = F)
  #writeLines(dta[[2]], "example/output/sparcc_data.txt")
}

