suppressWarnings(suppressMessages(library(permute)))
suppressWarnings(suppressMessages(library(lattice)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(dplyr)))

# Copy from BiodiversityR
accumresult <-
  function(x, y = "", factor = "", level, scale = "", method = "exact", permutations = 100, conditioned = T, gamma = "boot", ...) {
    op <- options()
    options(warn = -1)
    subs <- c(1:nrow(x))
    if (class(y) == "data.frame" && factor != "") {
      subs <- y[, factor] == level
      for (q in 1:length(subs)) {
        if (is.na(subs[q])) {
          subs[q] <- F
        }
      }
      x <- x[subs, , drop = F]
      freq <- apply(x, 2, sum)
      subs2 <- freq > 0
      x <- x[, subs2, drop = F]
    }
    if (dim(as.matrix(x))[1] == 0) {
      result <- list(call = match.call(), method = method, sites = 0, richness = NA, sd = NA, perm = NA)
      return(result)
    }
    result <- specaccum(x, method = method, permutations = permutations, conditioned = conditioned, gamma = gamma, ...)
    if (scale != "") {
      y <- y[subs, , drop = F]
      tot <- mean(y[, scale])
      result$sites <- result$sites * tot
    }
    options(op)
    return(result)
  }

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  input <- path_join(indir, table)
  map_d <- read.table(path_join(mapdir, map), sep = "\t", skip = 1, stringsAsFactors = F, colClasses = "character")
  df1 <- fread(input, header = T, sep = "\t", stringsAsFactors = FALSE,check.names = F)
  map_d <- map_d[order(map_d[,3]), ]
  df2 <- select(df1,map_d[,1])
  
  #df2 <- na.omit(df2)
  df <- t(df2)
  #df2 <<- df1[, c("species", as.vector(map_d$V1))]
  #colnames(df2) <- c("#ID", as.vector(map_d$V2))
  n_permutations <- 100
  Accum1 <- accumresult(df, method = "random", permutations = as.numeric(n_permutations))
  species_data <- data.frame(sites = Accum1$sites, richness = Accum1$richness, sd = Accum1$sd)
  spp1<- accumresult(df, permutations = as.numeric(n_permutations))
  #sp2 = Accum1
  pdf(paste0(outdir,"/species_curve.pdf"),width = 8, height = 6)
  plot(spp1, ci.type="poly", col="blue", lwd=2, ci.lty=0, ci.col="lightblue",xlab="number of samples",ylab="number of species")
  boxplot(Accum1, col="yellow", add=TRUE,pch="+")
  dev.off()
  return(list(sp1 = species_data, sp2 = summary(Accum1)))
}
