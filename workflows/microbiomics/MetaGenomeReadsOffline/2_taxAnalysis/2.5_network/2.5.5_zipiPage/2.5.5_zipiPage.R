#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6_new/bin/Rscript

####################################################
# Within-module degree and participation coefficient
####################################################
#suppressMessages(library(igraph, quietly = T))
#library(base64enc)
#library(Matrix)
suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(base64enc)))
suppressWarnings(suppressMessages(library(Matrix)))
suppressWarnings(suppressMessages(library(ggplot2)))

# source('6.5_zipi_analysis.conf')
# rdata
# rdata <- readChar(rdata, file.info(rdata)$size)

get_vertex_prop <- function(otu.tax, otu.abs, keep.otu, top = 10, level = "phylum") {
  otu.tax <- otu.tax[keep.otu, , drop = F]
  otu.abs <- otu.abs[keep.otu, , drop = F]

  tax.split <- strsplit(as.character(otu.tax$taxonomy), ";")
  names(tax.split) <- rownames(otu.tax)
  f <- function(i) unlist(lapply(tax.split, function(x) x[i]))
  tax.mat <- do.call("cbind", lapply(1:7, f))

  colnames(tax.mat) <- c("domain", "phylum", "class", "order", "family", "genus", "species")
  tax.mat <- gsub("^[dpcofgs]_", "", tax.mat)
  otu.size <- rowSums(otu.abs)
  result.df <- data.frame(
    row.names = keep.otu, color = tax.mat[, level],
    otu.size = otu.size, lineage = as.character(otu.tax$taxonomy), stringsAsFactors = F
  )

  pattern_del <- "^Not annotated$|^No blast hit$|^None$|[Uu]nclassified|[Uu]ncultured|[Uu]nidentified|[Uu]ncultivated|^Other$|[Ii]ncertae|[Uu]nknow|[Uu]nassigned"

  tax.list <- unique(gsub(pattern_del, NA, tax.mat[, level]))
  tax.list <- tax.list[!is.na(tax.list)]
  f1 <- function(x) sum(otu.size[rownames(tax.mat)[which(tax.mat[, level] == x)]])
  tax.list.sort <- sort(vapply(tax.list, f1, 0), decreasing = T)
  tax.list.top <- names(tax.list.sort)[1:min(top, length(tax.list))]

  result.df$color[!result.df$color %in% tax.list.top] <- "Others"

  result.df$sum <- tax.list.sort[result.df$color]
  result.df$sum[is.na(result.df$sum)] <- 0
  # result.df <- result.df[order(result.df$sum, decreasing = T), ]
  # result.df$sum <- NULL
  return(result.df)
}

ntw_graph_module <- function(rmt.sparcc) {
  # Get SparCC cooc between current OTUs
  curr.sparcc <- rmt.sparcc
  pos.sparcc <- curr.sparcc
  pos.sparcc[pos.sparcc < 0] <- 0

  # Coerce into igraph object
  curr.graph <- graph.adjacency(curr.sparcc, mode = "upper", weighted = T, diag = F)
  pos.graph <- graph.adjacency(pos.sparcc, mode = "upper", weighted = T, diag = F)

  remove.vertices <- which(degree(curr.graph) == 0)
  keep.vertices <- which(degree(curr.graph) >= 1)

  curr.graph <- delete.vertices(curr.graph, remove.vertices)
  pos.graph <- delete.vertices(pos.graph, remove.vertices)

  com <- multilevel.community(pos.graph, weights = E(pos.graph)$weight)
  return(list(graph = curr.graph, com = com))
}

ntw_zipi <- function(graph = curr.graph, community = com) {
  degree.list <- degree(graph, loops = F, normalized = F)
  edge.list <- get.edgelist(graph)

  module <- paste("module", community$membership, sep = "_")
  names(module) <- community$names

  edge <- as.data.frame(edge.list, stringsAsFactors = F)
  edge$V1.m <- module[edge$V1]
  edge$V2.m <- module[edge$V2]

  # nodes ==> modules
  degree.table <- table(data.frame(c(edge$V1, edge$V2), c(edge$V2.m, edge$V1.m)))

  zipi <- function(i) {
    Zi <- (degree.table[i, module[i]] - mean(degree.table[names(which(module == module[i])), module[i]])) /
      sd(degree.table[names(which(module == module[i])), module[i]])
    Pi <- 1 - sum((degree.table[i, ] / degree.list[i])^2)
    c(Zi = round(Zi, 4), Pi = round(Pi, 4))
  }

  zipi.mat <- t(vapply(V(graph)$name, zipi, c(0, 0)))
  # remove nodes which just connect to each other within a module
  zipi.mat <- zipi.mat[!is.na(zipi.mat[, "Zi"]), ]
  zipi.df <- as.data.frame(cbind(rownames(zipi.mat), zipi.mat), stringsAsFactors = F)
  zipi.df$Zi <- as.numeric(zipi.df$Zi)
  zipi.df$Pi <- as.numeric(zipi.df$Pi)
  zipi.df$module <- module[rownames(zipi.df)]
  return(zipi.df)
}

process <- function(rdata, top, level) {
  results <- unserialize(memDecompress(base64decode(rdata), "g"))
  if (class(results) == "character") {
    return(results)
  }
  rmt.sparcc <- results$rmt.sparcc
  otu.tax <- results$otu_tax
  otu.abs <- results$otu_abs

  graph.list <- ntw_graph_module(rmt.sparcc)
  curr.com <- graph.list[["com"]]
  curr.graph <- graph.list[["graph"]]

  keep.otu <- V(curr.graph)$name

  vertex.prop <- get_vertex_prop(otu.tax, otu.abs, keep.otu, top = top, level = level)

  zipi.df <- ntw_zipi(graph = curr.graph, community = curr.com)
  if (nrow(zipi.df) == 0) {
    return("模块彼此独立，无法计算Zi值，请调整参数重新构建网络后再尝试。")
  }

  zipi.df$color <- vertex.prop[rownames(zipi.df), ]$color
  zipi.df$p.size <- round(log2(rowSums(results$otu_rel)[rownames(zipi.df)] * 1000000 / ncol(otu.abs)), 4)
  zipi.df$size <- vertex.prop[rownames(zipi.df), ]$otu.size
  zipi.df$role <- "Peripherals"
  zipi.df$role[zipi.df$Zi >= 2.5 & zipi.df$Pi < 0.62] <- "Module hubs"
  zipi.df$role[zipi.df$Zi < 2.5 & zipi.df$Pi >= 0.62] <- "Connectors"
  zipi.df$role[zipi.df$Zi >= 2.5 & zipi.df$Pi >= 0.62] <- "Network hubs"
  zipi.df$lineage <- vertex.prop[rownames(zipi.df), ]$lineage
  zipi.df$sum <- vertex.prop[rownames(zipi.df), ]$sum
  colnames(zipi.df)[1] <- "id"
  region.label <- data.frame(x = c(0.28, 0.84, 0.12, 0.88), 
                           y = c(min(zipi.df$Zi)*1.05, min(zipi.df$Zi)*1.05, max(max(zipi.df$Zi)*1.05, 3*0.99),  max(max(zipi.df$Zi)*1.05, 3*0.99)),
                           label = c("Peripherals", "Connectors", "Module hubs", "Network hubs")
                          )
  pdf(paste0(outdir,"/ZiPi_plot.pdf"),width=10,height=7.5,bg="white")
  p<-ggplot(zipi.df,aes(Pi,Zi, colour = color))+geom_point(aes(size = p.size,color = color))+
    ylim(min(zipi.df$Zi)*1.05, max(max(zipi.df$Zi)*1.05, 3)) +
  xlim(0, 1) +
  geom_hline(yintercept = 2.5, linetype=2) +
  geom_vline(xintercept = 0.62, linetype=2) +
  geom_text(data = region.label, color = "black", size = 5, aes(x = x, y = y, label = label)) +
  xlab("Among-module connectivity(Pi)") + ylab("Within-module connectivity(Zi)") + 
  scale_size_continuous(range=c(0.5,4), guide="none") +
  scale_color_manual(values=c("#8DD3C7","#BF8686","#BEBADA","#FB8072","#80B1D3","#FDB462","#B3DE69", "#BC80BD","#CCEBC5","#FFED6F","#bdbdbd")) +
  theme_bw() + 
  theme(axis.text.y = element_text(color = "black", size = 15),
        axis.text.x = element_text(color = "black", size = 15),
        axis.title.x = element_text(color = "black", size = 18, face = "bold"),
        axis.title.y = element_text(color = "black", size = 18, face = "bold"),
        legend.text=element_text(face="plain",size=15),legend.title = element_text(size=15,face="bold"),
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"),
        strip.text = element_text(face = "bold")) +
  guides(colour = guide_legend(override.aes = list(size = 5)))

  print(p)
  dev.off()
  return(zipi.df)
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  }
  input <- paste0(indir, "/", input)
  input <- readChar(input, file.info(input)$size)


  is.wholenumber <-
    function(x, tol = .Machine$double.eps^0.5) abs(x - round(x)) < tol
  if (!(top <= 10 && top >= 1 && is.wholenumber(top))) {
    stop("invalid 'top'")
  }

  return(process(input, top, level))
}

# argv <- commandArgs(TRUE)
# if (length(argv) == 1) write.table(main(argv[1]), "zipi_data.tsv", row.names = F, sep = "\t", quote = F)
