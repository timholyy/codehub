#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6/bin/Rscript
set.seed(666)
#suppressMessages(library(igraph, quietly = T))
#library(base64enc)
suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(base64enc)))
suppressWarnings(suppressMessages(library(ggplot2)))

process <- function(rdata) {
  rawdata.gz <- base64decode(rdata)
  rawdata <- memDecompress(rawdata.gz, "g")
  results <- unserialize(rawdata)
  if (class(results) == "character") {
    return(results)
  }

  # Get SparCC cooc between current OTUs
  curr.sparcc <- results$rmt.sparcc
  # Coerce into igraph object
  curr.graph <- graph.adjacency(curr.sparcc, mode = "upper", weighted = T, diag = F)
  remove.vertices <- which(degree(curr.graph) == 0)
  curr.graph <- delete.vertices(curr.graph, remove.vertices)

  # Random network
  relations_OTU <- E(curr.graph, directed = F)
  nodes_OTU <- V(curr.graph)
  ER_OTU <- sample_gnm(length(nodes_OTU), length(relations_OTU), directed = F, loops = F)

  # Degree
  Degree_OTU <- degree(curr.graph, loops = F, normalized = F)
  Degree_ER_OTU <- degree(ER_OTU, loops = F, normalized = F)

  # plot_degree_distribution
  count_OTU <- rep(1, t = length(Degree_OTU))
  count_ER_OTU <- rep(1, t = length(Degree_ER_OTU))
  data_OTU <- aggregate(x = count_OTU, by = list(Degree_OTU), "sum")
  data_ER_OTU <- aggregate(x = count_ER_OTU, by = list(Degree_ER_OTU), "sum")
  data_OTU$Group <- "Empirical network"
  data_ER_OTU$Group <- "Random network"
  data_degree <- rbind(data_OTU, data_ER_OTU)
  colnames(data_degree)[1:2] <- c("Node Counts", "Degrees")
  pdf(paste0(outdir,"/Degree_plot.pdf"),width=8,height=6)
    p<-ggplot(data_degree,aes(x=data_degree$"Node Counts",y=data_degree$Degrees,color=data_degree$Group))+
      geom_point()+scale_color_manual(values = c("#6495ED","#F08080"))+xlab("Node counts")+ylab("Degree")+labs(color=" ")
    print(p)
  dev.off()
  return(data_degree)
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  }
  input <- paste0(indir, "/", input)
  input <- readChar(input, file.info(input)$size)

  return(process(input))
}

# argv <- commandArgs(TRUE)
# if (length(argv) == 1) write.table(main(argv[1]), "example/output/degree_distribution.tsv", row.names = F, sep = "\t", quote = F)
