#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6/bin/Rscript
set.seed(666)
#suppressMessages(library(igraph, quietly = T))
#library(base64enc)
#library(Matrix)
suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(base64enc)))
suppressWarnings(suppressMessages(library(Matrix)))

topo.name <- c(
  "Average_nearest_neighbor_degree",
  "Average_path_length",
  "Betweenness_centrality",
  "Closeness_centrality",
  "Degree_assortativity",
  "Degree_centralization",
  "Density",
  "Cluster_num",
  "Diameter",
  "Transitivity",
  "Num_vertice",
  "Num_edge",
  "Modularity"
)

f.list <- list(
  Betweenness_centrality = function(g) suppressWarnings(centr_betw(g, directed = FALSE, normalized = F))$centralization,
  Closeness_centrality = function(g) suppressWarnings(centr_clo(g, normalized = F))$centralization,
  Degree_centralization = function(g) centr_degree(g, loops = F, normalized = F)$centralization,
  Transitivity = function(g) transitivity(g, type = "global"),
  Average_nearest_neighbor_degree = function(g) mean(knn(g)$knn, na.rm = T),
  Average_path_length = function(g) mean_distance(g, directed = F, unconnected = T),
  Degree_assortativity = assortativity_degree,
  Density = edge_density,
  Cluster_num = function(g) components(g)$no,
  Diameter = diameter,
  Num_edge = ecount,
  Num_vertice = vcount,
  Modularity = function(g) modularity(multilevel.community(g))
)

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

  E(curr.graph)$sim <- E(curr.graph)$weight
  E(curr.graph)$weight <- abs(E(curr.graph)$weight)

  com <- multilevel.community(pos.graph, weights = E(pos.graph)$weight)
  V(curr.graph)$sg <- paste("module", com$membership, sep = "_")

  Clos_centrality <- suppressWarnings(centr_clo(curr.graph, normalized = F))
  Betw_centrality <- suppressWarnings(centr_betw(curr.graph, directed = FALSE, normalized = F))
  knn_nd <- knn(curr.graph)$knn

  return(list(graph = curr.graph, pos.graph = pos.graph, com = com, clo = Clos_centrality, betw = Betw_centrality, knn = knn_nd))
}

rnd_ntw_graph <- function(curr.graph) {
  relations_OTU <- E(curr.graph, directed = F)
  nodes_OTU <- V(curr.graph)
  ER_OTU.list <- list()
  for (i in 1:10) ER_OTU.list[[i]] <- sample_gnm(length(nodes_OTU), length(relations_OTU), directed = F, loops = F)
  return(ER_OTU.list)
}

subnetwork_topo <- function(otu.abs, meta, subntw, curr.graph, pos.graph) {
  # for each group
  sub.graph.list <- list()
  sub.pos.graph.list <- list()
  grp.idx <- switch(subntw,
    sample = 1,
    group = 2
  )
  for (i in unique(meta[, grp.idx])) {
    col.idx <- which(colnames(otu.abs) %in% rownames(meta)[meta[, grp.idx] == i])
    if (length(col.idx) != 0) {
      sub.graph.list[[i]] <- induced_subgraph(curr.graph, V(curr.graph)$name %in% rownames(otu.abs)[rowSums(otu.abs[, col.idx, drop = F]) > 0],
        impl = c("copy_and_delete")
      )
      sub.pos.graph.list[[i]] <- induced_subgraph(pos.graph, V(pos.graph)$name %in% rownames(otu.abs)[rowSums(otu.abs[, col.idx, drop = F]) > 0],
        impl = c("copy_and_delete")
      )
      remove.vertices <- which(degree(sub.graph.list[[i]]) == 0)
      sub.graph.list[[i]] <- delete.vertices(sub.graph.list[[i]], remove.vertices)
      remove.vertices <- which(degree(sub.pos.graph.list[[i]]) == 0)
      sub.pos.graph.list[[i]] <- delete.vertices(sub.pos.graph.list[[i]], remove.vertices)
    }
  }

  f <- function(x) vapply(sub.graph.list, x, 0)
  # subnetwork_topo_table <- vapply(f.list, f, rep(0, length(sub.graph.list)))
  subnetwork_topo_table <- matrix(vapply(f.list, f, rep(0, length(sub.graph.list))),
    nrow = length(sub.graph.list), dimnames = list(names(sub.graph.list), names(f.list))
  )
  subnetwork_topo_table[, "Modularity"] <- vapply(sub.pos.graph.list, function(x) modularity(multilevel.community(x, weights = E(x)$weight)), 0)

  subnetwork_topo_table <- as.data.frame(round(subnetwork_topo_table[, topo.name, drop = F], 4))
  subnetwork_topo_table <- cbind(rownames(subnetwork_topo_table), subnetwork_topo_table)
  colnames(subnetwork_topo_table)[1] <- "Group"
  return(subnetwork_topo_table)
}

network_topo <- function(curr.graph, Clos.centrality, Betw.centrality, knn.nd, comm, ER_OTU.list) {
  # for all
  # 1 Betweenness centrality
  Betw_centrality_nt <- Betw.centrality$centralization
  # 2 Closeness centrality
  Clos_centrality_nt <- Clos.centrality$centralization
  # 3 Degree
  Degree_centrality <- centr_degree(curr.graph, loops = F, normalized = F)
  Degree_centrality_nt <- Degree_centrality$centralization
  # 4 Transitivity
  Transitivity_nt <- transitivity(curr.graph, type = "global")
  # 5 Average nearest neighbor degree
  # knn_nd <- knn(curr.graph)$knn
  knn_nt <- mean(knn.nd, na.rm = T)
  # 6 Average path
  Aver_path_nt <- mean_distance(curr.graph, directed = F, unconnected = T)
  # 7 Degree assortativity
  Degree_assortativity_nt <- assortativity_degree(curr.graph)
  # 8 density
  Density_nt <- edge_density(curr.graph, loops = FALSE)
  # 9 Cluster number
  cluster_num_nt <- components(curr.graph)$no
  # 10 Diameter
  Diameter <- diameter(curr.graph)
  # 11 edges number
  edge_number <- ecount(curr.graph)
  # 12 vertices number
  vertice_number <- vcount(curr.graph)
  # 13 modularity
  modularity_nt <- modularity(comm)

  ## for random network
  f <- function(x) vapply(ER_OTU.list, x, 0)
  topo.list <- lapply(f.list, f)

  network_topo_list <- data.frame(
    topo = topo.name,
    empirical_network = round(c(
      knn_nt,
      Aver_path_nt,
      Betw_centrality_nt,
      Clos_centrality_nt,
      Degree_assortativity_nt,
      Degree_centrality_nt,
      Density_nt,
      cluster_num_nt,
      Diameter,
      Transitivity_nt,
      vertice_number,
      edge_number,
      modularity_nt
    ), 4),
    random_network_avg = round(vapply(topo.list, mean, 0)[topo.name], 4),
    random_network_sd = round(vapply(topo.list, sd, 0)[topo.name], 4)
  )
  return(network_topo_list)
}

node_topo <- function(curr.graph, Clos.centrality, Betw.centrality, knn.nd, otu.abs) {
  BET <- betweenness(curr.graph, directed = F, weights = E(curr.graph)$weight)
  DEG <- degree(curr.graph, loops = F, normalized = F)
  Module_group <- V(curr.graph)$sg
  Clos_centrality_nd <- Clos.centrality$res
  Betw_centrality_nd <- Betw.centrality$res
  Transitivity_nd <- transitivity(curr.graph, type = "local")
  knn_nd <- knn.nd
  SIZ <- rowSums(otu.abs)[V(curr.graph)$name]
  page_rank <- page.rank(curr.graph, weights = E(curr.graph)$weight)$vector

  node_topo_list <- data.frame(
    ID = names(SIZ), Size = SIZ, Degree = DEG, Betweenness = BET, page_rank = round(page_rank, 4), Module_group,
    Clos_centrality_nd = round(Clos_centrality_nd, 4), Betw_centrality_nd = round(Betw_centrality_nd, 4), Transitivity_nd = round(Transitivity_nd, 4),
    knn_nd = round(knn_nd, 4)
  )
  return(node_topo_list)
}


main <- function(conf) {
  if (conf != "") {
    source(conf)
  }
  input <- paste0(indir, "/", input)
  input <- readChar(input, file.info(input)$size)

  subntw <- "group"
  results <- unserialize(memDecompress(base64decode(input), "g"))
  if (class(results) == "character") {
    return(list(results))
  }
  meta <- results$meta

  rmt.sparcc <- results$rmt.sparcc
  otu.abs <- results$otu_abs
  graph.list <- ntw_graph_module(rmt.sparcc)

  curr.graph <- graph.list[["graph"]]
  pos.graph <- graph.list[["pos.graph"]]
  Clos.centrality <- graph.list[["clo"]]
  Betw.centrality <- graph.list[["betw"]]
  knn.nd <- graph.list[["knn"]]
  comm <- graph.list[["com"]]

  node.topo.list <- node_topo(curr.graph, Clos.centrality, Betw.centrality, knn.nd, otu.abs)

  ER_OTU.list <- rnd_ntw_graph(curr.graph)
  network.topo.list <- network_topo(curr.graph, Clos.centrality, Betw.centrality, knn.nd, comm, ER_OTU.list)

  subnetwork.topo.list <- subnetwork_topo(otu.abs, meta, subntw, curr.graph, pos.graph)
  write.table(network.topo.list,paste0(outdir,"/Network_topology_list.txt"),sep="\t",quote=F)
  write.table(subnetwork.topo.list,paste0(outdir,"/subNetwork_topology_list.txt"),sep="\t",quote=F)
  write.table(node.topo.list,paste0(outdir,"/Network_node_topology_list.txt"),sep="\t",quote=F)
  return(list(network.topo.list, subnetwork.topo.list, node.topo.list))
}

# argv <- commandArgs(TRUE)
# if (length(argv) == 1) {
#    results <- main(argv[1])
#    write.table(results[[1]], "example/output/network_topo_list.tsv", row.names = F, sep = "\t", quote = F)
#    write.table(results[[2]], "example/output/subnetwork_topo_list.tsv", row.names = F, sep = "\t", quote = F)
#    write.table(results[[3]], "example/output/node_topo_list.tsv", row.names = F, sep = "\t", quote = F)
# }
