library(igraph)
library(RBGL)
library(Rgraphviz)

args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)

UPDW <- read.table("../1.txt",sep="\t",header = T,fill = T,stringsAsFactors = F,quote = "\"")
UP <- subset(UPDW,UPDW[,3]>1)
DW <- subset(UPDW,UPDW[,3]<1)
color <- c(rep("Tomato",nrow(UP)),rep("LawnGreen",nrow(DW)))
names(color) <- c(UP[,1],DW[,1])
ID <- read.table("p2p_list.txt",sep="\t",header = T,fill = T,stringsAsFactors = F,quote = "\"")
Pro <- ID$Protein
names(Pro) <- ID$STRING.protein

data <- read.table("string_interactions.tsv",sep="\t",stringsAsFactors = F)
singer <- data[,1:2]
singer$V1 <- Pro[singer$V1]
singer$V2 <- Pro[singer$V2]

data1 <- graph.data.frame(singer)

g <- igraph.to.graphNEL(data1)
all <- connectedComp(g)

#for(i in 1:length(all)){
component <- unlist(all)
mysubgraph<- subGraph(component, g) 
subnw <- igraph.from.graphNEL(mysubgraph)

V(subnw)$frame.color <- NA
V(subnw)$shape <- "circle"
V(subnw)$color <- color[component]
V(subnw)$size <- 4
V(subnw)$label.cex <- 0.3
V(subnw)$label.color <- "black"
V(subnw)$edge.color <- "black"

png(paste0("ppi.png"),width = 48,height = 25,units = "cm",res = 400)
par(mar=c(.1,.1,.1,.1))
plot.igraph(subnw,edge.arrow.size=0,
            layout=layout.fruchterman.reingold)

dev.off()

write.table(sort(igraph::degree(data1),decreasing = T), file = "degree.txt", sep="\t", col.names = FALSE, quote = FALSE)

######################################################################################
#############################Module_ppi.png###########################################
data1 <- graph.data.frame(singer,directed = F)
cfg <- cluster_fast_greedy(data1)
V(data1)$size <- 6
V(data1)$label.cex <- 0.4
V(data1)$label.color <- "black"
V(data1)$edge.color <- "black"
png(paste0("Module_ppi.png"),width = 48,height = 25,units = "cm",res = 400)
par(mar=c(.1,.1,.1,.1))
plot(cfg, data1)

dev.off()

######################################################################################
############################Cluster_ppi.png###########################################
data1 <- graph.data.frame(singer,directed = F)
cfg <- cluster_fast_greedy(data1)


#for(i in 1:length(cfg)){
for(i in 1:5){
  nodes <- V(data1)[cfg$membership == i]
  V(data1)$size <- 6
  V(data1)$label.cex <- 0.4
  V(data1)$color <- "Yellow"
  V(data1)$label.color <- "black"
  V(data1)$edge.color <- "black"
  g1 <- induced_subgraph(data1, nodes)
  
  write.table(sort(V(g1)$name,decreasing = T), paste0("Cluster_",i,".txt"), sep="\t", row.names = F, col.names = FALSE, quote = FALSE)
  
  png(paste0("Cluster_",i,".png"),width = 48,height = 25,units = "cm",res = 400)
  par(mar=c(.1,.1,.1,.1))
  plot(g1, layout = layout.auto)
  
  
  
  dev.off()
}

