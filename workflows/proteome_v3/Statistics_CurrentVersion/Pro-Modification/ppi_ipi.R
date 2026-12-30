library(igraph)
library(Rgraphviz)
library(RBGL)
library(openxlsx)
library(stringr)
library(dplyr)
library(plyr)

args <- commandArgs(T)
path0 <- as.character(args[1])
setwd(path0)
groupvs <- read.table(str_c(path0, "/groupvs.txt"))
groupvs <- groupvs$V1
print(length(groupvs))
for ( i in 1:length(groupvs)){
path <- paste0(path0,"/",groupvs[i])#as.character(args[1])
setwd(path)
#各个节点的颜色的计算函数
node2color <- function(pro2ud, x, pg, gene2pro){
  pro2ud[,ncol(pro2ud)-1][which(pro2ud[,ncol(pro2ud)-1]=="up")] <- 1
  pro2ud[,ncol(pro2ud)-1][which(pro2ud[,ncol(pro2ud)-1]=="down")] <- 0
  uplist <- pro2ud[pro2ud[,ncol(pro2ud)-1]>=1,1]
  uplist <- uplist[!duplicated(uplist)]
  downlist <- pro2ud[pro2ud[,ncol(pro2ud)-1]<1,1]
  downlist <- downlist[!duplicated(downlist)]
  udlist <- intersect(uplist,downlist)
  if(length(udlist)!=0){
    uplist <- setdiff(uplist,udlist)
    downlist <- setdiff(downlist,udlist)
    nodecol <- data.frame(pro=c(uplist,downlist,udlist),col=c(rep("#F08080",length(uplist)),rep("#7B68EE",length(downlist)),rep("grey",length(udlist))),stringsAsFactors = F)
  }else{
    nodecol <- data.frame(pro=c(uplist,downlist),col=c(rep("#F08080",length(uplist)),rep("#7B68EE",length(downlist))),stringsAsFactors = F)
  }
  rownames(nodecol) <- nodecol[,1]
  mycol <- c()
  if(pg == "p"){
    change2pro <- V(x)$name
  }else{
    change2pro <- gene2pro[V(x)$name,2]
  }
  for (i in 1:length(change2pro)) {
    if(grepl(";",change2pro[i])){
      a <- strsplit(change2pro[i],";")[[1]]
      mycol <- c(mycol, ifelse(length(levels(factor(nodecol[a,2])))>1, "grey", levels(factor(nodecol[a,2]))[1]))
    }else{
      mycol <- c(mycol, nodecol[change2pro[i],2])
    }
  }
  return(mycol)
}
mytriangle <- function(coords, v=NULL, params) {
  vertex.color <- params("vertex", "color")
  if (length(vertex.color) != 1 && !is.null(v)) {
    vertex.color <- vertex.color[v]
  }
  vertex.size <- 1/200 * params("vertex", "size")
  if (length(vertex.size) != 1 && !is.null(v)) {
    vertex.size <- vertex.size[v]
  }
  
  symbols(x=coords[,1], y=coords[,2], bg=vertex.color,
          stars=cbind(vertex.size, vertex.size, vertex.size),
          add=TRUE, inches=FALSE)
}
# clips as a circle
add_shape("triangle", clip=shapes("circle")$clip,
          plot=mytriangle)
#gene_path <- paste0(path, "/ppi/PPI analysis by gene name")
#if(!dir.exists(gene_path))
#  dir.create(gene_path)

#读取数据
ID <- read.table(paste0(path,"/PPI/p2p_list.txt"),sep="\t",header = T,fill = T,stringsAsFactors = F,quote = "")
data <- read.table(paste0(path,"/PPI/StringInteractionsData.tsv"),sep="\t",fill=T,stringsAsFactors = F)[-1,]
if(nrow(data) == 0){
  write.table("该比较组无蛋白互作网络信息", file = paste0(path,"/ppi/备注.txt"), sep="\t", col.names = FALSE, row.names = FALSE,quote = FALSE)
  stop("no intact informations")
}

#基因变蛋白
gene2pro <- plyr::ddply(ID, "preferredName", function(x){
  paste0(paste0(x[,1]), collapse = ";")
})
rownames(gene2pro) <- gene2pro[,1]

#蛋白名绘图
interact <- data[,3:4]
interact$V3 <- gene2pro[interact[,1],2]
interact$V4 <- gene2pro[interact[,2],2]
data_pro <- graph.data.frame(interact)

#计算各个蛋白的颜色
if(grepl('oneway',path0) | grepl('twoway',path0)){
  mycol <- "yellow"
}else{
  if(file.exists(paste0(path,"/PPI/ppdata.xlsx"))){
    print(paste0(path,"/PPI/ppdata.xlsx"))
    pro2ud <- read.xlsx(paste0(path,"/PPI/ppdata.xlsx"),sheet = 1)
    mycol <- pro2ud$color
    myshape <- str_replace_all(pro2ud$shape, "rectangle", "square")
  }else{
    mycol <- "yellow" 
  }
}
V(data_pro)$frame.color <- "#5C5C5C"
V(data_pro)$shape <- myshape
d_pro <- igraph::degree(data_pro)
V(data_pro)$size <- d_pro/max(d_pro)*4+3
V(data_pro)$label.cex <- 0.2
V(data_pro)$label.color <- "black"
V(data_pro)$edge.color <- "black"
V(data_pro)$color <- mycol
g <- igraph.to.graphNEL(data_pro)
all <- connectedComp(g)
component <- all[[1]]
mysubgraph<- subGraph(component, g) 
png(paste0(path,"/PPI/ppi.png"),width = 48,height = 25,units = "cm",res = 400)
par(mar=c(.1,.1,.1,.1))
print(length(d_pro))
if(length(d_pro)>=1000){
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
}else{
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
}
dev.off()
pdf(file=paste0(path,"/PPI/ppi.pdf"),width = 16, height=8)
par(mar=c(.1,.1,.1,.1))
if(length(d_pro)>=1000){
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
}else{
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
}
dev.off()
write.table(sort(igraph::degree(data_pro),decreasing = T), file = paste0(path,"/PPI/degree.txt"), sep="\t", col.names = FALSE, quote = FALSE)
}
