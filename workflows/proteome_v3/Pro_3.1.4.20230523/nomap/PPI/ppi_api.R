library(igraph)
library(Rgraphviz)
library(RBGL)

args <- commandArgs(T)
path <- as.character(args[1])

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

gene_path <- paste0(path, "/ppi/PPI analysis by gene name")
if(!dir.exists(gene_path))
  dir.create(gene_path)

#读取数据
ID <- read.table(paste0(path,"/ppi/p2p_list.txt"),sep="\t",header = T,fill = T,stringsAsFactors = F,quote = "")
data <- read.table(paste0(path,"/ppi/string_interactions.tsv"),sep="\t",fill=T,stringsAsFactors = F)[-1,]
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
if(grepl('oneway',path) | grepl('twoway',path)){
  mycol <- "yellow"
}else{
  if(file.exists(paste0(path,"1.txt"))){
    print(paste0(path,"1.txt"))
    pro2ud <- read.table(paste0(path,"1.txt"),sep = "\t",header = T,fill = T,stringsAsFactors = F,quote = "")
    mycol <- node2color(pro2ud, data_pro, "p", gene2pro)
  }else{
    mycol <- "yellow" 
  }
}
V(data_pro)$frame.color <- "#5C5C5C"
V(data_pro)$shape <- "circle"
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
png(paste0(path,"/ppi/ppi.png"),width = 48,height = 25,units = "cm",res = 400)
par(mar=c(.1,.1,.1,.1))
print(length(d_pro))
if(length(d_pro)>=1000){
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
}else{
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
}
dev.off()
pdf(file=paste0(path,"/ppi/ppi.pdf"),width = 16, height=8)
par(mar=c(.1,.1,.1,.1))
if(length(d_pro)>=1000){
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
}else{
  plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
}
dev.off()
write.table(sort(igraph::degree(data_pro),decreasing = T), file = paste0(path,"/ppi/degree.txt"), sep="\t", col.names = FALSE, quote = FALSE)

#基因名绘图
singer <- data[,3:4]
data_gene <- graph.data.frame(singer)
#计算各个基因的颜色
if(grepl('oneway',path) | grepl('twoway',path)){
  mycol <- "yellow"
}else{
  if(file.exists(paste0(path,"1.txt"))){
    pro2ud <- read.table(paste0(path,"/1.txt"),sep = "\t",header = T,fill = T,stringsAsFactors = F,quote = "")
    mycol <- node2color(pro2ud,data_gene, "g", gene2pro)
  }else{
    mycol <- "yellow"
  }
}
V(data_gene)$frame.color <- "#5C5C5C"
V(data_gene)$shape <- "circle"
d_gene <- igraph::degree(data_gene)
V(data_gene)$size <- d_gene/max(d_gene)*4+3
V(data_gene)$label.cex <- 0.2
V(data_gene)$label.color <- "black"
V(data_gene)$edge.color <- "black"
V(data_gene)$color <- mycol
g <- igraph.to.graphNEL(data_gene)
all <- connectedComp(g)
component <- all[[1]]
mysubgraph<- subGraph(component, g) 
png(paste0(gene_path,"/ppi.png"),width = 48,height = 25,units = "cm",res = 400)
par(mar=c(.1,.1,.1,.1))
if(length(d_gene)>=1000){
  plot.igraph(data_gene,edge.arrow.size=0,layout=layout_with_kk)
}else{
  plot.igraph(data_gene,edge.arrow.size=0,layout=layout.fruchterman.reingold)
}
dev.off()
pdf(paste0(gene_path,"/ppi.pdf"),width = 16,height = 8)
par(mar=c(.1,.1,.1,.1))
if(length(d_gene)>=1000){
  plot.igraph(data_gene,edge.arrow.size=0,layout=layout_with_kk)
}else{
  plot.igraph(data_gene,edge.arrow.size=0,layout=layout.fruchterman.reingold)
}
dev.off()
write.table(sort(igraph::degree(data_gene),decreasing = T), file = paste0(gene_path,"/degree.txt"), sep="\t", col.names = FALSE, quote = FALSE)

######################################################################################
#############################pro_Module_ppi.png###########################################
######################################################################################
#############################pro_Module_ppi.png###########################################
if(length(d_pro)>=80){
  data1 <- graph.data.frame(interact,directed = F)
  data1 <- simplify(data1)
  cfg <- cluster_fast_greedy(data1)
  
  #判断module的个数，如果是大于8的用的绘图颜色是rainbow（自己定义的），如果小于等于8是categorical_pal（函数默认的）
  total.color <- rainbow(max(cfg$membership), alpha = 0.5)
  choose.module <- c()
  for (i in 1:max(cfg$membership)) {
    nodes <- V(data1)[cfg$membership == i]
    g1 <- induced_subgraph(data1, nodes)
    choose.module <- c(choose.module, length(V(g1)$name))
  }
  choose.module <- order(choose.module, decreasing = T)
  choose.module <- head(choose.module, 5)
  
  V(data1)$size <- 6
  V(data1)$label.cex <- 0.4
  V(data1)$label.color <- "black"
  V(data1)$edge.color <- "black"
  png(paste0(path,"/ppi/Module_ppi.png"),width = 48,height = 25,units = "cm",res = 400)
  par(mar=c(.1,.1,.1,.1))
  if(max(cfg$membership) > 8){
     plot(cfg, data1, palette = total.color)
  }else{
    plot(cfg, data1)
  }
  dev.off()
  pdf(paste0(path,"/ppi/Module_ppi.pdf"),width = 16,height = 8)
  par(mar=c(.1,.1,.1,.1))
  if(max(cfg$membership) > 8){
     plot(cfg, data1, palette = total.color)
  }else{
    plot(cfg, data1)
  }
  dev.off()
  
  #######################################################################################
  #############################Cluster_ppi.png###########################################
  data1 <- graph.data.frame(interact,directed = F)
  data1 <- simplify(data1)
  cfg <- cluster_fast_greedy(data1)
  
  num <- 1
  for(i in choose.module){
    nodes <- V(data1)[cfg$membership == i]
    V(data1)$size <- 6
    V(data1)$label.cex <- 0.4
    if(max(cfg$membership)>8){
      V(data1)$color <- total.color[i]
    }else{
      V(data1)$color <- categorical_pal(max(cfg$membership))[i]
    }
    V(data1)$label.color <- "black"
    V(data1)$edge.color <- "black"
    g1 <- induced_subgraph(data1, nodes)
    
    write.table(sort(V(g1)$name,decreasing = T), paste0(path,"/ppi/Cluster_",num,".txt"), sep="\t", row.names = F, col.names = FALSE, quote = FALSE)
    
    png(paste0(path,"/ppi/Cluster_",num,".png"),width = 48,height = 25,units = "cm",res = 400)
    par(mar=c(.1,.1,.1,.1))
    plot(g1, layout = layout.auto)
    dev.off()
    pdf(paste0(path,"/ppi/Cluster_",num,".pdf"),width = 16,height = 8)
    par(mar=c(.1,.1,.1,.1))
    plot(g1, layout = layout.auto)
    dev.off()
    num = num + 1
  }
}

######################################################################################
#############################gene_Module_ppi.png###########################################
if(length(d_gene)>=80){
  data1 <- graph.data.frame(singer,directed = F)
  data1 <- simplify(data1)
  cfg <- cluster_fast_greedy(data1)
  
  total.color <- rainbow(max(cfg$membership), alpha = 0.5)
  choose.module <- c()
  for (i in 1:max(cfg$membership)) {
    nodes <- V(data1)[cfg$membership == i]
    g1 <- induced_subgraph(data1, nodes)
    choose.module <- c(choose.module, length(V(g1)$name))
  }
  choose.module <- order(choose.module, decreasing = T)
  choose.module <- head(choose.module, 5)
  
  V(data1)$size <- 6
  V(data1)$label.cex <- 0.4
  V(data1)$label.color <- "black"
  V(data1)$edge.color <- "black"
  png(paste0(gene_path,"/Module_ppi.png"),width = 48,height = 25,units = "cm",res = 400)
  par(mar=c(.1,.1,.1,.1))
  if(max(cfg$membership) > 8){
    plot(cfg, data1, palette = total.color)
  }else{
    plot(cfg, data1)
  }
  dev.off()
  pdf(paste0(gene_path,"/Module_ppi.pdf"),width = 16,height = 8)
  par(mar=c(.1,.1,.1,.1))
  if(max(cfg$membership) > 8){
    plot(cfg, data1, palette = total.color)
  }else{
    plot(cfg, data1)
  }
  dev.off()
  
  #######################################################################################
  #############################Cluster_ppi.png###########################################
  data1 <- graph.data.frame(singer,directed = F)
  data1 <- simplify(data1)
  cfg <- cluster_fast_greedy(data1)

  num <- 1
  for(i in choose.module){
    nodes <- V(data1)[cfg$membership == i]
    V(data1)$size <- 6
    V(data1)$label.cex <- 0.4
    if(max(cfg$membership)>8){
      V(data1)$color <- total.color[i]
    }else{
      V(data1)$color <- categorical_pal(max(cfg$membership))[i]
    }
    V(data1)$label.color <- "black"
    V(data1)$edge.color <- "black"
    g1 <- induced_subgraph(data1, nodes)
    
    png(paste0(gene_path,"/Cluster_",num,".png"),width = 48,height = 25,units = "cm",res = 400)
    par(mar=c(.1,.1,.1,.1))
    plot(g1, layout = layout.auto)
    dev.off()
    pdf(paste0(gene_path,"/Cluster_",num,".pdf"),width = 16,height = 8)
    par(mar=c(.1,.1,.1,.1))
    plot(g1, layout = layout.auto)
    dev.off()
    num = num + 1
  }
}

