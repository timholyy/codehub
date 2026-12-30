#!/YZGROUP/personalbio/transcriptome/software/R-3.4.2-1/bin/Rscript
library(optparse)

option_list <- list(
  make_option(c("-P", "--pair"), help="contain column:node1,node2"),
  make_option(c("-V", "--vertex"), help="contain column:gene_id, Regulation( up,down,-,nodiff) and Type(miRNA,mRNA,lncRNA or circRNA), default %default", default="."),
  make_option(c("-T", "--Type"), help="DESeq(based-on DESeq list) or all(correlation)",default="all"),
  make_option(c("-O", "--outprefix"), help="percet for barplot in the graph, default %default",default="out")
)

opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

if(is.null(opt$pair)){
  print_help(opt_parser);
  stop("must give -P/--pair", call.=FALSE)
}


pair_file=opt$pair
vertex_file=opt$vertex
outdir=opt$outprefix
gene_Type=opt$Type

#setwd("C:/Users/lenovo/Desktop")
#pair_file="miRNA_lncRNA_target2"
#vertex_file="A_vs_B.regulation"
#gene_Type="DESeq"
#outdir="A_vs_B.lncRNA_miRNA"

#setwd("C:/Users/lenovo/Desktop")
#pair_file="out2"
#vertex_file="node"
#gene_Type="all"
#outdir="out"

legend_add<-function(Type=levels(as.factor(vertex_single[,"Type"])),gene_Type=all,cex=0.7){
  # Type=levels(as.factor(vertex_single[,"Type"]))
  # cex=0.7
  xsite=c(0,0.3,0.6,0.9)
  ysite=-1.1
  names(xsite)=Type
  
  if(length(which(Type=="miRNA"))>0){
    if(gene_Type =="DESeq"){
     legend(xsite["miRNA"],ysite, names(col[["miRNA"]])[c(1,3,4)], title="miRNA",col = col[["miRNA"]][c(1,3,4)],
           text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
           box.lty=0)
    }else{
      legend(xsite["miRNA"],ysite, names(col[["miRNA"]])[c(5)], col = col[["miRNA"]][5],
             text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
             box.lty=0)
    }
  }
  if(length(which(Type=="lncRNA"))>0){
    if(gene_Type =="DESeq"){
      legend(xsite["lncRNA"],ysite, names(col[["lncRNA"]][c(1,3,4)]), title="lncRNA",col = col[["lncRNA"]][c(1,3,4)],
           text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
           box.lty=0)
    }else{
      legend(xsite["lncRNA"],ysite, names(col[["lncRNA"]][c(5)]),col = col[["lncRNA"]][5],
             text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
             box.lty=0)
    }
  }
  if(length(which(Type=="circRNA"))>0){
    if(gene_Type =="DESeq"){
      legend(xsite["circRNA"],ysite, names(col[["circRNA"]])[c(1,3,4)], title="circRNA",col = col[["circRNA"]][c(1,3,4)],
           text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
           box.lty=0)
    }else{
      legend(xsite["circRNA"],ysite, names(col[["circRNA"]])[c(5)], col = col[["circRNA"]][c(5)],
             text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
             box.lty=0)
    }
  }
  if(length(which(Type=="mRNA"))>0){
    if(gene_Type =="DESeq"){
      legend(xsite["mRNA"],ysite, names(col[["mRNA"]])[c(1,3,4)], title="mRNA",col = col[["mRNA"]][c(1,3,4)],
           text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
           box.lty=0)
    }else{
      legend(xsite["mRNA"],ysite, names(col[["mRNA"]])[c(5)], col = col[["mRNA"]][c(5)],
             text.col = "black", lty = c(-1, -1, -1), pch = c(16, 16, 16),cex=cex,
             box.lty=0)
    }
  }
}


FILE<-function(file){
  #file=pair_file
  data=read.table(file,head=T,colClasses = "character",sep="\t",comment.char = "")
  #data=data[,c(1,2)]
  #head(data)
  return(data)
}
FILES<-function(files,group) {
  # files="lncRNA_regulation,miRNA_regulation"
  regulation=list()
  for (file in unlist(strsplit(files,","))){
    # file="lncRNA_regulation"
    data=read.table(file,head=T,colClasses = "character",sep="\t",quote="\"")
    head(data)
    for(cn in colnames(data)){
      # cn="A_vs_B_de"
      if(paste(group,"_de",sep="")==cn){
        sample=sub("_de","",cn)
        tmp=data[,c("gene_id",cn,paste(sample,"_log2fc",sep=""))]
        if(grepl("lncRNA",file)){
          tmp$Type="lncRNA"
        }
        if(grepl("miRNA",file)){
          tmp$Type="miRNA"
        }
        if(grepl("mRNA",file)){
          tmp$Type="mRNA"
        }
        if(grepl("circRNA",file)){
          tmp$Type="circRNA"
        }
        regulation[[sample]]=rbind(regulation[[sample]],tmp)
      }
    }
  }
  return(regulation)
}
DEGREE<-function(list,pair){
  #list=vertex_single[,1]
  #pair=edge
  head(list,n=2)
  head(pair,n=2)
  degree=c()
  for(node in list){
    degree_single=length(union(pair[pair[,1]==node,2], pair[pair[,2]==node,1]))
    degree[node]=degree_single
  }
  return(degree)
}
library(igraph)

# read data
edge=FILE(pair_file)
edge=edge[,c(1,2)]
number=dim(edge)[1]
if(vertex_file != "."){
  vertex=FILE(vertex_file)
  head(vertex[[1]],n=2)
}

head(edge,n=2)

col=list()
{
  #col=c("green","red","yellow")
  #names(col)=c("down","up","-")
  n=3
  col_circRNA=colorRampPalette(c(rgb(104/255,163/255,192/255),rgb(209/255,226/255,235/255),rgb(255/255,176/255,137/255)))(n)
  col_mRNA = colorRampPalette(c("green", rgb(220/255,240/255,200/255), "red"))(3)
  col_lncRNA = colorRampPalette(c("#80FFFFFF", rgb(240/255,220/255,230/255), "#FF80FFFF"))(3)
  #col_lncRNA = cm.colors(n)
  col_miRNA = colorRampPalette(c("blue", "orange"))(n)
  col[["circRNA"]][c("down","-","up")]=col_circRNA
  col[["mRNA"]][c("down","-","up")]=col_mRNA
  col[["lncRNA"]][c("down","-","up")]=col_lncRNA
  col[["miRNA"]][c("down","-","up")]=col_miRNA
  
  col[["circRNA"]][c("nodiff")]=col_circRNA[2]
  col[["mRNA"]][c("nodiff")]=col_mRNA[2]
  col[["lncRNA"]][c("nodiff")]=col_lncRNA[2]
  col[["miRNA"]][c("nodiff")]=col_miRNA[2]
  
  col[["circRNA"]][c("circRNA")]="pink"
  col[["mRNA"]][c("mRNA")]="red"
  col[["lncRNA"]][c("lncRNA")]=col_circRNA[1]
  col[["miRNA"]][c("miRNA")]=col_miRNA[3]
  
}

shape=c("sphere","sphere","sphere","sphere")
{
  names(shape)=c("lncRNA","circRNA","miRNA","mRNA")
  #shapes()
  #[1] "circle"     "crectangle" "csquare"    "none"       "pie"        "raster"     "rectangle" 
  #[8] "sphere"     "square"     "vrectangle"
  # crectangle rectangle, square vrectangle³¤
  # csquare ·½
}
{
  pdf=paste(outdir,".network.pdf",sep="")
  png=paste(outdir,".network.png",sep="")
  
  # get attributs for pair
  gene_list=union(edge[,1],edge[,2])
  vertices=data.frame(id = gene_list, name = gene_list)
  vertex_single=data.frame(Node=vertices)
  rownames(vertex_single)=vertex_single[,1]
  if(vertex_file != "."){
    vertex_single=vertex
    rownames(vertex_single)=vertex_single[,1]
    vertex_single=vertex_single[gene_list,]
  }
  vertices=data.frame(id = vertex_single[,1], name = vertex_single[,1])
  vertex_single$degree=DEGREE(vertex_single[,1],edge)
  vertex_single$degreescale=scale(DEGREE(vertex_single[,1],edge))+3
  head(vertex_single,n=2)
  head(edge,n=2)
  g=graph.data.frame(d=edge,direct=F,vertices=vertices)
  
  
  
  V(g)$deg=3 #angle,
  V(g)$frame.color <- NA

  
  for(n in rownames(vertex_single)){
    V(g)[n]$size=(vertex_single[n,"degreescale"])
    cname=colnames(vertex_single)
    if(length(which(cname=="Type"))>0){
      if(gene_Type=="DESeq"){
        if(length(which(cname=="Regulation"))>0){
          V(g)[n]$color=col[[vertex_single[n,"Type"]]][vertex_single[n,"Regulation"]]
        }else{
          stop("[ERROR] please add Reguation column for --vertex\n")
        }
      }
      if(gene_Type=="all"){
        V(g)[n]$color=col[[vertex_single[n,"Type"]]][vertex_single[n,"Type"]]
      }
    }
    V(g)[n]$label.cex=(vertex_single[n,"degreescale"])/10
    V(g)[n]$shape=shape[vertex_single[n,"Type"]]
    
  }
  V(g)$label.color <- rgb(100/255,100/255,50/255,1)
  E(g)$width<- 1
  E(g)$lty<- 1
  E(g)$color<- rgb(240/255,225/255,225/255,1)
  
  pdf(pdf,width=7,height=7)
  par(mai=c(2,0.1,0.1,0.1))
  set.seed(20)
#  plot(g)
  if(number>6){
    plot(g)
  } else {
    plot(g,vertex.size=10,layout=layout.auto)
  }

  if(vertex_file != "."){
    legend_add(levels(as.factor(vertex_single[,"Type"])),gene_Type=gene_Type,cex=0.7)
  }

  dev.off()
  
  png(png,width=480*1.5,height=480*1.5)
  par(mai=c(2,0.1,0.1,0.1))
  set.seed(20)
#  plot(g)
  if(number>6){
    plot(g)
  } else {
    plot(g,vertex.size=10,layout=layout.auto)
  }

  if(vertex_file != "."){
    legend_add(levels(as.factor(vertex_single[,"Type"])),gene_Type=gene_Type,cex=0.7)
  }
  dev.off()
}

#system.time(ec <- edge.betweenness.community(g))
#print(modularity(ec))
#plot(ec, g)


