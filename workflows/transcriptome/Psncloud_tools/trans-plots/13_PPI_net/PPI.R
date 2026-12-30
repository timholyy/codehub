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
#  data=data[-c(1),]
  count=dim(data)[2]
  if(count>3){
     colnames(data)=c("gene_id","Regulation","Type","Degree")
  }else{
     colnames(data)=c("gene_id","Regulation","Type")
  }
  
  #data=data[,c(1,2)]
#  head(data)
  return(data)
}

FILE_P<-function(file){
  data=read.table(file,head=T,colClasses = "character",sep="\t",comment.char = "")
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
argv <- commandArgs(TRUE)
conf=argv[1]

main = function(conf){
    if(conf != ""){
    source(conf)
    pair_file=netfile
    vertex_file=attfile
    gene_Type=Type
    label_size=label_size
    label_color=label_color
    edge_color=edge_color
    layouttype=layouttype
    Upcol=Upcol
    Downcol=Downcol
    Nodiffcol=Nodiffcol
    mRNAshape=mRNAshape
    miRNAshape=miRNAshape
    CircRNAshape=CircRNAshape
    LncRNAshape=LncRNAshape
    nodesize=nodesize
    lengend=lengend
    outdir=outdir
    nodes_label=nodes_label
}else{
    pair_file="network.txt"
    vertex_file="attributes.txt"
    gene_Type="DESeq"
    label_size="10"
    label_color="black"
    edge_color="#F0E1E1FF"
    layouttype="graphopt"
    Upcol="red"
    Downcol="green"
    Nodiffcol="yellow"
    mRNAshape="circle"
    miRNAshape="rectangle"
    LncRNAshape="square"
    CircRNAshape="crectangle"
    nodesize="1"
    lengend="yes"
    outdir="./"
    nodes_label="yes"
 }

library(igraph)

# read data
edge=FILE_P(pair_file)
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
  col_circRNA=colorRampPalette(c(Downcol,Nodiffcol,Upcol))(n)
  col_mRNA = colorRampPalette(c(Downcol,Nodiffcol,Upcol))(3)
  col_lncRNA = colorRampPalette(c(Downcol,Nodiffcol,Upcol))(3)
  #col_lncRNA = cm.colors(n)
  col_miRNA = colorRampPalette(c(Downcol,Nodiffcol,Upcol))(n)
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

shape=c(LncRNAshape,CircRNAshape,miRNAshape,mRNAshape)
{
  names(shape)=c("lncRNA","circRNA","miRNA","mRNA")
  #shapes()
  #[1] "circle"     "crectangle" "csquare"    "none"       "pie"        "raster"     "rectangle" 
  #[8] "sphere"     "square"     "vrectangle"
  # crectangle rectangle, square vrectangle��
  # csquare ��
}
{
  pdf=paste(outdir,"network.pdf",sep="")
  png=paste(outdir,"network.png",sep="")
  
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

  label_size = as.numeric(label_size)
  label_size = 100/label_size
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
    V(g)[n]$label.cex=(vertex_single[n,"degreescale"])/label_size
    V(g)[n]$shape=shape[vertex_single[n,"Type"]]
    
  }
  V(g)$label.color <- label_color
  E(g)$width<- 1
  E(g)$lty<- 1
  E(g)$color<- edge_color

  pdf(pdf,width=7,height=7)
  par(mai=c(2,0.1,0.1,0.1))
  set.seed(20)
#  plot(g)
if(layouttype %in% c("dh","fr","gem","graphopt","kk","lgl","mds","sugiyama")){
    layoutpick=paste("layout_with",layouttype,sep="_")
}else if (layouttype %in% c("star","tree")) {
   layoutpick=paste("layout_as",layouttype,sep="_")
}else if (layouttype %in% c("grid","sphere")) {
   layoutpick=paste("layout_on",layouttype,sep="_")
}else if (layouttype %in% c("nicely","randomly")) {
   layoutpick=paste("layout",layouttype,sep="_")
}else {
   layoutpick=paste("layout_in",layouttype,sep="_")
}
  layoutpick = get(layoutpick)

nodesize = as.numeric(nodesize)
#  if(number>6){
#    plot(g,layout=layoutpick)
#  } else {
if(nodes_label == "yes"){
    plot(g,vertex.size=nodesize,layout=layoutpick)
}else{
    plot(g,vertex.size=nodesize,layout=layoutpick,vertex.label = NA)
}
#  }
if(lengend =="yes"){
  if(vertex_file != "." ){
     Type=levels(as.factor(vertex_single[,"Type"]))
       xsite=c(0,0.3,0.6,0.9)
  ysite=-1.1
  names(xsite)=Type
  cex=0.7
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
}
  dev.off()
  
  png(png,width=480*1.5,height=480*1.5)
  par(mai=c(2,0.1,0.1,0.1))
  set.seed(20)
#  plot(g)
#  if(number>6){
#    plot(g,layout=layoutpick)
#  } else {
    plot(g,vertex.size=nodesize,layout=layoutpick)
#  }
if(lengend == "yes"){
  if(vertex_file != "."){
        Type=levels(as.factor(vertex_single[,"Type"]))
       xsite=c(0,0.3,0.6,0.9)
  ysite=-1.1
  names(xsite)=Type
  cex=0.7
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
}
  dev.off()
}
}

#system.time(ec <- edge.betweenness.community(g))
#print(modularity(ec))
#plot(ec, g)
main(conf)

