#!/usr/bin/env Rscript
set.seed(666)
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(ape)))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(RColorBrewer)))

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  prefix <- "pcoa"
  input <- "taxa_table_species_RC.tsv"
  df <- fread(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  df$taxonomy <- NULL
  df <- df[, -1]
  otu_df <- as.data.frame(rrarefy(t(df), floor((min(colSums(df))) * 0.95)))
  if (method == "bray_curtis") {
    dist <- vegdist(otu_df, method = "bray") %>% as.matrix()
  } else {
    dist <- vegdist(otu_df, method = "jaccard") %>% as.matrix()
  }
  map_d <- read.table(path_join(mapdir, map), check.names = F, sep = "\t", skip = 1, colClasses = 'character')
  sub_dist <<- dist[as.vector(map_d$V1), as.vector(map_d$V1)]
  rownames(sub_dist) <- map_d$V2
  colnames(sub_dist) <- map_d$V2
  pcoa <- pcoa(dist, correction="lingoes",rn=rownames(dist))
  if(pcoa$correction[2]==1){name_eig="Relative_eig";axis.1=pcoa$vectors[,1];axis.2=pcoa$vectors[, 2];axis.3=pcoa$vectors[, 3];rn=map_d[rownames(pcoa$vectors),3]};
  if(pcoa$correction[2]==2){name_eig="Rel_corr_eig";axis.1=pcoa$vectors.cor[,1];axis.2=pcoa$vectors.cor[, 2];axis.3=pcoa$vectors.cor[, 3];rn=map_d[rownames(pcoa$vectors.cor),3]};
  Group=map_d$V3
  Group=factor(as.character(map_d$V3),levels=unique(map_d$V3))
  if (length(levels(factor(Group)))> 20){
  col=rep(c("magenta4","tomato2","darkolivegreen1","royalblue1","firebrick1","palegoldenrod","grey30",           
         "hotpink", "goldenrod4","forestgreen","thistle1","cyan2","maroon4","aquamarine","yellow",
         "grey60","darkred","lightpink","peru","lawngreen","indianred3","mediumseagreen","mediumorchid3",
         "orangered","chocolate2","slateblue","grey80","deepskyblue2","green","gray10"),t=100)[1:length(levels(factor(Group)))] 
  }else{
  col=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(Group)))]    #Insufficient color
  }
  #col=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#001290", "#2E293F", "#9F838A", "#9F6271", "#607C75", "#207E86", "#FF7063", "#F37EA4", "#BF7100", "#000000")[1:length(levels(factor(Group)))]
  shapes=c(15,16,17,18,25)
  if (length(levels(factor(Group)))<6) {
    shape=shapes[1:length(levels(factor(Group)))]
  }else{
    shape=rep(shapes[2],t=length(levels(factor(Group))))
  }
  
  plot.data <- data.frame(Axis.1=axis.1, Axis.2=axis.2,Axis.3=axis.3,Group=Group)
  plot.var_explained <- round(100*pcoa$values[1:3, name_eig]/sum(pcoa$values[, name_eig]), digits=1);
  plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), ]);
  plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2)));
  plot.df <- merge(plot.data, plot.centroids, by="Group");
  plot.hulls$Group=factor(as.character(plot.hulls$Group),levels=unique(map_d$V3))
  plot.df$Group=factor(as.character(plot.df$Group),levels=unique(map_d$V3))
  plot.data$Group=factor(as.character(plot.data$Group),levels=unique(map_d$V3))
  
  A=max(plot.data$Axis.1)-min(plot.data$Axis.1)
  B=max(plot.data$Axis.2)-min(plot.data$Axis.2)
  #Make plot
  q1 <- ggplot(data = plot.df, aes_string(x="Axis.1", y="Axis.2")) +
    geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
    #stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group),size=0.6,linetype=2,geom = "polygon") +
    geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
    geom_point(aes(color = Group,fill = Group,shape=Group),size=2.5)+
  #  geom_point(aes(x=V1,y=V2,color = Group,fill = Group),shape=14,size=1.5)+       #plot.centroids
    theme_bw()+
    xlab(paste("Axis 1 [", plot.var_explained[1], "%]", sep="")) +
    ylab(paste("Axis 2 [", plot.var_explained[2], "%]", sep="")) +
    theme(axis.text.x=element_text(color = "black",size = 10),
          axis.text.y=element_text(color = "black", size = 10),
          axis.title.x=element_text(color = "black",size = 12),
          axis.title.y=element_text(color = "black", size = 12),
          axis.ticks.length = unit(.1, "cm"),
          axis.ticks=element_line(color="black"),
          panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          legend.justification = c(0.5,0.5),
          legend.position="right",
          legend.text=element_text(face="plain",size=12),
          legend.title = element_text(face="plain",size=12),
          legend.key.width=unit(0.5,'cm'),legend.key.height=unit(0.5,'cm'),
          plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"),
          strip.text = element_text(face = "bold")
    )+ 
    scale_x_continuous()+ # expand =c(0.05,0.05))+
    scale_y_continuous()+ # expand =c(0.05,0.05))+
    scale_color_manual(values=col)+
    scale_fill_manual(values=col)+
    scale_shape_manual(values=shape)
  
  xmin=min(plot.data$Axis.1)
  xmax=max(plot.data$Axis.1)
  ymin=min(plot.data$Axis.2)
  ymax=max(plot.data$Axis.2)
  if (((xmax-xmin)/(ymax-ymin) < 10 && (xmax-xmin)/(ymax-ymin) > 1) | ((xmax-xmin)/(ymax-ymin)<1 && (xmax-xmin)/(ymax-ymin) > 0.1)) {
  if (xmin < ymin & xmax < ymax ){
   q1 =q1+ coord_fixed(1,xlim=c(xmin-abs(xmax-ymax)/2,xmax+abs(xmax-ymax)/2),ylim=c(ymin-abs(xmin-ymin)/2,ymax+abs(xmin-ymin)/2),expand =T)
  }
  if (xmin > ymin & xmax < ymax ){
    q1 =q1+coord_fixed(1,xlim=c(xmin-abs(ymax-ymin-xmax+xmin)/2,xmax+abs(ymax-ymin-xmax+xmin)/2),ylim=c(ymin,ymax),expand =T)
  }
  if (xmin < ymin & xmax > ymax ){
    q1 =q1+coord_fixed(1,xlim=c(xmin,xmax),ylim=c(ymin-abs(ymax-ymin-xmax+xmin)/2,ymax+abs(ymax-ymin-xmax+xmin)/2),expand =T)
  }
  if (xmin > ymin & xmax > ymax ){
    q1 =q1+coord_fixed(1,xlim=c(xmin-abs(xmin-ymin)/2,xmax+abs(xmin-ymin)/2),ylim=c(ymin-abs(xmax-ymax)/2,ymax+abs(xmax-ymax)/2),expand =T)
  }
  }
  
  q2 <- ggplot(data = plot.df, aes_string(x="Axis.1", y="Axis.2")) +
    geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
    stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group,fill=Group),size=0.6,linetype=2, geom = "polygon") +
    geom_point(aes(color = Group,fill = Group,shape=Group),size=2.5)+
  #  geom_point(aes(x=V1,y=V2,color = Group,fill = Group),shape=14,size=1.5)+       #plot.centroids
    #geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
    theme_bw()+
    xlab(paste("Axis 1 [", plot.var_explained[1], "%]", sep="")) +
    ylab(paste("Axis 2 [", plot.var_explained[2], "%]", sep="")) +
    theme(axis.text.x=element_text(color = "black",size = 10),
          axis.text.y=element_text(color = "black", size = 10),
          axis.title.x=element_text(color = "black",size = 12),
          axis.title.y=element_text(color = "black", size = 12),
          axis.ticks.length = unit(.1, "cm"),
          axis.ticks=element_line(color="black"),
          panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          legend.justification = c(0.5,0.5),
          legend.position="right",
          legend.text=element_text(face="plain",size=12),
          legend.title = element_text(face="plain",size=12),
          legend.key.width=unit(0.5,'cm'),legend.key.height=unit(0.5,'cm'),
          plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"),
          strip.text = element_text(face = "bold")
    )+ 
    scale_x_continuous()+ # expand =c(0.05,0.05))+
    scale_y_continuous()+ # expand =c(0.05,0.05))+
    scale_color_manual(values=col)+
    scale_fill_manual(values=col)+
    scale_shape_manual(values=shape)
  #  coord_fixed(1,xlim=c(min(plot.data$Axis.1,plot.data$Axis.2),max(plot.data$Axis.1,plot.data$Axis.2)),ylim=c(min(plot.data$Axis.1,plot.data$Axis.2),max(plot.data$Axis.1,plot.data$Axis.2)),expand =T)
  if (((xmax-xmin)/(ymax-ymin) < 10 && (xmax-xmin)/(ymax-ymin) > 1) | ((xmax-xmin)/(ymax-ymin)<1 && (xmax-xmin)/(ymax-ymin) > 0.1)) {
  if (xmin < ymin & xmax < ymax ){
   q2 =q2+ coord_fixed(1,xlim=c(xmin-abs(xmax-ymax)/2,xmax+abs(xmax-ymax)/2),ylim=c(ymin-abs(xmin-ymin)/2,ymax+abs(xmin-ymin)/2),expand =T)
  }
  if (xmin > ymin & xmax < ymax ){
    q2 =q2+coord_fixed(1,xlim=c(xmin-abs(ymax-ymin-xmax+xmin)/2,xmax+abs(ymax-ymin-xmax+xmin)/2),ylim=c(ymin,ymax),expand =T)
  }
  if (xmin < ymin & xmax > ymax ){
    q2 =q2+coord_fixed(1,xlim=c(xmin,xmax),ylim=c(ymin-abs(ymax-ymin-xmax+xmin)/2,ymax+abs(ymax-ymin-xmax+xmin)/2),expand =T)
  }
  if (xmin > ymin & xmax > ymax ){
    q2 =q2+coord_fixed(1,xlim=c(xmin-abs(xmin-ymin)/2,xmax+abs(xmin-ymin)/2),ylim=c(ymin-abs(xmax-ymax)/2,ymax+abs(xmax-ymax)/2),expand =T)
  }
  }
  
  
  q3 <- ggplot(data = plot.data, aes_string(x="Axis.1", y="Axis.2")) +
    geom_point(aes(color = Group,fill = Group,shape=Group),size=3)+
    #geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
    theme_bw()+
    xlab(paste("Axis 1 [", plot.var_explained[1], "%]", sep="")) +
    ylab(paste("Axis 2 [", plot.var_explained[2], "%]", sep="")) +
    theme(axis.text.x=element_text(color = "black",size = 10),
          axis.text.y=element_text(color = "black", size = 10),
          axis.title.x=element_text(color = "black",size = 12),
          axis.title.y=element_text(color = "black", size = 12),
          axis.ticks.length = unit(.1, "cm"),
          axis.ticks=element_line(color="black"),
          panel.grid.major=element_blank(),
          panel.grid.minor=element_blank(),
          legend.justification = c(0.5,0.5),
          legend.position="right",
          legend.text=element_text(face="plain",size=12),
          legend.title = element_text(face="plain",size=12),
          legend.key.width=unit(0.5,'cm'),legend.key.height=unit(0.5,'cm'),
          plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"),
          strip.text = element_text(face = "bold")
    )+ 
    scale_x_continuous()+ # expand =c(0.05,0.05))+
    scale_y_continuous()+ # expand =c(0.05,0.05))+
    scale_color_manual(values=col)+
    scale_fill_manual(values=col)+
    scale_shape_manual(values=shape)+
    geom_vline(xintercept = 0,linetype=2)+
    geom_hline(yintercept = 0,linetype=2)
    #stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group),size=0.6,linetype=2) +
  #  coord_fixed(1,xlim=c(min(plot.data$Axis.1,plot.data$Axis.2),max(plot.data$Axis.1,plot.data$Axis.2)),ylim=c(min(plot.data$Axis.1,plot.data$Axis.2),max(plot.data$Axis.1,plot.data$Axis.2)),expand =T)
  if (((xmax-xmin)/(ymax-ymin) < 10 && (xmax-xmin)/(ymax-ymin) > 1) | ((xmax-xmin)/(ymax-ymin)<1 && (xmax-xmin)/(ymax-ymin) > 0.1)) {
  if (xmin < ymin & xmax < ymax ){
   q3 =q3+ coord_fixed(1,xlim=c(xmin-abs(xmax-ymax)/2,xmax+abs(xmax-ymax)/2),ylim=c(ymin-abs(xmin-ymin)/2,ymax+abs(xmin-ymin)/2),expand =T)
  }
  if (xmin > ymin & xmax < ymax ){
    q3 =q3+coord_fixed(1,xlim=c(xmin-abs(ymax-ymin-xmax+xmin)/2,xmax+abs(ymax-ymin-xmax+xmin)/2),ylim=c(ymin,ymax),expand =T)
  }
  if (xmin < ymin & xmax > ymax ){
    q3 =q3+coord_fixed(1,xlim=c(xmin,xmax),ylim=c(ymin-abs(ymax-ymin-xmax+xmin)/2,ymax+abs(ymax-ymin-xmax+xmin)/2),expand =T)
  }
  if (xmin > ymin & xmax > ymax ){
    q3 =q3+coord_fixed(1,xlim=c(xmin-abs(xmin-ymin)/2,xmax+abs(xmin-ymin)/2),ylim=c(ymin-abs(xmax-ymax)/2,ymax+abs(xmax-ymax)/2),expand =T)
  }
  }
  
  output2<-paste0(outdir,"/PCoA.", method)
  # hull
  pdf(paste0(output2,".hull.pdf"),width =6,height =5,bg="white", onefile=F)
    print(q1)
  dev.off()
  svg(paste0(output2,".hull.svg"),width =6,height =5,bg="white", onefile=F)
    print(q1)
  dev.off()
  # ellipse
  pdf(paste0(output2,".ellipse.pdf"),width =6,height =5,bg="white", onefile=F)
    print(q2)
  dev.off()
  svg(paste0(output2,".ellipse.svg"),width =6,height =5,bg="white", onefile=F)
    print(q2)
  dev.off()
  # common
  pdf(paste0(output2,".common.pdf"),width =6,height =5,bg="white", onefile=F)
    print(q3)
  dev.off()
  svg(paste0(output2,".common.svg"),width =6,height =5,bg="white", onefile=F)
    print(q3)
  dev.off()
  system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".hull.png ",output2,".hull.pdf"))
  system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".ellipse.png ",output2,".ellipse.pdf"))
  system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".common.png ",output2,".common.pdf"))
  writedata<-rbind(plot.data,as.character(plot.var_explained))
  colnames(writedata)<-c("Sample","PC1","PC2","PC3")
  rownames(writedata)[nrow(writedata)]="var_explained"
  write.table(writedata, file=paste0(output2,".xls"), sep="\t", col.names=T, quote=F)
 # write.table(plot.var_explained, file=paste0(outdir,"/PCoA.var_explained.", method,".xls"), sep="\t", col.names=F, quote=F)

}

# running----
args <- commandArgs(TRUE)
if(length(args) > 0){
  print("run script offline.")
  conf <- args[1]
  main(conf)
}else{
  print("run script online.")
}

