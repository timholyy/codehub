#!/usr/bin/env Rscript

set.seed(666)
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(plyr)))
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
  input <- "taxa_table_species_RC.tsv"
  df <- fread(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  map_d <- read.table(path_join(mapdir, map), sep = "\t", skip = 1, , check.names = F, colClasses = 'character')
  df <- select(df,map_d[,1]) 
  p <- factor(map_d[,3])
  group_samples <- aggregate(map_d[,3], by = list(type = map_d[,3]), length)
  if(length(unique(p)) < 2){
   return(list(messages = "组别小于2做不了该分析")) 
  } else {
     if(length(map_d[,1]) < 5){
     return(list(messages = "总样本数小于5做不了该分析"))
    } else {
      otu_df <- as.data.frame(rrarefy(t(df), floor((min(colSums(df))) * 0.95)))
      if (method == "bray_curtis") {
         dist <- vegdist(otu_df, method = "bray") %>% as.matrix()
      } else {
         dist <- vegdist(otu_df, method = "jaccard") %>% as.matrix()
      }
      sub_dist <<- dist[as.vector(map_d$V1), as.vector(map_d$V1)]
      rownames(sub_dist) <- map_d$V2
      colnames(sub_dist) <- map_d$V2
      Group <- map_d$V3
      Group <- factor(as.character(map_d$V3), levels = unique(map_d$V3))
      nmds=monoMDS(dist,k = k)
      stress<- signif(nmds$stress,3)
      NMDS = data.frame(Group=Group,Axis.1 = nmds$points[,1], Axis.2 = nmds$points[,2],Axis.3=nmds$points[,3])
      if (length(levels(factor(Group)))> 20){
      col=rep(c("magenta4","tomato2","darkolivegreen1","royalblue1","firebrick1","palegoldenrod","grey30",           
             "hotpink", "goldenrod4","forestgreen","thistle1","cyan2","maroon4","aquamarine","yellow",
             "grey60","darkred","lightpink","peru","lawngreen","indianred3","mediumseagreen","mediumorchid3",
             "orangered","chocolate2","slateblue","grey80","deepskyblue2","green","gray10"),t=100)[1:length(levels(factor(Group)))] 
      }else{
      col=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(Group)))]    #Insufficient color
      }
      shapes=c(15,16,17,18,25)
      if (length(levels(factor(Group)))<6) {
        shape=shapes[1:length(levels(factor(Group)))]
      }else{
        shape=rep(shapes[2],t=length(levels(factor(Group))))
      }
      plot.hulls <- ddply(NMDS, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), ]);
      plot.centroids <- ddply(NMDS, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2)));
      plot.df <- merge(NMDS, plot.centroids, by="Group");
      plot.hulls$Group=factor(as.character(plot.hulls$Group),levels=unique(map_d$V3))
      plot.df$Group=factor(as.character(plot.df$Group),levels=unique(map_d$V3))
      NMDS$Group=factor(as.character(NMDS$Group),levels=unique(map_d$V3))
      
      A=max(NMDS$Axis.1)-min(NMDS$Axis.1)
      B=max(NMDS$Axis.2)-min(NMDS$Axis.2)
      q1=ggplot(data = plot.df , aes(x=Axis.1, y=Axis.2)) + ggtitle(paste("Stress = ",stress,sep="")) +
      #   stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group,fill=Group),size=0.6,linetype=2, geom = "polygon") +
          geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
          geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
          geom_point(aes(color = Group,fill = Group,shape=Group),size=2.5)+
          theme_bw()+
          xlab("MDS1")+
          ylab("MDS2")+
          theme(plot.title = element_text(color = "black", size = 10,hjust = 0.5), 
                axis.text.x=element_text(color = "black",size = 10),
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
          scale_x_continuous()+ #expand =c(0.05,0.05))+
          scale_y_continuous()+ # expand =c(0.05,0.05))+
          scale_color_manual(values=col)+
          scale_fill_manual(values=col)+
          scale_shape_manual(values=shape)#+
          #coord_fixed()
      
      xmin=min(NMDS$Axis.1)
      xmax=max(NMDS$Axis.1)
      ymin=min(NMDS$Axis.2)
      ymax=max(NMDS$Axis.2)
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
      
      q2=ggplot(data = plot.df, aes(x=Axis.1, y=Axis.2)) + ggtitle(paste("Stress = ",stress,sep="")) +
          stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group,fill=Group),size=0.6,linetype=2, geom = "polygon") +
         # geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
          geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
          geom_point(aes(color = Group,fill = Group,shape=Group),size=2.5)+
          theme_bw()+
          xlab("MDS1")+
          ylab("MDS2")+
          theme(plot.title = element_text(color = "black", size = 10,hjust = 0.5 ),
      	axis.text.x=element_text(color = "black",size = 10),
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
          scale_x_continuous()+ #expand =c(0.05,0.05))+
          scale_y_continuous()+ #expand =c(0.05,0.05))+
          scale_color_manual(values=col)+
          scale_fill_manual(values=col)+
          scale_shape_manual(values=shape)#+
          #coord_fixed()
          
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
      
      q3=ggplot(data = NMDS, aes(x=Axis.1, y=Axis.2)) + ggtitle(paste("Stress = ",stress,sep="")) +
         # stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group,fill=Group),size=0.6,linetype=2, geom = "polygon") +
         # geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
         # geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
          geom_point(aes(color = Group,fill = Group,shape=Group),size=2.5)+
          theme_bw()+
          xlab("MDS1")+
          ylab("MDS2")+
          theme(plot.title = element_text(color = "black", size = 10,hjust = 0.5),
          axis.text.x=element_text(color = "black",size = 10),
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
          scale_x_continuous()+ #expand =c(0.05,0.05))+
          scale_y_continuous()+ #expand =c(0.05,0.05))+
          scale_color_manual(values=col)+
          scale_fill_manual(values=col)+
          scale_shape_manual(values=shape)#+
          #coord_fixed()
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
      output2<-paste0(outdir,"/nmds.", method)
      pdf(paste0(output2,".hull.pdf"),width =6, height =5,bg="white")
      print(q1)
      dev.off()
      svg(paste0(output2,".hull.svg"),width =6, height =5,bg="white")
      print(q1)
      dev.off()
      pdf(paste0(output2,".ellipse.pdf"),width =6, height =5,bg="white")
      print(q2)
      dev.off()
      svg(paste0(output2,".ellipse.svg"),width =6, height =5,bg="white")
      print(q2)
      dev.off()
      pdf(paste0(output2,".common.pdf"),width =6, height =5,bg="white")
      print(q3)
      dev.off()
      svg(paste0(output2,".common.svg"),width =6, height =5,bg="white")
      print(q3)
      dev.off()
      system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".hull.png ",output2,".hull.pdf"))
      system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".ellipse.png ",output2,".ellipse.pdf"))
      system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".common.png ",output2,".common.pdf"))
      write.table(NMDS, file=paste0(output2,".data.xls"), sep="\t", col.names=F, quote=F)
      write.table(stress, file=paste0(output2,".stress.xls"), sep="\t", col.names=F, quote=F)
    }
  }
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

