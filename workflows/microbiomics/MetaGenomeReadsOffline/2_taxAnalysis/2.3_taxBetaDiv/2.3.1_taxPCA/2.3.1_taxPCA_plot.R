#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(permute)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
suppressWarnings(suppressMessages(library(plyr)))
suppressWarnings(suppressMessages(library(ggrepel)))
suppressWarnings(suppressMessages(library(ggpubr)))
suppressWarnings(suppressMessages(library(data.table)))

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}

# main
main <- function(conf){
  if(conf != ""){
    source(conf)
  } else {
    mapdir <- indir
  }
  input <- paste("taxa_table_", level, "_", abundance, ".tsv", sep = "")
  input <- path_join(indir, input)
  map_file <- path_join(mapdir, map)
  map_d <- read.table(map_file, header = F, skip = 1, colClasses = "character")
  df <- fread(input, check.names = T, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  #filter <- setdiff(1:nrow(df),grep("Unclassified|Other|unidentified|uncultured|Incertae", df[,1]))
  rownames(df)<-df[,1]
  df <- df[, which(colnames(df) %in% map_d[, 1])]
  if (nrow(df) < 2) {
    return(list(messages = "数据行小于2做不了该分析"))
  } else {
    if (abundance != "RC") {
        df <- df
      } else {
        df <- as.data.frame(t(rrarefy(t(df), floor((min(colSums(df))) * 0.95))))
      }
    # mat row > 0
    df <- df[which(rowSums(df) > 0), ]
    # 去掉非法物种，使用Others整合
#    Others <- t(data.frame(1 - colSums(df)))
#    df <- rbind(df, Others)
#    rownames(df)[nrow(df)] <- "Others"
    pca <- prcomp(t(df), scale = F)
    sub_df <<- df
    if (nrow(df) < 4) {
      return(list(messages = "物种太少做不了该分析"))
    }

    Group=map_d$V3
    if (length(levels(factor(Group)))> 20){
    col=rep(c("magenta4","tomato2","darkolivegreen1","royalblue1","firebrick1","palegoldenrod","grey30",
         "hotpink", "goldenrod4","forestgreen","thistle1","cyan2","maroon4","aquamarine","yellow",
         "grey60","darkred","lightpink","peru","lawngreen","indianred3","mediumseagreen","mediumorchid3",
         "orangered","chocolate2","slateblue","grey80","deepskyblue2","green","gray10"),t=100)[1:length(levels(factor(Group)))] 
    }else{
    col=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(Group)))]    #Insufficient color
    }
    cols=rev(c(brewer.pal(5,"YlOrRd")))
    
    shapes=c(15,16,17,18,25)
    if (length(levels(factor(Group)))<6) {
      shape=shapes[1:length(levels(factor(Group)))]
    }else{
      shape=rep(shapes[2],t=length(levels(factor(Group))))
      
    }
    contribution=sort(rowSums(abs(pca$rotation[,1:2]*summary(pca)$importance[2,1:2])),decreasing = T)
    contributors=names(contribution)[which(names(contribution)!="Others")]
    plot.data <- data.frame(Axis.1=pca$x[,1], Axis.2=pca$x[,2],Group=Group)
    plot.var_explained <- round(100*summary(pca)$importance["Proportion of Variance",1:2], digits=1);

    plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$Axis.1, df$Axis.2), ]);
    plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$Axis.1), mean(df$Axis.2)));
    plot.df <- merge(plot.data, plot.centroids, by="Group");
    segment=data.frame("seg1"=pca$rotation[contributors,1],"seg2"=pca$rotation[contributors,2],"seg3"=rep(0,t=length(pca$rotation[contributors,1])),"seg4"=rep(0,t=length(pca$rotation[contributors,2])),"label"=(rownames(pca$rotation[contributors,])))
    segment$seg1=segment$seg1*plot.var_explained[1]
    segment$seg2=segment$seg2*plot.var_explained[2]
    scale=mean(max(plot.data$Axis.1)/max(segment$seg1),min(plot.data$Axis.1)/min(segment$seg1),max(plot.data$Axis.2)/max(segment$seg2),min(plot.data$Axis.2)/min(segment$seg2))
    n=length(which(contribution>max(contribution)*0.1))
    left <- segment[1:n,][segment[1:n,]$seg1 <0,]
    right <- segment[1:n,][segment[1:n,]$seg1>=0,]
    
    num_taxa=min(100,length(segment[,1]))
    colsp=colorRampPalette(cols)(num_taxa)

    a=max(segment[1:num_taxa,]$seg1)-min(segment[1:num_taxa,]$seg1)
    b=max(segment[1:num_taxa,]$seg2)-min(segment[1:num_taxa,]$seg2)
    
    A=max(plot.data$Axis.1)-min(plot.data$Axis.1)
    B=max(plot.data$Axis.2)-min(plot.data$Axis.2)
    
    plot.hulls$Group=factor(as.character(plot.hulls$Group),levels=unique(map_d$V3))
    plot.df$Group=factor(as.character(plot.df$Group),levels=unique(map_d$V3))
    plot.data$Group=factor(as.character(plot.data$Group),levels=unique(map_d$V3))
    #Make plot
    sp <- ggplot(data = segment[1:num_taxa,], aes(x=seg1, y=seg2)) +
      geom_text_repel(data=left, aes(x=seg1, y=seg2, label=rownames(left)),
                      color="black",size=3,segment.size=0.1,xlim=c(-Inf,0))+ 
      geom_text_repel(data=right, aes(x=seg1, y=seg2, label=rownames(right)), 
                      color="black", size=3,segment.size=0.1,xlim=c(0.1, Inf))+ 
      geom_point(shape=16,color=colsp,size=2)+
      theme_bw()+
      xlab(paste("PC1 [", plot.var_explained[1], "%]", sep="")) +
      ylab(paste("PC2 [", plot.var_explained[2], "%]", sep="")) +
      theme(axis.text = element_blank(),
            axis.title.x=element_text(color = "black",size = 12),
            axis.title.y=element_text(color = "black", size = 12),
            axis.ticks = element_blank(),
            panel.grid.major=element_blank(),
            panel.grid.minor=element_blank(),
            panel.border = element_blank(),
            plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"),
            strip.text = element_text(face = "bold")
      )+ 
      geom_vline(xintercept = 0,linetype=1)+
      geom_hline(yintercept = 0,linetype=1) +
      scale_x_continuous()+ 
      scale_y_continuous()
    
    Xmin=min(segment[1:num_taxa,]$seg1)
    Xmax=max(segment[1:num_taxa,]$seg1)
    Ymin=min(segment[1:num_taxa,]$seg2)
    Ymax=max(segment[1:num_taxa,]$seg2)
    if (((Xmax-Xmin)/(Ymax-Ymin) < 10 && (Xmax-Xmin)/(Ymax-Ymin) > 1) | ((Xmax-Xmin)/(Ymax-Ymin)<1 && (Xmax-Xmin)/(Ymax-Ymin) > 0.1)) {
    if (Xmin < Ymin & Xmax < Ymax ){
     sp =sp+ coord_fixed(1,xlim=c(Xmin-abs(Xmax-Ymax)/2,Xmax+abs(Xmax-Ymax)/2),ylim=c(Ymin-abs(Xmin-Ymin)/2,Ymax+abs(Xmin-Ymin)/2),expand =TRUE)
    }
    if (Xmin > Ymin & Xmax < Ymax ){
      sp =sp+coord_fixed(1,xlim=c(Xmin-abs(Ymax-Ymin-Xmax+Xmin)/2,Xmax+abs(Ymax-Ymin-Xmax+Xmin)/2),ylim=c(Ymin,Ymax),expand =TRUE)
    }
    if (Xmin < Ymin & Xmax > Ymax ){
      sp =sp+coord_fixed(1,xlim=c(Xmin,Xmax),ylim=c(Ymin-abs(Ymax-Ymin-Xmax+Xmin)/2,Ymax+abs(Ymax-Ymin-Xmax+Xmin)/2),expand =TRUE)
    }
    if (Xmin > Ymin & Xmax > Ymax ){
      sp =sp+coord_fixed(1,xlim=c(Xmin-abs(Xmin-Ymin)/2,Xmax+abs(Xmin-Ymin)/2),ylim=c(Ymin-abs(Xmax-Ymax)/2,Ymax+abs(Xmax-Ymax)/2),expand =TRUE)
    }
    }
    q1 <- ggplot(data = plot.df, aes_string(x="Axis.1", y="Axis.2")) +
      geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
      #geom_vline(xintercept = 0,linetype=2)+
      #geom_hline(yintercept = 0,linetype=2)+
      geom_point(aes(color = Group,fill = Group,shape=Group),size=3,alpha=1)+
      #geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.3) +
      theme_bw()+
      xlab(paste("PC1 [", plot.var_explained[1], "%]", sep="")) +
      ylab(paste("PC2 [", plot.var_explained[2], "%]", sep="")) +
      theme(axis.text.x=element_text(color = "black",size = 10),
            axis.text.y=element_text(color = "black", size = 10),
            axis.title.x=element_text(color = "black",size = 12),
            axis.title.y=element_text(color = "black", size = 12),
            axis.ticks.length = unit(.1, "cm"),
            axis.ticks=element_line(color="black"),
            panel.grid.major=element_blank(),
            panel.grid.minor=element_blank(),
            #panel.border = element_blank(),
            legend.justification = c(0.5,0.5),
            legend.position="right",
            legend.text=element_text(face="plain",size=12),
            legend.title = element_text(face="plain",size=12),
            legend.key.width=unit(0.5,'cm'),legend.key.height=unit(0.5,'cm'),
            plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm"),
            strip.text = element_text(face = "bold")
      )+ 
      #geom_text(aes(x=min(plot.data$Axis.1)*3,0,y=0,label=min(plot.data$Axis.1)*3,0),color="black")+
      scale_x_continuous()+ 
      scale_y_continuous()+ 
      scale_color_manual(values=col)+
      scale_fill_manual(values=col)+
      scale_shape_manual(values=shape)+
      stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group,fill=Group),size=0.6,linetype=2,geom = "polygon") #+
    
    
    xmin=min(plot.df$Axis.1)
    xmax=max(plot.df$Axis.1)
    ymin=min(plot.df$Axis.2)
    ymax=max(plot.df$Axis.2)
    if (((xmax-xmin)/(ymax-ymin) < 10 && (xmax-xmin)/(ymax-ymin) > 1) | ((xmax-xmin)/(ymax-ymin)<1 && (xmax-xmin)/(ymax-ymin) > 0.1)) {
    if (xmin < ymin & xmax < ymax ){
     q1 =q1+ coord_fixed(1,xlim=c(xmin-abs(xmax-ymax)/2,xmax+abs(xmax-ymax)/2),ylim=c(ymin-abs(xmin-ymin)/2,ymax+abs(xmin-ymin)/2),expand =TRUE)
    }
    if (xmin > ymin & xmax < ymax ){
      q1 =q1+coord_fixed(1,xlim=c(xmin-abs(ymax-ymin-xmax+xmin)/2,xmax+abs(ymax-ymin-xmax+xmin)/2),ylim=c(ymin,ymax),expand =TRUE)
    }
    if (xmin < ymin & xmax > ymax ){
      q1 =q1+coord_fixed(1,xlim=c(xmin,xmax),ylim=c(ymin-abs(ymax-ymin-xmax+xmin)/2,ymax+abs(ymax-ymin-xmax+xmin)/2),expand =TRUE)
    }
    if (xmin > ymin & xmax > ymax ){
      q1 =q1+coord_fixed(1,xlim=c(xmin-abs(xmin-ymin)/2,xmax+abs(xmin-ymin)/2),ylim=c(ymin-abs(xmax-ymax)/2,ymax+abs(xmax-ymax)/2),expand =TRUE)
    }
    }
      
    p1 <-q1 #ggarrange(sp,q1,ncol=2,nrow=1)
    
    
    q2 <- ggplot(data = plot.df, aes_string(x="Axis.1", y="Axis.2")) +
      geom_segment(data=plot.df, aes(x=Axis.1, y=Axis.2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
      geom_point(aes(color = Group,fill = Group,shape=Group),size=3,alpha=1)+
      geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
      theme_bw()+
      xlab(paste("PC1 [", plot.var_explained[1], "%]", sep="")) +
      ylab(paste("PC2 [", plot.var_explained[2], "%]", sep="")) +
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
      scale_x_continuous()+ 
      scale_y_continuous()+ 
      scale_color_manual(values=col)+
      scale_fill_manual(values=col)+
      scale_shape_manual(values=shape) #+
      
    if (((xmax-xmin)/(ymax-ymin) < 10 && (xmax-xmin)/(ymax-ymin) > 1) | ((xmax-xmin)/(ymax-ymin)<1 && (xmax-xmin)/(ymax-ymin) > 0.1)) {
    if (xmin < ymin & xmax < ymax ){
     q2 =q2+ coord_fixed(1,xlim=c(xmin-abs(xmax-ymax)/2,xmax+abs(xmax-ymax)/2),ylim=c(ymin-abs(xmin-ymin)/2,ymax+abs(xmin-ymin)/2),expand =TRUE)
    }
    if (xmin > ymin & xmax < ymax ){
      q2 =q2+coord_fixed(1,xlim=c(xmin-abs(ymax-ymin-xmax+xmin)/2,xmax+abs(ymax-ymin-xmax+xmin)/2),ylim=c(ymin,ymax),expand =TRUE)
    }
    if (xmin < ymin & xmax > ymax ){
      q2 =q2+coord_fixed(1,xlim=c(xmin,xmax),ylim=c(ymin-abs(ymax-ymin-xmax+xmin)/2,ymax+abs(ymax-ymin-xmax+xmin)/2),expand =TRUE)
    }
    if (xmin > ymin & xmax > ymax ){
      q2 =q2+coord_fixed(1,xlim=c(xmin-abs(xmin-ymin)/2,xmax+abs(xmin-ymin)/2),ylim=c(ymin-abs(xmax-ymax)/2,ymax+abs(xmax-ymax)/2),expand =TRUE)
    }
    }
    p2 <-q2#ggarrange(sp,q2,ncol=2,nrow=1)
    
    
    q3 <- ggplot(data = plot.data, aes_string(x="Axis.1", y="Axis.2")) +
      geom_point(aes(color = Group,fill = Group,shape=Group),size=3,alpha=1)+
      #geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.3) +
      theme_bw()+
      xlab(paste("PC1 [", plot.var_explained[1], "%]", sep="")) +
      ylab(paste("PC2 [", plot.var_explained[2], "%]", sep="")) +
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
      scale_x_continuous()+ #expand =c(0.05,0.05))+
      scale_y_continuous()+ #expand =c(0.05,0.05))+
      scale_color_manual(values=col)+
      scale_fill_manual(values=col)+
      scale_shape_manual(values=shape) +
      geom_vline(xintercept = 0,linetype=2)+
      geom_hline(yintercept = 0,linetype=2) #+
    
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
    p3 <-q3#ggarrange(sp,q3,ncol=2,nrow=1)
    
    pdf(paste0(outdir,"/PCA.ellipse.pdf"),width =15, height =6,bg="white")
    print(p1)
    dev.off()
    svg(paste0(outdir,"/PCA.ellipse.svg"),width =15, height =6,bg="white")
    print(p1)
    dev.off()
    pdf(paste0(outdir,"/PCA.hull.pdf"),width =15, height =6,bg="white")
    print(p2)
    dev.off()
    svg(paste0(outdir,"/PCA.hull.svg"),width =15, height =6,bg="white")
    print(p2)
    dev.off()
    pdf(paste0(outdir,"/PCA.common.pdf"),width =15, height =6,bg="white")
    print(p3)
    dev.off()
    svg(paste0(outdir,"/PCA.common.svg"),width =15, height =6,bg="white")
    print(p3)
    dev.off()
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",outdir,"/PCA.hull.png ",outdir,"/PCA.hull.pdf"))
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",outdir,"/PCA.ellipse.png ",outdir,"/PCA.ellipse.pdf"))
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",outdir,"/PCA.common.png ",outdir,"/PCA.common.pdf"))
    write.table(pca$rotation,paste0(outdir,"/PCA.taxa.score.txt"),sep='\t',row.names=T,quote=FALSE)
    df_temp=rbind(pca$x,summary(pca)$importance[2,])
    rownames(df_temp)=c(rownames(pca$x),"Proportion of Variance")
    write.table(df_temp,paste0(outdir,"/PCA.samples.score.txt"),sep='\t',row.names=T,quote=FALSE)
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

