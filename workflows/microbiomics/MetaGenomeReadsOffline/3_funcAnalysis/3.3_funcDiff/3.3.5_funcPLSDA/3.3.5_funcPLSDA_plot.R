#!/usr/bin/env /PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6_new/bin/Rscrip
#suppressPackageStartupMessages(library(mixOmics))
#suppressPackageStartupMessages(library(plyr))
suppressWarnings(suppressMessages(library(mixOmics)))
suppressWarnings(suppressMessages(library(plyr)))
suppressMessages(library(data.table))
suppressWarnings(suppressMessages(library(RColorBrewer)))
## 是否去除注释
filter_taxa <- function(mat) {
  mat[, 1] <- gsub(".*;.__", "", mat[, 1])
  mat <- aggregate(mat, by = list(Taxon = mat[, 1]), FUN = function(df) df[1])
  rownames(mat) <- mat[, 1]
  mat <- mat[, 3:ncol(mat)]
  return(mat)
}

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = ""))
}


PPM_fun <- function(df, y = NULL) {
  apply(df, 2, function(x) {
    x * 1000000 / sum(x)
  })
}

main <- function(conf) {
  if (conf != "") {
    # Main begin
    source(conf)
  } else {
    mapdir <- indir
  }

  map_file <- paste0(mapdir, "/", map)
  #map_d <- read.table(map_file, header = F, skip = 1, row.names = 1, quote = "", colClasses = 'character')
  map_d <- fread(map_file, header = F, skip = 1, quote = "", colClasses = 'character', data.table = F)
  rownames(map_d) <- map_d[,1]
  map_d <- map_d[,-1]


  
  input <- paste0("/", database, "_", level, "_", abundance, ".tsv")
  input <- path_join(indir, input)
  output <- paste0(database, "_", level, "_", abundance)
  #df <- read.table(input, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", row.names = 1)
  df <- fread(input, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", data.table = F)
  rownames(df) <- df[,1]
  df <- df[,-1]
  
  df <- df[, which(colnames(df) %in% map_d[, 1])]

  desc <- rownames(df)
  # }
  # map_file = paste0(indir,"/", map)
  X <- t(df)
  X <- X[rownames(map_d), , drop = F]
  Y <- map_d$V3
  z <- plsda(X, Y, ncomp = 3)

  plot.data <- data.frame(z$variates$X, Group = Y)
  colnames(plot.data) <- c("PC1", "PC2", "PC3", "Group")
  plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2), mean(df$PC3)))

  plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC2), c(1, 2)])
  plot.hulls2 <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC3), c(1, 3)])
  plot.hulls3 <- ddply(plot.data, "Group", function(df) df[chull(df$PC2, df$PC3), c(2, 3)])

  plot.ellipse <- data.frame(x = 1)
  plot.ellipse2 <- data.frame(x = 1)
  plot.ellipse3 <- data.frame(x = 1)

  # plot.rotation <- data.frame(z$loadings$X)
  # colnames(plot.rotation) <- c("seg1","seg2","seg3")
  plot.var_explained <- data.frame(name = c("PC1", "PC2", "PC3"), data = z$explained_variance$X * 100, row.names = NULL)

  tryCatch(
    {
      type <- "t"
      segments <- 101
      plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 2), type, c_level, segments))
      plot.ellipse2 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1, 3), type, c_level, segments))
      plot.ellipse3 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2, 3), type, c_level, segments))
    },
    error = function(e) {
    }
  )
  Group=map_d[,2]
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
  plot.df <- merge(plot.data, plot.centroids, by="Group");
  A=max(plot.data$PC1)-min(plot.data$PC1)
  B=max(plot.data$PC2)-min(plot.data$PC2)
    q1 <- ggplot(data = plot.df, aes_string(x="PC1", y="PC2")) +
      geom_segment(data=plot.df, aes(x=PC1, y=PC2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
      #geom_vline(xintercept = 0,linetype=2)+
      #geom_hline(yintercept = 0,linetype=2)+
      geom_point(aes(color = Group,fill = Group,shape=Group),size=3,alpha=1)+
      #geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.3) +
      theme_bw()+
      xlab(paste("PC1 [", signif(plot.var_explained[1,2],4), "%]", sep="")) +
      ylab(paste("PC2 [", signif(plot.var_explained[2,2],4), "%]", sep="")) +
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
      #geom_text(aes(x=min(plot.data$PC1)*3,0,y=0,label=min(plot.data$PC1)*3,0),color="black")+
      scale_x_continuous()+ 
      scale_y_continuous()+ 
      scale_color_manual(values=col)+
      scale_fill_manual(values=col)+
      scale_shape_manual(values=shape)+
      stat_ellipse(level=0.95, segments=101, alpha=0.2,aes(color=Group,fill=Group),size=0.6,linetype=2,geom = "polygon") #+
    
    xmin=min(plot.df$PC1)
    xmax=max(plot.df$PC1)
    ymin=min(plot.df$PC2)
    ymax=max(plot.df$PC2)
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
    
    
    q2 <- ggplot(data = plot.df, aes_string(x="PC1", y="PC2")) +
      geom_segment(data=plot.df, aes(x=PC1, y=PC2, xend=V1, yend=V2), color="grey",linetype="solid", size=0.4,alpha=0.9) +
      geom_point(aes(color = Group,fill = Group,shape=Group),size=3,alpha=1)+
      geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.2) +
      theme_bw()+
      xlab(paste("PC1 [", signif(plot.var_explained[1,2],4), "%]", sep="")) +
      ylab(paste("PC2 [", signif(plot.var_explained[2,2],4), "%]", sep="")) +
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
    
    
    q3 <- ggplot(data = plot.data, aes_string(x="PC1", y="PC2")) +
      geom_point(aes(color = Group,fill = Group,shape=Group),size=3,alpha=1)+
      #geom_polygon(data = plot.hulls, aes(fill=Group), color=NA, alpha = 0.3) +
      theme_bw()+
      xlab(paste("PC1 [", signif(plot.var_explained[1,2],4), "%]", sep="")) +
      ylab(paste("PC2 [", signif(plot.var_explained[2,2],4), "%]", sep="")) +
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
    mkdir_cmd<-paste0("mkdir -p ",outdir,"/",database, "_", level)
    mkdir_cmd<-gsub("\\(sub\\)","sub_",mkdir_cmd)
    system(mkdir_cmd)
    output2<-paste0(outdir,"/",database, "_", level,"/PLSDA")
    output2<-gsub("\\(sub\\)","sub_",output2)
    pdf(paste0(output2,".ellipse.pdf"),width =15, height =6,bg="white")
    print(p1)
    dev.off()
    svg(paste0(output2,".ellipse.svg"),width =15, height =6,bg="white")
    print(p1)
    dev.off()
    pdf(paste0(output2,".hull.pdf"),width =15, height =6,bg="white")
    print(p2)
    dev.off()
    svg(paste0(output2,".hull.svg"),width =15, height =6,bg="white")
    print(p2)
    dev.off()
    pdf(paste0(output2,".common.pdf"),width =15, height =6,bg="white")
    print(p3)
    dev.off()
    svg(paste0(output2,".common.svg"),width =15, height =6,bg="white")
    print(p3)
    dev.off()
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".hull.png ",output2,".hull.pdf"))
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".ellipse.png ",output2,".ellipse.pdf"))
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".common.png ",output2,".common.pdf"))
    write.table(plot.data,paste0(output2,".txt"),sep='\t',row.names=T,quote=FALSE)
    write.table(vip,paste0(output2,"_vip.txt"),sep='\t',row.names=T,col.names=T,quote=FALSE)
#  return(list(centroids = plot.centroids,data = plot.data,ellipse_1_2 = plot.ellipse,ellipse_1_3 = plot.ellipse2,ellipse_2_3 = plot.ellipse3,hulls_1_2 = plot.hulls,hulls_1_3 = plot.hulls2,hulls_2_3 = plot.hulls3,var = plot.var_explained))
}
args <- commandArgs(TRUE)
if(length(args) > 0){
  print("run script offline.")
  conf <- args[1]
  main(conf)
}else{
  print("run script online.")
}

