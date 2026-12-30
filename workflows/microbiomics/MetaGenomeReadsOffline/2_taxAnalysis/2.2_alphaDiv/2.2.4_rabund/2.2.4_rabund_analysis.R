#!/usr/bin/env /PERSONALBIO/Work/Rd/Rd03/miniconda3/envs/R_4.2.1/bin/Rscript
#library("tidyfst")
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(reshape2)))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(RColorBrewer)))

make_group <- function(mat, map) {
  otuid <- mat[, 1]
  mat <- as.data.frame(t(mat[, 2:ncol(mat)]))

  Group <- factor(map[, 3], levels = unique(map[, 3]))
  mat$Group <- Group

  # ncol=as.numeric(ncol(mat))
  # mat = aggregate(mat[,1:(ncol(mat)-1)], by=list(Group=map$V3), FUN=mean)
  mat <- mat %>% summarise_vars(is.numeric, mean, by = "Group")
  mean_mat <- as.data.frame(t(ceiling(mat[, 2:ncol(mat)])))
  colnames(mean_mat) <- mat$Group
  return(cbind(otuid, mean_mat))
}

scale_log2 <- function(df) {
  return(apply(df, c(1, 2), function(x) log(x) / log(2)))
}

scale_log10 <- function(df) {
  return(apply(df, c(1, 2), function(x) log(x)))
}

scale_percent <- function(df) {
  return(prop.table(df, 2) * 100)
}

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  input <- path_join(indir, table)
  df <- read.table(input, header = T, sep = "\t", check.names = F, comment.char = "", quote = "")
  map_d <- read.table(path_join(mapdir, map), sep = "\t", skip = 1, colClasses = "character")

  df2 <<- df[, c("species", as.vector(map_d$V1))]
  colnames(df2) <- c("#ID", as.vector(map_d$V2))
  df <- df2

  if (group) {
    df <- make_group(df, map_d)
  }
  df[, 1] <- factor(df[, 1], levels = df[, 1])
  #    df <- df[ ,-ncol(df)]
  df <- df[, -1, drop = FALSE]
   total_number_of_samples <- ncol(df)
  df <- apply(df, 2, sort, decreasing = TRUE)
  maxlength <- max(apply(df, 2, function(x) max(which(x > 0))))
  df <- df[1:maxlength, , drop = FALSE]
  #

  df1 <- apply(df, c(1,2), function(x) if(x == 0) NA else x)
  df1 <- apply(df, c(1,2), function(x) log(x)/log(2))
  write.table(df1, paste0(outdir,"/rabund.xls"), sep = "\t", row.names = F, quote = F)
  x <- c(1:nrow(df1))
  df1 <- cbind(df1, x)
  me <- melt(df1, id = "x")
  colnames(me)[2] <- "sample"
  me <- me[1:(nrow(df1) * (ncol(df1) - 1)), ]
  #me$color<-map_d[match(me$sample,map_d$V1),]$V3
  me$color<-me$sample
  me$color=factor(as.character(me$color),levels=unique(map_d$V3))
  print(head(me))
  if (length(levels(factor(map_d$V3)))> 20){
  col=rep(c("magenta4","tomato2","darkolivegreen1","royalblue1","firebrick1","palegoldenrod","grey30",           
       "hotpink", "goldenrod4","forestgreen","thistle1","cyan2","maroon4","aquamarine","yellow",
       "grey60","darkred","lightpink","peru","lawngreen","indianred3","mediumseagreen","mediumorchid3",
       "orangered","chocolate2","slateblue","grey80","deepskyblue2","green","gray10"),t=100)[1:length(levels(factor(map_d$V3)))] 
  }else{
  col=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(map_d$V3)))]    #Insufficient color
  }

  q <- ggplot(me,aes(Var1,value))+xlab("OTU Rank")+ylab("OTU Abundance(log2)")+
     ggtitle("Rank Abundance Curve") +
     geom_line(data = me,aes(x = Var1, y = value,group=sample,color=color))+theme_bw()+theme(legend.title=element_blank())+theme(legend.key = element_rect(linetype='blank',fill = 'white')) + theme(plot.title = element_text(hjust = 0.5))
  if (length(unique(map_d$V3)) <12){q=q+scale_colour_manual(values = col)
    }


if(total_number_of_samples %% 20 == 0){
    para <- total_number_of_samples %/% 20
}else{
    para <- total_number_of_samples %/% 20 + 1
}
q=q+guides(col = guide_legend(ncol = para))
ggsave(paste0(outdir,"/rabund.pdf"),width = 10, height = 8)

  df <- switch(scale,
    none = df,
    percent = scale_percent(df),
    log2 = scale_log2(df),
    log10 = scale_log10(df)
  )

  return(list(df = as.data.frame(df), group = as.data.frame(map_d[, 3])))
}
