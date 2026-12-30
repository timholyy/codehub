#!/usr/bin/env Rscript
argv <- commandArgs(TRUE)
#setwd("C:/Users/lenovo/Desktop")
#argv=c("CPM.txt",".")
if(length(argv)==0){
  cat("\nUSAGE:\n")
  cat("\n\tRscript trend_analysis.R trend_analysis.conf\n\n")
  q()
  n
}

conf <- argv[1]

library(pheatmap) 
library(patchwork)
#library(ggplot2)
# library(tidyr)
suppressMessages(library(tidyverse))
library(showtext)



#导入字体
AddFont <- function(font_path){
  font_add("Arial", paste(font_path,"arial.ttf",sep="/"))
  font_add("Times New Roman", paste(font_path,"times.ttf",sep="/"))
  font_add("Calibri", paste(font_path,"calibri.ttf",sep="/"))
  font_add("verdana", paste(font_path,"verdana.ttf",sep="/"))
  font_add("宋体", paste(font_path,"simsun.ttc",sep="/"))
  font_add("仿宋", paste(font_path,"simfang.ttf",sep="/"))
  font_add("楷体", paste(font_path,"simkai.ttf",sep="/"))
  font_add("黑体", paste(font_path,"simhei.ttf",sep="/"))
}

scale_rows = function(x){
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m) / s)
}

scale_log10 = function(x){
    x[x > 0] = log10(x[x > 0])
    return(x)
}

scale_mat = function(mat, scale){
    if(!(scale %in% c("none", "log10", "row"))){
        stop("scale argument shoud take values: 'none', 'log10', 'row' ")
    }
    mat = switch(scale, none = mat, log10 = scale_log10(mat), row = scale_rows(mat), column = scale(mat))
    return(mat)
}

make_group = function(mat, map){
	rownames(map) <- map[, 1]
	map <- map[-1]
    mat <- cbind(t(mat), map)
    mat <- aggregate(mat[,1:ncol(mat)-1], by=list(Group=map$V2), FUN=mean)
	rownames(mat) <- mat$Group
    return(t(mat[,2:ncol(mat)]))
}
make_log10 = function(x){
	x[x > 0] = log10(x[x > 0])
    return(x)
}

main <- function(conf){
	if(conf != ""){
		source(conf)
		# mRNA <- read.table(list, sep="\t",check.names=F)
		# df = read.table(fpkm, sep = "\t", header = T, stringsAsFactors = F, 
	    #  check.names = F, quote = "", row.names = 1)
		# dg = read.table(map, skip=1,sep="\t",check.names=F,stringsAsFactors = F)
	} 
	# else {
	# 	mRNA <- read.table(list, sep="\t",text=list,check.names=F)
	# 	df = read.table( sep = "\t", header = T, stringsAsFactors = F, text=fpkm,
	#      check.names = F, quote = "", row.names = 1)
	# 	dg = read.table(skip=1, sep="\t",text=map,check.names=F,stringsAsFactors = F)
	# }
	mRNA <- read.table(list, sep="\t",check.names=F)
	df = read.table(fpkm, sep = "\t", header = T, stringsAsFactors = F, 
		check.names = F, quote = "", row.names = 1)
	dg = read.table(map, skip=1,sep="\t",check.names=F,stringsAsFactors = F)

	#导入字体
	AddFont(FontPath)
	#自动调用showtext,否则无法在ggsave()中使用,因为ggsave会自动打开和关闭图形设备
	showtext_auto(enable=TRUE)
	# mat row > 0
	df = df[which(rowSums(df) > 0),]
	# subcluster
	subcluster = subcluster
	
	# data_processing
	if(data_processing != 0){
		df = make_group(df, dg)
	#} else if(data_processing == "log10"){
	#	df = make_log10(df)
	} else if(plot_sample_seq == 1){
		df=df[,dg$V1]
	}else {
		df=df[,c(order(colnames(df)))]
	}
	## clustering_method
	### c("complete", "average", "single",)
	clustering_method = clustering_method
	
	## clustering_distance
	### c("euclidean",  "manhattan")
	clustering_distance_rows=clustering_distance 
	clustering_distance_cols=clustering_distance
	
	# Scale
	df = scale_mat(df, scale)
	mRNA<- as.character(mRNA[!duplicated(mRNA[,1]),])
	df <- df[rownames(df) %in% mRNA,]
	
	
	p=pheatmap(df, 
		clustering_distance_cols = clustering_distance_cols,
		clustering_distance_rows=clustering_distance_rows,clustering_method =clustering_method,
		)
	
	data=df
	t_row=p$tree_row 

	gene_partition_assignments <- cutree(as.hclust(t_row), k=subcluster)  
	gene_partition_assignments=gene_partition_assignments[t_row$labels[t_row$order]]
	cut_g=unique(gene_partition_assignments)
	sort_g=sort(cut_g)
	names(sort_g)=cut_g

	for(x in names(gene_partition_assignments)){
		gene_partition_assignments[x]=sort_g[as.character(gene_partition_assignments[x])]
	}
	clustname=names(gene_partition_assignments)
	gene_partition_assignments=paste("clust",gene_partition_assignments,sep="")
	names(gene_partition_assignments)=clustname
	annotation_row=data.frame(cluster=gene_partition_assignments)
	rownames(annotation_row)=t_row$labels[t_row$order]

	
	data = as.matrix(data)

        final_df = data.frame()
	files=c()
	 for (i in unique(gene_partition_assignments)) {
	     partition_i = gene_partition_assignments[gene_partition_assignments == i]
	     partition_data = data[names(partition_i),,drop=F]	

		 outfile = paste(i, "_log2_scaled_fpkm.matrix", sep='')
		 files=c(files,outfile)

         partition_df = cbind(data.frame(cluster=i, geneID=rownames(partition_data)), partition_data)
		 
	     final_df = rbind(final_df, partition_df)
	 }
	names(files)=unique(gene_partition_assignments)
	# write final_df
	write.table(final_df, file=paste(outdir, "cluster.tsv", sep=""), quote=F, sep="\t", row.names = FALSE)
	
	sample_num=ncol(df)-1
	plot_col=ceiling(sqrt(subcluster))
	plot_row=ceiling(subcluster/plot_col)

	if (sample_num > 12){
		w_pdf <- 4*plot_col + sample_num * 0.6
		h_pdf <- 4*plot_row + sample_num * 0.4
		w_png <- 320 * plot_col + sample_num * 40
		h_png <- 320 * plot_row + sample_num * 30
		if (sample_num >= 60){
			w_png <- 320 * plot_row + sample_num * 60
			h_png <- 320 * plot_col + sample_num * 50
		}
	}else{
		w_pdf <- 4*plot_col
		h_pdf <- 4*plot_row
		w_png <- 320 * plot_col
		h_png <- 320 * plot_row
	}
	
		final_cmd=""
	# par(mfrow=c(plot_row, plot_col))
	# par(cex=0.6)
	# par(mar=c(7,4,4,2))
	for (i in unique(gene_partition_assignments)) {
		
		data2 = final_df[final_df$cluster==i,2:ncol(final_df)]
		data3<-data2 %>% gather(key="sample",value = "value",2:ncol(data2))
		data3$sample=factor(data3$sample,levels=data3$sample[!duplicated(data3$sample)])
		df_mean=as.data.frame(tapply(data3$value,data3$sample,mean))
		df_mean <- cbind(rownames(df_mean),df_mean)
		colnames(df_mean)<- c("sample","mean_value")
		p1= ggplot()+geom_line(data=data3,aes(sample,value,group=geneID),color="#C9CBD0")+
			geom_point(data=df_mean,aes(sample,mean_value),color=linecolor)+
			geom_line(data=df_mean,aes(sample,mean_value,group=1),color=linecolor,linetype=linetype)+
			theme(axis.text.x = element_text(family = xtitlefont, 
    			size = xtitlesize, colour = xtitlecolor,  
    			angle = xangle), axis.text.y = element_text(family =ytitlefont , 
    			size = ytitlesize, colour = ytitlecolor)) +labs(title=i,y = ytitle,x="")+
                        theme(plot.title=element_text(hjust=0.5))
		assign(i,p1)
		final_cmd<- paste0(final_cmd,i," + ")
	}
		layout_cmd=paste0("plot_layout(ncol = " , plot_col , ",byrow=TRUE)")
		final_cmd <- paste0(final_cmd,layout_cmd)
		final_plot=eval(parse(text = final_cmd))
		ggsave(file=paste(outdir,"cluster_plots.svg",sep=""),plot=final_plot,width=w_pdf,height=h_pdf)
                ggsave(file=paste(outdir,"cluster_plots.pdf",sep=""),plot=final_plot,width=w_pdf,height=h_pdf)
		#ggsave(file=paste(outdir,"cluster_plots.png",sep=""),plot=final_plot,width=w_pdf/2,height=h_pdf/2)

		png(paste(outdir,"cluster_plots.png",sep=""),width=w_png,height=h_png)
		print(final_plot)
		dev.off()	

		 #svg(file=paste(outdir,"cluster_plots.svg",sep=""),width=w_pdf,height=h_pdf)
		 #final_cmd=""
		 #for (i in unique(gene_partition_assignments)) {
		 #	data2 = final_df[final_df$cluster==i,2:ncol(final_df)]
		 #	data3<-data2 %>% gather(key="sample",value = "value",2:ncol(data2))
		 #	df_mean=as.data.frame(tapply(data3$value,data3$sample,mean))
		 #	df_mean <- cbind(rownames(df_mean),df_mean)
		 #	colnames(df_mean)<- c("sample","mean_value")
		 #	p1= ggplot()+geom_line(data=data3,aes(sample,value,group=geneID),color="#C9CBD0")+
		 #		geom_point(data=df_mean,aes(sample,mean_value),color=linecolor)+
		 #		geom_line(data=df_mean,aes(sample,mean_value,group=1),color=linecolor,linetype=linetype)+
		 #		theme(axis.text.x = element_text(family = xtitlefont, 
		 #			size = xtitlesize, colour = xtitlecolor,  
		 #			angle = xangle), axis.text.y = element_text(family =ytitlefont , 
		 #			size = ytitlesize, colour = ytitlecolor)) +labs(y = ytitle,x="")
		 #	assign(i,p1)
		 #	final_cmd<- paste0(final_cmd,i," + ")
		 #}
		 #	layout_cmd=paste0("plot_layout(ncol = " , plot_col , ",byrow=TRUE)")
		 #	final_cmd <- paste0(final_cmd,layout_cmd)
		 #	print(eval(parse(text = final_cmd)))
		 #	dev.off()
		

	#return(list(data=as.data.frame(final_df),outdir))
	
}

main(conf)
