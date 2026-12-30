#!/usr/bin/Rscript
suppressMessages(library("optparse"))
suppressMessages(library("pheatmap"))

argv <- commandArgs(TRUE)

option_list <- list(
    make_option(c("-l", "--list"), help="deg list"),
    make_option(c("-e", "--exp"), help="fpkm"),
    make_option(c("-g", "--group"), help="group info, eg. group tab sample"),
    make_option(c("-p", "--prefix"), help="prefix of output"),

    make_option(c("-o", "--order"), help="sample order"),
    make_option(c("-c", "--cex"), default=0.6, help="picture cex"),

    make_option("--trend", action="store_true", default=F, help="trend"),
    make_option("--notCenter", action="store_true", default=F, help="fpkm not center"),
    make_option("--notScale", action="store_true", default=F, help="fpkm not scale"),
    make_option("--notRow", action="store_true", default=F, help="not cluster row"),
    make_option("--notCol", action="store_true",default=F, help="not cluster col"),
    make_option("--ShowGene", action="store_true", default=F, help="not show gene name"),
    make_option("--notShowSample", action="store_true", default=F, help="not show sample name")
)

if(length(argv)==0){
    print("Usage: Rscript heatmap.r -h|--help ")
    quit()
}

opt <- parse_args(OptionParser(
    usage = "usage: %prog [options]",
    option_list = option_list,
    add_help_option = T,
    description="\nDecription: Script for heatmap\n"))

####################################################################

cat("\nListFile: ",opt$list,"\n")
cat("FPKM: ",opt$exp,"\n")
cat("group: ",opt$group,"\n")
cat("prefix: ",opt$prefix,"\n")

pdf1=paste(opt$prefix,".pdf",sep="")
png1=paste(opt$prefix,".png",sep="")
pdf2=paste(opt$prefix,".name.pdf",sep="")
png2=paste(opt$prefix,".name.png",sep="")
txt=paste(opt$prefix,".heatmap.txt",sep="")

list <- readLines(opt$list)
dg=read.table(opt$group,row.names=2)
df <- read.table(opt$exp, sep = "\t", header = T, stringsAsFactors = F, 
	      check.names = F, quote = "", row.names = 1)
df <- df[which(rowSums(df)>0),]
df <- log2(df + 1)
df<-t(scale(t(df),center=!opt$notCenter, scale=!opt$notScale))
df_raw <- df[rownames(df) %in% list, colnames(df) %in% rownames(dg)]

if("order" %in% names(opt)){
	order=unlist(strsplit(opt$order," +"))
	df_raw <- subset(df_raw,select=order)
}



if(dim(df_raw)[1]<2){
	cat("\n\n[ERROR] no expression data in expression file for gene list\n\n")
	q()
}

annotation_col=data.frame(group = dg[colnames(df_raw),])
rownames(annotation_col) = colnames(df_raw)
scale="row" 
#if(dim(df)[2]<3){
scale="none"
#}
df=df_raw
#head(df,n=2)


  ch=2
  cw=2
  png_height=0.02084*dim(df)[1] + 0.34855
  png_width=0.09164*dim(df)[2]+0.43669+0.3

  p=pheatmap(df, border_color = NA,
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, fontsize_col=20,
	cellwidth = cw,cellheight=ch,
	annotation_col=annotation_col,
	show_rownames=opt$ShowGene,show_colnames=!opt$notShowSample,
	filename=png2,
	width=50,
	height=100
	)
# dev.off()
save(list=ls(all=TRUE), file="heatmap.RData")

  order_row=p[[1]][[3]]
  labels_row=p[[1]][[4]]
  order_col=p[[2]][[3]]
  labels_col=p[[2]][[4]]
  df_tmp=data.frame(Sample=labels_row[order_row])
  df_tmp=cbind(df_tmp,df[labels_row[order_row],labels_col[order_col]])
  write.table(df_tmp,txt,quote=F,sep="\t",row.names=F)



 
  png_width=1.2
  cw=320/dim(df)[2]
  ch=330/dim(df)[1]
  size=300/dim(df)[2]
  if(dim(df)[2]<20){size=15}
  Genename=FALSE
  Samplename=TRUE
  png(png1,width=480*png_width,height=480*png_width)
  pheatmap(df, border_color = NA,
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, 
	cellwidth = cw,cellheight=ch,
	cluster_rows = !opt$notRow,cluster_cols = !opt$notCol,
	annotation_col=annotation_col,fontsize_col=size,
	show_rownames=opt$ShowGene,show_colnames=!opt$notShowSample)
  dev.off()
  pdf(pdf1, width = 7*png_width, height = 7*png_width,onefile=F)
  pheatmap(df, border_color = NA, 
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, 
	cellwidth = cw,cellheight=ch,
	cluster_rows = !opt$notRow,cluster_cols = !opt$notCol,
	annotation_col=annotation_col,fontsize_col=size,
	show_rownames=opt$ShowGene,show_colnames=!opt$notShowSample)
  dev.off()


if(opt$trend ){

	data=df_raw
	t_row=p$tree_row

	gene_partition_assignments <- cutree(as.hclust(t_row), k=9)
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
#	annotation_colors=list(cluster=rainbow(9),group=rainbow(length(unique(annotation_col$group))))
	rownames(annotation_row)=t_row$labels[t_row$order]

	{
		  Genename=TRUE
		  Samplename=TRUE

		  ch=10
		  cw=44
		  png_height=0.02084*dim(df)[1] + 0.34855
		  png_width=0.09164*dim(df)[2]+0.43669+0.3


		  order_row=p[[1]][[3]]
		  labels_row=p[[1]][[4]]
		  order_col=p[[2]][[3]]
		  labels_col=p[[2]][[4]]
		  df_tmp=data.frame(Sample=labels_row[order_row])
		  df_tmp=cbind(df_tmp,df[labels_row[order_row],labels_col[order_col]])
		  write.table(df_tmp,txt,quote=F,sep="\t",row.names=F)



		 
		  png_width=1.2
		  cw=320/dim(df)[2]
		  ch=330/dim(df)[1]
		  size=300/dim(df)[2]
		  if(dim(df)[2]<20){size=15}
		  Genename=FALSE
		  Samplename=TRUE
		  png(png1,width=480*png_width,height=480*png_width)
		  pheatmap(df, border_color = NA,
			color = colorRampPalette(c("green", "black", "red"))(255), 
			scale = scale, 
			cellwidth = cw,cellheight=ch,
			annotation_col=annotation_col,fontsize_col=size,
			annotation_row=annotation_row,
			#annotation_colors=annotation_colors,
			cluster_rows = !opt$notRow,cluster_cols = !opt$notCol,
			show_rownames=opt$ShowGene,show_colnames=!opt$notShowSample)
		  dev.off()
		  pdf(pdf1, width = 7*png_width, height = 7*png_width,onefile=F)
		  pheatmap(df, border_color = NA, 
			color = colorRampPalette(c("green", "black", "red"))(255), 
			scale = scale, 
			cellwidth = cw,cellheight=ch,
			annotation_col=annotation_col,fontsize_col=size,
			annotation_row=annotation_row,
			#annotation_colors=annotation_colors,
			cluster_rows = !opt$notRow,cluster_cols = !opt$notCol,
			show_rownames=opt$ShowGene,show_colnames=!opt$notShowSample)
		  dev.off()
		
	}	
	data = as.matrix(data)
#	data=t(scale(t(data)))
        final_df = data.frame()
	files=c()
	 for (i in unique(gene_partition_assignments)) {
	     partition_i = gene_partition_assignments[gene_partition_assignments == i]
	     partition_data = data[names(partition_i),,drop=F]
	     outfile = paste(opt$prefix,  i, "_log2_scaled_fpkm.matrix", sep='')
	     files=c(files,outfile)
	     write.table(partition_data, file=outfile, quote=F, sep="\t")

	     # add all genes of all clusters to final_df	
             partition_df = cbind(data.frame(cluster=i, geneID=rownames(partition_data)), partition_data)
	     final_df = rbind(final_df, partition_df)
	 }
	names(files)=unique(gene_partition_assignments)

	# write final_df
	write.table(final_df, file=paste(opt$prefix, "cluster.txt", sep="_"), quote=F, sep="\t", row.names = FALSE)

	pdf(file=paste(opt$prefix,"cluster_plots.pdf",sep="_"))
	par(mfrow=c(3, 3))
	par(cex=opt$cex)
	par(mar=c(7,4,4,2))
	for (i in unique(gene_partition_assignments)) {
	    data = read.table(files[i], header=T, row.names=1, check.names = F)
	    ymin = min(data); ymax = max(data);
	    plot_label = i
	    plot(as.numeric(data[1,]), type='l', ylim=c(ymin,ymax), main=plot_label, col='lightgray', xaxt='n', xlab='', ylab='centered log2(fpkm+1)')
	    axis(side=1, at=1:length(data[1,]), labels=colnames(data), las=2)
	    for(r in 2:length(data[,1])) {
		points(as.numeric(data[r,]), type='l', col='lightgray')
	    }
	    points(as.numeric(colMeans(data)), type='o', col='blue')
	}
	dev.off()

        png(file=paste(opt$prefix,"cluster_plots.png",sep="_"))
        par(mfrow=c(3, 3))
        par(cex=opt$cex)
        par(mar=c(7,4,4,2))
	t=0
        for (i in unique(gene_partition_assignments)) {
            data = read.table(files[i], header=T, row.names=1, check.names = F)
            ymin = min(data); ymax = max(data);
            plot_label = i
            plot(as.numeric(data[1,]), type='l', ylim=c(ymin,ymax), main=plot_label, col='lightgray', xaxt='n', xlab='', ylab='centered log2(fpkm+1)')
            axis(side=1, at=1:length(data[1,]), labels=colnames(data), las=2)
            for(r in 2:length(data[,1])) {
                points(as.numeric(data[r,]), type='l', col='lightgray')
            }
            points(as.numeric(colMeans(data)), type='o', col='blue')
	    t=t+1
	    if(t>8){break}
        }
        dev.off()
}
