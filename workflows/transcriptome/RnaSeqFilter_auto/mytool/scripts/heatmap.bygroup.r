#!/usr/bin/Rscript
argv <- commandArgs(TRUE)
#argv=c("-l","Control_vs_Heat","-exp","RPKM.xls","-sample","Control_vs_Heat.sample","-prefix","CS-CK_vs_CS-T")

cat("\n-----------------------------\n[Rscript] DE/heatmap/heatmap.r\n-----------------------------\n")
if(length(argv)<2){
  cat("USAGE:\n\t heatmap.R -l <DE_list> -exp <expression> -sample <sample> -prefix <> -by <group>\n\n")
  cat("      <-l> file of gene list\n")
  cat("    <-exp> TPM/RPKM file\n")
  cat(" <-prefix> outpu file prefix :i.e. heatmap\n")
  cat(" <-sample> [optional] file of list :sample and group, show group name or not, default not show\n\n")
  cat("   <-trend> [optional] run expression trend analysis \n\n")
  quit()
  n
}
library(pheatmap)
sample="FALSE"
trend="FALSE"
for(i in seq(1,length(argv),2)){
  if(argv[i]=="-l"){
    DE_miR_file=argv[i+1]
  }
  if(argv[i]=="-exp"){
    TPM=argv[i+1]
  }
  if(argv[i]=="-sample"){
    sample=argv[i+1]
  }
  if(argv[i]=="-name"){
    name=argv[i+1]
  }
  if(argv[i]=="-prefix"){
    prefix=argv[i+1]
  }
  if(argv[i]=="-trend"){
    trend="TRUE"
  }
  if(argv[i]=="-by"){
    bygroup="TRUE"
  }
  
}

cat("\nDE_miR_file: ",DE_miR_file,"\n")
cat("TPM: ",TPM,"\n")
cat("sample: ",sample,"\n")
cat("prefix: ",prefix,"\n")
pdf1=paste(prefix,".pdf",sep="")
png1=paste(prefix,".png",sep="")
pdf2=paste(prefix,".name.pdf",sep="")
png2=paste(prefix,".name.png",sep="")
txt=paste(prefix,".heatmap.txt",sep="")

miR <- readLines(DE_miR_file)
dg=read.table(sample)
rownames(dg)=dg[,2]
dg[,2]=as.character(dg[,2])
colnames(dg)=c("group","sample")
df <- read.table(TPM, sep = "\t", header = T, stringsAsFactors = F, 
	      check.names = F, quote = "", row.names = 1)
df_raw <- df[rownames(df) %in% miR, colnames(df) %in% rownames(dg)]

#dim(df_raw)
if(dim(df_raw)[1]<2){
	cat("\n\n[ERROR] no expression data in expression file for gene list\n\n")
	q()
	n
}

if(bygroup){
    library(reshape2)
    library(dplyr)
    df_raw = data.frame("Gene_ID" = rownames(df_raw), df_raw)
    bygroup_df = matrix(nrow = nrow(df_raw), ncol = length(unique(dg[,1])))

    for(i in 1:nrow(df_raw)){
        df_raw_line = melt(df_raw[i,], id.vars = "Gene_ID", variable.name = "sample")
        df_raw_line[,"sample"] = as.character(df_raw_line[,"sample"])
        df_raw_line[,"sample"] = gsub("^X", "", df_raw_line[,"sample"])
        df_raw_line = left_join(df_raw_line, dg, by = "sample")

        gene_line = tapply(df_raw_line[,3], df_raw_line[,4], mean)
	bygroup_df[i,][1:length(unique(dg[,1]))] = gene_line
    }
    bygroup_df = data.frame(bygroup_df)
    rownames(bygroup_df) = df_raw[,1]
    colnames(bygroup_df) = names(gene_line)
    df_raw = bygroup_df
}else{
    annotation_col=data.frame(group = dg[colnames(df_raw),])
    rownames(annotation_col) = colnames(df_raw)
}

df_raw<- df_raw %>% select(c("0h","24h_c","24h","48h_c","48h","72h_c","72h"))

df_raw <- log2(df_raw + 1)
df_raw<-t(scale(t(df_raw)))


scale="row" 
#if(dim(df)[2]<3){
scale="none"
#}
df=df_raw
#print(df_raw)
#q()
  
  Genename=TRUE
  Samplename=TRUE

  ch=2
  cw=2
  png_height=0.02084*dim(df)[1] + 0.34855
  png_width=0.09164*dim(df)[2]+0.43669+0.3

  p=pheatmap(df, border_color = NA,
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, fontsize_col=20,
	cellwidth = cw,cellheight=ch,
#	annotation_col=annotation_col,
	show_rownames=Genename,show_colnames=Samplename,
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



 
#  png_width=1.2
#  cw=320/dim(df)[2]
#  ch=330/dim(df)[1]

  png_width=1.2
  cw=320/dim(df)[2]
  ch=1280/dim(df)[1]

  size=300/dim(df)[2]
  if(dim(df)[2]<20){size=15}

  Genename=TRUE
  Samplename=TRUE
  cluster_rows=T
  cluster_cols=F

  png(png1,width=480*png_width,height=1280*png_width)
  pheatmap(df, border_color = NA,
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, 
	cellwidth = cw,cellheight=ch,
#	annotation_col=annotation_col,
	fontsize_col=size,
	cluster_rows=cluster_rows,
	cluster_cols=cluster_cols,
	show_rownames=Genename,show_colnames=Samplename)
  dev.off()
  pdf(pdf1, width = 7*png_width, height = 20*png_width,onefile=F)
  pheatmap(df, border_color = NA, 
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, 
	cellwidth = cw,cellheight=ch,
#	annotation_col=annotation_col,
	fontsize_col=size,
	cluster_rows=cluster_rows,
	cluster_cols=cluster_cols,
	show_rownames=Genename,show_colnames=Samplename)
  dev.off()


if(trend ){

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
			show_rownames=Genename,show_colnames=Samplename)
		  dev.off()
		  pdf(pdf1, width = 7*png_width, height = 7*png_width,onefile=F)
		  pheatmap(df, border_color = NA, 
			color = colorRampPalette(c("green", "black", "red"))(255), 
			scale = scale, 
			cellwidth = cw,cellheight=ch,
			annotation_col=annotation_col,fontsize_col=size,
			annotation_row=annotation_row,
			#annotation_colors=annotation_colors,
			show_rownames=Genename,show_colnames=Samplename)
		  dev.off()
		
	}	
	data = as.matrix(data)
#	data=t(scale(t(data)))
        final_df = data.frame()
	files=c()
	 for (i in unique(gene_partition_assignments)) {
	     partition_i = gene_partition_assignments[gene_partition_assignments == i]
	     partition_data = data[names(partition_i),,drop=F]
	     outfile = paste(prefix,  i, "_log2_scaled_fpkm.matrix", sep='')
	     files=c(files,outfile)
	     write.table(partition_data, file=outfile, quote=F, sep="\t")

	     # add all genes of all clusters to final_df	
             partition_df = cbind(data.frame(cluster=i, geneID=rownames(partition_data)), partition_data)
	     final_df = rbind(final_df, partition_df)
	 }
	names(files)=unique(gene_partition_assignments)

	# write final_df
	write.table(final_df, file=paste(prefix, "cluster.txt", sep="_"), quote=F, sep="\t", row.names = FALSE)

	pdf(file=paste(prefix,"cluster_plots.pdf",sep="_"))
	par(mfrow=c(3, 3))
	par(cex=0.6)
	par(mar=c(7,4,4,2))
	for (i in unique(gene_partition_assignments)) {
	    data = read.table(files[i], header=T, row.names=1)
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

        png(file=paste(prefix,"cluster_plots.png",sep="_"))
        par(mfrow=c(3, 3))
        par(cex=0.6)
        par(mar=c(7,4,4,2))
	t=0
        for (i in unique(gene_partition_assignments)) {
            data = read.table(files[i], header=T, row.names=1)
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
