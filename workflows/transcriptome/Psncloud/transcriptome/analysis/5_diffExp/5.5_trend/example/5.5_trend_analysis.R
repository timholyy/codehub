#!/usr/bin/env Rscript

library(pheatmap) 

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
    mat <- cbind(t(mat), map[, 3])
    mat <- aggregate(mat[,1:ncol(mat)-1], by=list(Group=map$V3), FUN=mean)
    rownames(mat) <- mat$Group
    return(t(mat[,2:ncol(mat)]))
}
make_log10 = function(x){
	x[x > 0] = log10(x[x > 0])
    return(x)
}

getmRNA = function(DE_dir){
    file_names <- dir(DE_dir, pattern = "*_vs_*", recursive = F, full.names = T)

    df <- read.table(file_names[1],sep="\t",header=T,quote = "")
    df <- data.frame(df$id,df$Regulation)
    colnames(df) <- c("id","Regulation")
    if(length(file_names)>1){
    for (i in 2:length(file_names)) {
    df_add <- read.table(file_names[i],sep="\t",header=T,quote = "")
    df_add <- data.frame(df_add$id,df_add$Regulation)
    colnames(df_add) <- c("id","Regulation")
    df <- rbind(df, df_add)}}

    mRNA <- subset(df,Regulation != "Nodiff",select=c(id))
    mRNA <- as.character(mRNA[!duplicated(mRNA$id),])
    #write.table(mRNA,file = "list_test")
    return(mRNA)
}

main = function(conf){

	if(conf != ""){
		source(conf)
		mRNA <- getmRNA(DE_dir)
		df = read.table(fpkm, sep = "\t", header = T, stringsAsFactors = F, 
	     check.names = F, quote = "", row.names = 1)
		dg = read.table(map, skip=1,sep="\t",check.names=F)
	} else {
		mRNA <- getmRNA(DE_dir)
		df = read.table( sep = "\t", header = T, stringsAsFactors = F, text=fpkm,
	     check.names = F, quote = "", row.names = 1)
		dg = read.table(skip=1, sep="\t",text=map,check.names=F)
	}
	# mat row > 0
	df = df[which(rowSums(df) > 0),]
	# subcluster
	subcluster = subcluster
	
	# data_processing
	if(data_processing != 0){
		df = make_group(df, dg)
	#} else if(data_processing == "log10"){
	#	df = make_log10(df)
	}else {
		df=df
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

	 for (i in unique(gene_partition_assignments)) {
	     partition_i = gene_partition_assignments[gene_partition_assignments == i]
	     partition_data = data[names(partition_i),,drop=F]	
         partition_df = cbind(data.frame(cluster=i, geneID=rownames(partition_data)), partition_data)
	     final_df = rbind(final_df, partition_df)
	 }

	# write final_df
	write.table(final_df, file=paste(outdir, "cluster.xls", sep=""), quote=F, sep="\t", row.names = FALSE)
	return(list(data=as.data.frame(final_df),outdir))
	
	
}

