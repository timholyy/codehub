#!/usr/bin/env Rscript
library(pheatmap) # pheatmap:::cluster_mat
#library(dplyr)

scale_log10 =function(x) {
    x = log10(x+1)
    return(x)
}

scale_mat = function(data,scale){
    if(!(scale %in% c("none","log10"))){
        stop("scale argument shoud take values: 'none' or 'log10'")
    }
    data = switch(scale,none = data, log10 = scale_log10(data))
    return(data)
}

make_group = function(mat, map){
    mat <- cbind(t(mat), map[, 3])
    mat <- aggregate(mat[,1:ncol(mat)-1], by=list(Group=map$V3), FUN=mean)
    rownames(mat) <- mat$Group
    return(t(mat[,2:ncol(mat)]))
}

process_mat = function(mat, map){
    mat = mat[, as.vector(map$V1)]
    colnames(mat) = map$V2
    return(mat)
}

path_join = function(path1, path2){
    return(paste(path1, path2, sep=""))
}

build_group_info = function(info, map){
   # if(group){
    #    group_info = data.frame(data=info, group=info)
    #} else {
        group_info = data.frame(data=I(info))
        group_info =  merge(group_info, map, by.x="data",
         by.y="V2", sort=F)
    #}
    return(group_info)
}

main = function(conf) {

    if (conf != "") {
       source(conf)

       input = exp
#       input = path_join(indir,input)
#       map_file = path_join(indir, map)
       map_file = map
       map_d = read.table(map_file, skip=1, sep="\t",check.names=F)
       primary_data = read.table(input, header=T, sep="\t",check.names=F)
    }
    else {
       primary_data <- read.table(header=T, sep="\t", text=input,check.names=F)
       map_d <- read.table(skip=1, sep="\t", text=map,check.names=F)
    }
       primary_data = process_mat(primary_data, map_d)

       primary_data = primary_data[which(rowSums(primary_data) > 0),]
#if(group){
#    primary_data = make_group(primary_data, map_d)
#}     
       data = scale_mat(primary_data,scale)
       data=as.matrix(data)
       sample_cor = cor(data, method=cor_method, use='pairwise.complete.obs')
       
       mat=round(sample_cor,4)
       cor_data = sample_cor
       #mat_new = cbind(rownames(mat),mat)
       #rownames(sample_cor) <- NULL
       #colnames(sample_cor) <- NULL
       #mat=data.frame(sample_cor)
       #colnames(mat) <- colnames
       #rownames(mat) <- rownames
       #txtdata=cbind(rownames(sample_cor),sample_cor)
       #colnames(txtdata)[1]="Sample"
       #write.table(txtdata,"tmp.txt",quote=F,sep="\t",row.names=F)
       #mat <- read.table("tmp.txt",header=T, sep="\t", check.names=F)
       #rownames(mat) <- mat[,1]
       
       #mat = process_mat(mat, map_d)
       #mat = scale_mat(mat, "none")
         
       

    if(clustering_method!="none"){
    tree_row = pheatmap:::cluster_mat(mat, distance = 
    clustering_distance, method = clustering_method)
    mat = mat[tree_row$order,  , drop = FALSE]
    } 
    else {
    tree_row = ""
    }

    if(clustering_method!="none"){
    tree_col = pheatmap:::cluster_mat(t(mat), distance =
     clustering_distance, method = clustering_method)
    mat = mat[, tree_col$order, drop = FALSE]
    } 
    else {
    tree_col = ""
    }
    
   
    return(list(data=mat, tree_row=tree_row, tree_col=tree_col,group=build_group_info(colnames(mat), 
map_d[,2:3]), cor_data=cor_data,group_order=levels(factor(map_d[,3])),rownames=rownames(mat),colnames=colnames(mat),cor_rownames=rownames(cor_data),cor_colnames=colnames(cor_data)))
 }
