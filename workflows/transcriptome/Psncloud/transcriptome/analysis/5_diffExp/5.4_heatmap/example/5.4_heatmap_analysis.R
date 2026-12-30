#!/usr/bin/env Rscript

library(pheatmap) # pheatmap:::cluster_mat

getmRNA = function(DE_dir){
    file_names <- dir(DE_dir, pattern = "*_vs_*", recursive = F, full.names = T)

    df <- read.table(file_names[1],sep="\t",header=T,quote = "")
    df <- data.frame(df$id,df$Regulation)
    colnames(df) <- c("id","Regulation")
    
    if(length(file_names)!=1){
    for (i in 2:length(file_names)) {
    df_add <- read.table(file_names[i],sep="\t",header=T,quote = "")
    df_add <- data.frame(df_add$id,df_add$Regulation)
    colnames(df_add) <- c("id","Regulation")
    df <- rbind(df, df_add)}}
    else {
    df = df}

    mRNA <- subset(df,Regulation != "Nodiff",select=c(id))
    mRNA <- as.character(mRNA[!duplicated(mRNA$id),])
    
    #write.table(mRNA,file = "list_test")
    return(mRNA)
}
scale_rows = function(x){
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m) / s)
}

scale_log10 = function(x){
    x = log10(x+1)
    return(x)
}

scale_mat = function(mat, scale){
    if(!(scale %in% c("none", "log10", "column","row"))){
        stop("scale argument shoud take values: 'none','log10', 'column' or 
        'row'")
    }
    mat = switch(scale, none = mat, log10 = scale_log10(mat),column = scale_cols(mat), 
    row = scale_rows(mat))
    return(mat)
}

#组内求均值
make_group = function(mat, map){
    mat <- cbind(t(mat), map[, 3])
    mat <- aggregate(mat[,1:ncol(mat)-1], by=list(Group=map$V3),
     FUN=mean)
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

build_group_info = function(info, map, group){
    if(group){
        group_info = data.frame(data=info, group=info)
    } else {
        group_info = data.frame(data=I(info))
        group_info =  merge(group_info, map, by.x="data",
         by.y="V2", sort=F)
    }
    return(group_info)
}

main = function(conf){

if(conf != ""){

# Main begin
source(conf)




#df <- read.table(TPM, sep = "\t", header = T, stringsAsFactors = F, 
#	      check.names = F, quote = "", row.names = 1)
#df <- log2(df + 1)
#df<-t(scale(t(df)))


input = exp
#input = path_join(indir, input)
#map_file = path_join(indir, map)
map_file = map
#DE_file = path_join(indir, DE)
mat <- read.table(input, header=T, sep="\t",check.names=F)
map_d <- read.table(map_file, skip=1, sep="\t",check.names=F)
} else {
mat <- read.table(header=T, sep="\t", text=input,check.names=F)
map_d <- read.table(skip=1, sep="\t", text=map,check.names=F)
}
mRNA=getmRNA(dIn)

if(nrow(as.data.frame(mRNA))>500)
{
 mRNA=sample(mRNA,500)
}

rownames(mat) <- mat[,1]
mat <- mat[rownames(mat) %in% mRNA,]
# Process mat
mat = process_mat(mat, map_d)

# mat row > 0
mat = mat[which(rowSums(mat) > 0),]

# Make group
if(group){
    mat = make_group(mat, map_d)
}

# Scale
mat = scale_mat(mat, scale)
mat_sort=mat
#write.table(mat,file="output/heatmap.xls",quote=F,sep="\t")
# Do clustering
if(clustering_method_rows!="none"){
    tree_row = pheatmap:::cluster_mat(mat, distance = 
    clustering_distance_rows, method = clustering_method_rows)
    mat = mat[tree_row$order, , drop = FALSE]
#    tree_row = write_tree(tree_row, "")
} else {
    tree_row = ""
}

if(clustering_method_cols!="none"){
    tree_col = pheatmap:::cluster_mat(t(mat), distance =
     clustering_distance_cols, method = clustering_method_cols)
    mat = mat[, tree_col$order, drop = FALSE]
#    tree_col = write_tree(tree_col, "")
} else {
    tree_col = ""
}

# Write Heatmap data
outdata=cbind(rownames(mat),mat)
colnames(outdata)[1]="ID"
write.table(outdata, path_join(outdir,"heatmap.xls"),row.names = FALSE,quote=F, sep="\t")

return(list(data=as.data.frame(mat), tree_row=tree_row, 
tree_col=tree_col, group=build_group_info(colnames(mat), 
map_d[,2:3], group), mat_sort=as.data.frame(mat_sort),
    group_order=levels(factor(map_d[,3]))))
}
