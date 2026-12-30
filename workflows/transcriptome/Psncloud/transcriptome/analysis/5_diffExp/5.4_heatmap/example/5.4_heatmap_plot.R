#!/usr/bin/env Rscript

library(pheatmap) # pheatmap:::cluster_mat
library(ggplot2) # pheatmap:::cluster_mat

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
    s = t(scale( t(x) , T , T))
    return(s[!is.na(s[,1]),])
}
scale_cols = function(x){
    s = scale( x , T , T)
    return(s[!is.na(s[1,]),])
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



color.ls <- list(
    'NPG' = c(
        "#E54B34", "#4CBAD4", "#009F86", "#3B5387", "#F29A7F", "#8491B3", "#91D1C1",
		"#DC0000", "#7E6047", "#CCCCCC", "#BC8B83", "#33ADAD", "#347988", "#9F7685",
		"#C1969A", "#8BB0BB", "#CE8662", "#B04929", "#A59487", "#E3907E", "#D46F5B",
		"#41B4C1", "#278C87", "#726486", "#DA988C", "#88A0B7", "#B9AC91", "#C63517",
		"#927A66", "#DBAEA4", "#97A4AB", "#21A69A", "#3A6688", "#C98882", "#A593A7",
		"#8EC0BE", "#D85935", "#985738", "#B9AFA9", "#E67059", "#E5BFB9", "#B2CED4",
		"#779F99", "#747A87", "#F2DCD5", "#A7ABB3", "#C1D1CD", "#DCA5A5", "#7E7770",
		"#CCCCCC"
    ),
    'NEJM' = c(
		"#BB3B28", "#0072B4", "#E08626", "#1F854D", "#7876B1", "#6E99AC", "#DC91FF",
		"#ED4C97", "#905B6E", "#A07C74", "#928A3C", "#587F7F", "#7487AF", "#A897D5",
		"#E970C9", "#D6435F", "#A86463", "#7C7E95", "#BA9554", "#52826E", "#858BB0",
		"#99A2C1", "#E39AE4", "#E26E95", "#747291", "#C2916E", "#6E8856", "#758298",
		"#8198AE", "#CCAAEA", "#EC82BF", "#C96265", "#BB7B72", "#5A93B4", "#E0B383",
		"#528569", "#9494B1", "#8DA3AC", "#EEC8FF", "#ED9DC2", "#90767F", "#A08E8A",
		"#928E67", "#6C7F7F", "#929BAF", "#BFB6D5", "#E9ACD9", "#D68D9B", "#A88686",
		"#898A95"
    ),
    'JAMA' = c(
		"#374D54", "#DF8E44", "#00A0D4", "#B24645", "#79AE97", "#6A6599", "#7F796B",
		"#8E6E4F", "#A7988E", "#91778A", "#A07F6C", "#748998", "#776E82", "#5C6360",
		"#655E52", "#C6946A", "#6F8CAF", "#AB6558", "#779C98", "#71698D", "#6E6D65",
		"#B67E4A", "#7B9DB1", "#A56167", "#919781", "#6F7798", "#7C7376", "#49585A",
		"#465154", "#DFB792", "#6ABAD4", "#B27C7B", "#93AEA3", "#827F99", "#7F7C75",
		"#8E7E6F", "#A7A09B", "#91848E", "#A09086", "#869198", "#7D7882", "#606362",
		"#65625C", "#C6AD98", "#8F9EAF", "#AB8882", "#8A9C9A", "#7F7B8D", "#6E6E6A",
		"#B69A80"
    ),
    'Lancet' = c(
		"#00468B", "#EC0000", "#41B43F", "#0099B3", "#925E9F", "#FDAE91", "#AC002A",
		"#ACB6B6", "#9E3B4F", "#B2811E", "#40A67D", "#6B7EA9", "#C98599", "#D7675A",
		"#B86E6B", "#6A7BA1", "#6E4D6D", "#D1793E", "#5EAD73", "#6694AE", "#AE80A1",
		"#EAA392", "#B46264", "#949CAB", "#C65356", "#8D9D4B", "#4D9F9B", "#8A7CA4",
		"#E3ABA9", "#C26161", "#B69C9A", "#596D96", "#46688B", "#EC7676", "#7BB47A",
		"#5AA6B3", "#997F9F", "#FDD6C7", "#AC566B", "#B1B6B6", "#9E6D76", "#B29A68",
		"#73A692", "#8A93A9", "#C9A7B1", "#D79F99", "#B89392", "#868EA1", "#6E5E6E",
		"#D1A588"
    ),
    'AAAS' = c(
		"#3A4892", "#ED0000", "#008B45", "#631879", "#00817F", "#BA0020", "#5F549A",
		"#A10055", "#7F807F", "#A93B52", "#9F6D25", "#545A62", "#50557D", "#8A5C4E",
		"#9A3C5D", "#883A77", "#96546A", "#626489", "#7E4372", "#C85113", "#407354",
		"#5C3B7B", "#657167", "#AC293F", "#774989", "#9D3860", "#727285", "#CC2C31",
		"#6E7E35", "#5E3F6D", "#3C6C7E", "#A54137", "#83497B", "#962866", "#8D6B75",
		"#51568D", "#666D92", "#ED7777", "#468B68", "#6E4979", "#418180", "#BA5D6D",
		"#7D779A", "#A1517B", "#808080", "#A9727D", "#9F8662", "#5B5E62", "#67697D",
		"#8A736C"
    ),
    'report' = c(
		"#BF5A17", "#F0017F", "#386CB0", "#FDBF85", "#BEADD3", "#7FC97F", "#FA7F72",
		"#666666", "#B4B1B1", "#D8434F", "#A95597", "#AA949D", "#E1B6AD", "#A2BCAA",
		"#C7A978", "#B1746C", "#8C8A8A", "#C28665", "#CC5036", "#CE3F8A", "#7B7FA7",
		"#EFBB9A", "#B1B5BF", "#A7BA7B", "#D67A6F", "#787878", "#BE9B8A", "#E42F67",
		"#7D63A3", "#D4A992", "#D0B2C1", "#92C394", "#E29675", "#8C6D69", "#A09D9D",
		"#C27140", "#BF8C6B", "#F079B7", "#748EB0", "#FDDEC1", "#C9C0D3", "#A4C9A4",
		"#FABCB6", "#666666", "#B4B3B3", "#D88D93", "#A97FA0", "#AA9FA3", "#E1CCC7",
		"#AFBCB3"
    ),
    'DEF' = c(
		"#FF6600", "#FFFF66", "#009966", "#FF6666", "#666600", "#CCFFCC", "#669933",
		"#339966", "#FFB637", "#9ACB68", "#A78A65", "#B26B39", "#9BAF69", "#99CA7E",
		"#52984E", "#B0893E", "#FFAC57", "#D3E587", "#7A9371", "#D88671", "#83894D",
		"#BEE4B4", "#6C9857", "#849262", "#FFE47A", "#77B27A", "#D49281", "#8C723C",
		"#BDD6A8", "#8BB16F", "#5A986A", "#D99353", "#FFB380", "#FFFFB3", "#4D9980",
		"#FFB3B3", "#666633", "#E6FFE6", "#809966", "#669980", "#FFDB9B", "#B3CB9A",
		"#A79986", "#B28F76", "#A5AF8C", "#B2CAA4", "#759873", "#B09C77", "#FFD6AB",
		"#DCE5B6"
    )
)

color.continuous.ls <- list(
    'RBG' = c('#00FF00', '#000000', '#FF0000'),
    'BrBG' = c('#8C510A', '#F5F1E7', '#01665E'),
    'PiYG' = c('#C51B7D', '#F8F0F4', '#4D9221'),
    'RdBu' = c('#B2182B', '#F8EFE9', '#2166AC'),
    'bl2rd' = c('#0000FF', '#FFFFFF', '#FF0000'),
    'gnbu' = c('#084081', '#6AC1C8', '#F7FCF0'),
    'matlablike' = c('#0000AA', '#A1FFDB', '#AA0000'),
    'Gwr' = c('#0000FF', '#ffffff', '#FF0000'),
    'Bwr' = c('#3399CC', '#ffffff', '#FF6666')
)


main = function(conf){
    if(conf != ""){
        # Main begin
        source(conf)
        map_d <- read.table(map, skip=1, sep="\t",check.names=F)
    }else{
        map_d <- read.table(skip=1, sep="\t", text=map,check.names=F)
    }

    if ( analysis){
        if(conf != ""){
            # Main begin
            mat <- read.table(exp, header=T, sep="\t",check.names=F)
            mat2 <- read.table(exp, header=F, sep="\t",check.names=F,stringsAsFactors=F)
            colnames(mat)=mat2[1,]
        } else {
            mat <- read.table(header=T, sep="\t", text=exp,check.names=F)
            mat2 <- read.table(header=F, sep="\t", text=exp,check.names=F,stringsAsFactors=F)
            colnames(mat)=mat2[1,]
        }
        rm(mat2)
        mRNA=getmRNA(dIn)
        if(length(mRNA) > 10000 ){
            mRNA=sample(mRNA,10000)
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
        # 保存矩阵
        outdata=cbind(rownames(mat),mat)
        colnames(outdata)[1]="ID"
        write.table(outdata, path_join(dOut,"heatmap.xls"),row.names = FALSE,quote=F, sep="\t")
#        write.table(mRNA, path_join(dOut,"heatmap.xls"),row.names = FALSE,quote=F, sep="\t")
    }else {
        mat=read.table(path_join(dOut,"heatmap.xls"),header=T, row.names = 1,quote='', sep="\t")
        mat2=read.table(path_join(dOut,"heatmap.xls"),header=F, row.names = 1,quote='', sep="\t")
	    colnames(mat)=mat2[1,]
	    rm(mat2)
    }
    
    annotation_col=data.frame()
    if(show_annotation){
        annotation_col=data.frame(group = map_d[,3])
        rownames(annotation_col) = map_d[,2]
    }

    heatmap_fil=color.continuous.ls[[heatmap_fil]]
    col=colorRampPalette(heatmap_fil)(255)

    if(clustering_method =="none"){
        cluster_rows = FALSE
        cluster_cols = FALSE
    } 

    if (!angle_col %in% c(270, 0, 45, 90, 315)){
        angle_col=270
    }
    #基因数目大于100时，不可显示基因名和数字
    #if(nrow(mat) > 100){
    #    show_rownames = FALSE
    #    display_numbers = FALSE
    #}
    
    
    cellheight=NA
    cellwidth=NA

    #if(!show_tree){
    #    treeheight_row=0
    #    treeheight_col=0
    #}

    heatmap_plot=pheatmap(mat, color = col , scale = "none",border_color='NA',
        cellwidth = cellwidth, cellheight = cellheight, 
        cluster_rows = cluster_rows ,
        cluster_cols = cluster_cols, clustering_distance_rows = clustering_distance,
        clustering_distance_cols = clustering_distance, clustering_method = clustering_method ,
        #cutree_cols = cutree_cols, cutree_rows = cutree_rows,
        treeheight_row = treeheight_row, treeheight_col = treeheight_col , legend = legend ,
        annotation_col = annotation_col, #annotation_colors = annotation_colors, 
        annotation_legend = annotation_legend,
        show_rownames = show_rownames, show_colnames = show_colnames, main = main,
        fontsize = fontsize, fontsize_row = fontsize_row, fontsize_col = fontsize_col,
        angle_col = angle_col, display_numbers = display_numbers ,
        number_format = "%.2f", number_color = "grey30", fontsize_number = fontsize_number*0.8
    )
    ggsave(path_join(dOut,"heatmap.pdf"),heatmap_plot,width=file_width,height=file_height)
    ggsave(path_join(dOut,"heatmap.png"),heatmap_plot,width=file_width,height=file_height)


}



args<-commandArgs(TRUE)

if (length(args) > 0){
	conf=args[1]
	main(conf)
}

