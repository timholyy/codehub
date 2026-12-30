#!/usr/bin/env Rscript

#suppress Messages when library packages
suppressMessages(library("DESeq2"))
suppressMessages(library("dplyr"))
suppressMessages(library("ggplot2"))
suppressMessages(library("plyr"))

#rename origin sample's name
map.dataframe <- function(map) {
    colnames(map) = c("SampleID", "SampleName", "Default")
    rownames(map) = map[,2]
    return(map)
}

#use select sample to filter data
filter.sample <- function(map, fpkm) {
    fpkm = fpkm[, as.vector(map[,1])]
    colnames(fpkm) = map[,2]
    return(fpkm)
}

#number of genes used to calculate plotvalue, default 500
filter.top <- function(topN, fpkm, map) {
    if(topN!="all"){
        topN = as.numeric(topN)
        cts <- fpkm
        #df <-read.table(infile,header=F,row.names=1,nrow=2,colClasses = "character")
        df.names <- colnames(fpkm)
        cts<-as.matrix(cts)
        colnames(cts)=as.vector(df.names)
        coldata=map[,c(3,1)]
        colnames(coldata)=c("condition","sample")
        rownames(coldata)=coldata$sample
        cts=cts[,as.character(coldata[,"sample"])]
        count=as.vector(table(coldata[,"condition"]))
        if(1 %in% count){
            fpkm <- t(scale(t(fpkm)))    
            rv = rowVars(as.matrix(fpkm))
            select = order(rv, decreasing=TRUE)[seq_len(min(topN, length(rv)))]
            fpkm = fpkm[select,]
        }else{
            dds <- DESeqDataSetFromMatrix(countData = round(cts),colData = coldata,design = ~ condition)
            dds <- DESeq(dds)
            rld <- rlogTransformation(dds, blind=TRUE)
            rv <- rowVars(assay(rld))
            select <- order(rv, decreasing = TRUE)[seq_len(min(topN,length(rv)))]
            fpkm <- assay(rld)[select, ]
        }
    }
    return(fpkm)
}

#calculate pca
estimatePLOTvalue <- function(map,fpkm) {
    pca.list = prcomp(t(fpkm))
    pca.data = as.data.frame(pca.list$x)
    pca.data <- data.frame(SampleName = rownames(pca.data),pca.data) %>% left_join(map,by = "SampleName")
    Group = factor(as.character(pca.data[,"Default"]),levels = unique(pca.data[,"Default"]))
    sp = summary(pca.list)
    contribution=sort(rowSums(abs(pca.list$rotation[,1:2]*sp$importance[2,1:2])),decreasing = TRUE)
    contributors=names(contribution)

    if(nrow(map) > 3) {
        plot.data <- data.frame(pca.data[, c("PC1", "PC2", "PC3")], Group = Group)
        rownames(plot.data) = pca.data[,"SampleName"]
        plot.var_explained <- round(100 * sp$importance[2, 1:3], digits=1)
        plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2), mean(df$PC3)))

        plot.x=data.frame("seg1"=pca.list$rotation[contributors,1],"seg2"=pca.list$rotation[contributors,2],seg3=pca.list$rotation[contributors,3])

        plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC2), c(1,2)])
        plot.hulls2 <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC3), c(1,3)])
        plot.hulls3 <- ddply(plot.data, "Group", function(df) df[chull(df$PC2, df$PC3), c(2,3)])

        plot.ellipse <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1,2), type, c_level, segments))
        plot.ellipse2 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1,3), type, c_level, segments))
        plot.ellipse3 <- ddply(plot.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(2,3), type, c_level, segments))

        return(list(
            centroids=plot.centroids,
            data=plot.data,
            ellipse=plot.ellipse,
            ellipse2=plot.ellipse2,
            ellipse3=plot.ellipse3,
            hulls=plot.hulls,
            hulls2=plot.hulls2,
            hulls3=plot.hulls3,
            gene_score=as.data.frame(plot.x),
            var=data.frame(name=names(plot.var_explained), data=plot.var_explained, row.names=NULL)
        ))
    }else{
        plot.data <- data.frame(pca$rotation[, c("PC1", "PC2")], Group = Group)
        rownames(plot.data) = pca.data[,"SampleName"]
        plot.var_explained <- round(100 * sp$importance[2, 1:3], digits=1)
        plot.centroids <- ddply(plot.data, "Group", function(df) c(mean(df$PC1), mean(df$PC2), mean(df$PC3)))

        plot.x=data.frame("seg1"=pca.list$rotation[contributors,1],"seg2"=pca.list$rotation[contributors,2])

        plot.hulls <- ddply(plot.data, "Group", function(df) df[chull(df$PC1, df$PC2), c(1,2)])
        plot.ellipse <- ddply(df.data, "Group", function(df) ggplot2:::calculate_ellipse(df, c(1,2), type, c_level, segments))

        return(list(
            centroids=plot.centroids,
            data=plot.data,
            ellipse=plot.ellipse,
            hulls=plot.hulls,
            gene_score=as.data.frame(plot.x),
            var=data.frame(name=names(plot.var_explained), data=plot.var_explained, row.names=NULL)
        ))
    }
}


main <- function(conf) {
    if( conf != "") {
        source(conf)
        map.data <- read.table(map, header = T)
        fpkm.data <- read.table(input, header = T, sep = "\t", row.names = 1)
        tmp.data<- read.table(input, header = F, sep = "\t", row.names = 1,stringsAsFactors=F)
        colnames(fpkm.data)=tmp.data[1,]

    }else {
        map.data <- read.table(header = T, text = map)
        fpkm.data <- read.table(header = T, sep = "\t", row.names = 1, text = input)
        tmp.data<- read.table(, header = F, sep = "\t", row.names = 1,stringsAsFactors=F,text = input)
        colnames(fpkm.data)=tmp.data[1,]

    }

    map_df = map.dataframe(map.data)
    fpkm_df = filter.sample(map_df, fpkm.data)
    fpkm_df = filter.top(topN, fpkm_df, map_df)
    return(estimatePLOTvalue(map_df,fpkm_df))

}

#argv <- commandArgs(TRUE)
#main(argv[1])
