#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(dplyr))

## modified by VennDiagram:::make.truth.table
make.table <- function(x, method)
{
    if (is.null(names(x)) || any(c(NA, "") %in% names(x)) || 
        (length(unique(names(x))) != length(names(x)))) {
        warning("fixing missing, empty or duplicated names.")
        nx <- if (is.null(names(x))) 
            seq_along(x)
        else names(x)
        names(x) <- make.names(nx, unique = TRUE)
    }
    
    if(method == "venn" & length(x) <= 6) {
        df.tf <- do.call(expand.grid, lapply(seq_along(x), function(.) c(TRUE, FALSE)))
    } else if(method == "flower" | (method == "venn" & length(x) > 6)) {
        df.tf <- data.frame(rbind(rep(TRUE, length(x)),diag(TRUE, length(x))))
    }       

    setNames(df.tf, names(x))
}

## modified by VennDiagram::get.venn.partitions
get.partitions <- function (x, force.unique = TRUE, keep.elements = TRUE, hierarchical = FALSE, method = "venn") 
{
    stopifnot(typeof(x) == "list")
    stopifnot(typeof(force.unique) == "logical")
    emptyInds <- unlist(lapply(x, is.null))
    if (any(emptyInds)) {
        warning("removing NULL elements in list.")
        x <- x[!emptyInds]
    }

    out <- make.table(x, method)
    names(x) <- names(out)
    if (force.unique) {
        x <- lapply(x, unique)
    }
    else {
        x <- lapply(x, function(xRow) {
            ret <- data.frame(x = xRow)
            ret <- cbind(ret, 1)
            colnames(ret) <- c("x", "n")
            ret <- aggregate(ret, by = list(ret$x), FUN = sum)
            ret$x <- ret$Group.1
            ret$Group.1 <- NULL
            return(ret)
        })
    }
    out <- out[apply(out, 1, any), ]
    setNames <- apply(out, 1, function(categories) {
        include <- paste(names(x)[categories], collapse = "∩")
        if (all(categories)) {
            return(include)
        }
        include <- paste0("(", include, ")")
        exclude <- paste0("(", paste(names(x)[!categories], collapse = "∪"), 
            ")")
        paste(include, exclude, sep = "<U+2216>")
    })
    if (force.unique) {
        setValues <- apply(out, 1, function(categories) {
            include <- Reduce(intersect, x[categories])
            exclude <- Reduce(union, x[!categories])
            setdiff(include, exclude)
        })
    }
    else {
        if (hierarchical) {
            setValues <- apply(out, 1, function(categories) {
                include <- Reduce(intersect, lapply(x[categories], 
                  function(z) z$x))
                intData <- do.call(rbind, x[categories])
                intSum <- aggregate(intData, by = list(intData$x), 
                  min)
                intSum$x <- intSum$Group.1
                intSum$Group.1 <- NULL
                intInds <- intSum$x %in% include
                intSum <- intSum[intInds, ]
                if (all(categories)) {
                  return(rep.int(intSum$x, intSum$n))
                }
                unionData <- do.call(rbind, x[!categories])
                unionSum <- aggregate(unionData, by = list(unionData$x), 
                  max)
                unionSum$x <- unionSum$Group.1
                unionSum$Group.1 <- NULL
                overlapEle <- intersect(unionSum$x, intSum$x)
                intSum[match(overlapEle, intSum$x), 2] <- pmax(intSum[match(overlapEle, 
                  intSum$x), 2] - unionSum[match(overlapEle, 
                  unionSum$x), 2], 0)
                return(rep.int(intSum$x, intSum$n))
            })
        }
        else {
            setValues <- apply(out, 1, function(categories) {
                include <- Reduce(intersect, lapply(x[categories], 
                  function(z) z$x))
                exclude <- Reduce(union, lapply(x[!categories], 
                  function(z) z$x))
                y <- setdiff(include, exclude)
                totalData <- do.call(rbind, x[categories])
                totalSum <- aggregate(totalData, by = list(totalData$x), 
                  sum)
                totalSum$x <- totalSum$Group.1
                totalSum$Group.1 <- NULL
                xInds <- totalSum$x %in% y
                totalSum <- totalSum[xInds, ]
                return(rep.int(totalSum$x, totalSum$n))
            })
        }
    }
    setEle <- as.matrix(setValues)
    setNum <- unlist(lapply(setValues, length))
    #out <- cbind(out, setNames)
    out <- cbind(out, setNum)
    out <- cbind(out, setEle)
    #colnames(out)[(ncol(out) - 2):(ncol(out))] <- c("..set..", 
    colnames(out)[(ncol(out) - 1):(ncol(out))] <- c(
        "..count..", "..values..")
    if (!keep.elements) {
        #out <- out[, -(ncol(out) - 1)]
        out <- out[, -ncol(out)]
    }
    #out$..set.. <- as.character(out$..set..)
    #Encoding(out$..set..) <- "UTF-8"
    return(out)
}

join_path <- function (indir, file){
    return(paste(indir,file,sep="/"))
}

#extract DEG gene in each group, return gene list and write table
getDEG_data<-function (deglist){
    allgroup_genediff = data.frame()
    vennlist = list()
    colname_vector = c()
    for(i in 1:length(deglist)){
        file = deglist[i]
        pair = gsub("(.*).(DESeq|DESeq2|edgeR).xls",'\\1',basename(deglist[i]))
        df1 = read.table(file, sep = "\t", row.names = 1, head = T, quote="",stringsAsFactors=F)
        df2 = subset(df1,Regulation != "Nodiff",select = "Regulation")
        vennlist[[i]] = rownames(df2)

        genediff_colname = c("gene_id", paste(pair,"de",sep="_"), paste(pair,"log2fc",sep="_"), paste(pair,"pvalue",sep="_"))
        genediff = data.frame(as.character(rownames(df1)), df1$Regulation, df1$log2FoldChange, df1$pval)
        colnames(genediff) = genediff_colname
        if(i == 1){
            allgroup_genediff = genediff
        }else{
            allgroup_genediff[,"gene_id"] = as.character(allgroup_genediff[,"gene_id"])
            allgroup_genediff = full_join(allgroup_genediff, genediff, by = "gene_id")
        }
        colname_vector = c(colname_vector,pair)
    }
    allgroup_genediff[is.na(allgroup_genediff)] = "-"
    write.table(allgroup_genediff, file=paste(output,"diff_gene_of_all_groups.xls",sep="/"), sep="\t", na = "-", row.names = F, quote = F)

    names(vennlist) = colname_vector
    return(vennlist)
}


fill_matrix <- function(list){
    mat <- matrix("", nrow = max(vapply(list, length, 0)), ncol = length(list))

    for(i in 1:length(list)) {
        mat[, i][1:length(list[[i]])] <- list[[i]]
    }
    mat <- data.frame(mat)
    colnames(mat) <- names(list)
    return(mat)
}

main <- function(conf){
    if(conf != ""){
        source(conf)
    }
    if(length(input) == 1){
        return()
    }
    vennlist = getDEG_data(input)
    mat = fill_matrix(vennlist)
    flw_res = get.partitions(vennlist, method = "flower", keep.elements = FALSE)
    flw_centr = flw_res[, ncol(flw_res)][1]
    flw_dta = data.frame(fd = flw_res[, ncol(flw_res)][-1], row.names = head(colnames(flw_res), -1))

    return(list(mat, flw_dta, flw_centr))
}

#argv <- commandArgs(TRUE)
#main(argv[1])

