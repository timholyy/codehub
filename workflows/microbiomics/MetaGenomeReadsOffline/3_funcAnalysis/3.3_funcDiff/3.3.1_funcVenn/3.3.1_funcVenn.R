#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(VennDiagram)))
suppressWarnings(suppressMessages(library(scales)))

load_map_from_string <- function(map_str)
{
	meta <- fread(map_str, sep = "\t", header = T, stringsAsFactors = F, 
		colClasses = "character", data.table = F)
        rownames(meta) <- meta[,1]
        meta <- meta[,-1]
	return(meta)
}

load_level_from_string <- function(level_str)
{
	level <- fread(level_str, sep = "\t", stringsAsFactors = F,
		header = TRUE, check.names = F, quote = "", data.table = F)
	rownames(level) <- level[,1]
	level <- level[,-1]
	return(level)
}

get_list <- function(meta, level, freq = 0)
{
	if (!(freq <= 1 && freq >= 0)) 
		stop("invalid 'freq'")
        
	venn_list <- vector("list", length(unique(meta[, 2])))
        
        names(venn_list) <- unique(meta[, 2])
	for(i in unique(meta[, 2])) {
		level.i <- level[, rownames(meta)[meta[, 2] == i], drop = F] > 0
		if(freq > 0) venn_list[[i]] <- rownames(level.i)[(rowSums(level.i)/ncol(level.i)) >= freq]
        else if(freq == 0) venn_list[[i]] <- rownames(level.i)[(rowSums(level.i)/ncol(level.i)) > freq]
	}
	return(venn_list)

}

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
plot_venn = function(venn_list,group_num,output){
    col_source <- c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99", "#386CB0")
    f2 <- col_source[1:2]
    f3 <- col_source[1:3]
    f4 <- col_source[1:4]
    f5 <- col_source[1:5]
    f <- list(f2, f3, f4, f5)
    plot_margin = c(0.05,0.05,0.05,0.05,0.1)
    lab_cex = c(1.5,1.5,1.5,1,0.75)
    pdf(paste0(output,"_Venn_plot.pdf"))
    futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
    p <- venn.diagram(x = venn_list, filename = NULL, 
             cex = lab_cex[group_num], fontfamily = "sans",
             col = "transparent", alpha = 0.50, 
             fill = f[[group_num - 1]],
             cat.col = f[[group_num - 1]], cat.fontfamily="sans", cat.fontface = "bold", 
             cat.cex = 2, scale = F, 
             margin = plot_margin[group_num])
    grid.draw(p)
    dev.off()
}
flower_plot2 <- function(sample, value, start, a, b,  
                    ellipse_col = rgb(135, 206, 235, 150, max = 255), 
                    circle_col = rgb(0, 162, 214, max = 255),
                    circle_text_cex = 1, labels=labels) {
par( bty = "n", ann = F, xaxt = "n", yaxt = "n", mar = c(1,1,1,1))
plot(c(0,10),c(0,10),type="n")
n   <- length(sample)
deg <- 360 / n
res <- lapply(1:n, function(t){
    ellipse_col <- ellipse_col[t]
    plotrix::draw.ellipse(x = 5 + cos((start + deg * (t - 1)) * pi / 180), 
                          y = 5 + sin((start + deg * (t - 1)) * pi / 180), 
                          col = ellipse_col,
                          border = ellipse_col,
                          a = a, b = b, angle = deg * (t - 1))
    text(x = 5 + 2.5 * cos((start + deg * (t - 1)) * pi / 180),
         y = 5 + 2.5 * sin((start + deg * (t - 1)) * pi / 180),
         value[t]
    )

    if (deg * (t - 1) < 180 && deg * (t - 1) > 0 ) {
        text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
             y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
             sample[t],
             srt = deg * (t - 1) - start,
             adj = 1,
             cex = circle_text_cex
        )

    } else {
        text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
             y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
             sample[t],
             srt = deg * (t - 1) + start,
             adj = 0,
             cex = circle_text_cex
        )
    }           
})
plotrix::draw.circle(x = 5, y = 5, r = 1, col = circle_col, border = circle_col )

# tune location by x and y.
text(x = 5, y = 5, labels=labels)
}

plot_flower = function(flw_dta,flw_centr,group_num,output,num=10){
    col0 =  c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99", "#386CB0", "#F0027F", "#BF5B17", "#FB8072", "#8DD3C7", "#FCCDE5") # use for occur
    col1 =  c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5", "#BC80BD", "#FFED6F") # use for abund
    col_source <- c(col0[num:1])
    col=c(col_source[2:(nrow(flw_dta)+1)])
    pdf(paste0(output,"_Flower_plot.pdf"),bg="white")
    flower_plot2 (rownames(flw_dta), t(flw_dta), 90, 0.5, 2, labels=flw_centr,
        ellipse_col = alpha(col, alpha = 0.5), 
        circle_col = alpha(col_source[1], alpha = 0.8))
    dev.off()

}

path_join = function(path1, path2){
    return(paste(path1, path2, sep=""))
}

main <- function(conf)
{
    if (conf != "") {
        source(conf)
    } else {
        mapdir <- indir
    }
    input = paste0(indir,"/",database,"_",level,"_RPK.tsv")
    output = paste0(outdir,"/",database,"_",level)
    map = paste0(mapdir,"/",map)
    #map <- readChar(map, file.info(map)$size)
    #input <- readChar(input, file.info(input)$size)

 
    meta <- load_map_from_string(map)
    level <- load_level_from_string(input)
    ## 判断每个分组的和是否大于等于0
    ## step1 获取每个分组的数据
    for(i in unique(meta[,2])){
    cell_g = t(meta[which(meta[,2] %in% i),][,1])
    #print(cell_g)
    if(sum(level[, which(colnames(level) %in% cell_g[1,])]) == 0){
        mat <- ""
        return(list(msg ="丰度数据存在总和为0的样本，无法绘图"))  
        } 
    }
    
    if(exists("freq")) {
        venn_list <- get_list(meta, level, freq)
    } else {
        venn_list <- get_list(meta, level)
    }
    mat <- matrix("", nrow = max(vapply(venn_list, length, 0)), ncol = length(venn_list))
    colnames(mat) <- names(venn_list)
    for(i in names(venn_list)) {
        mat[, i][1:length(venn_list[[i]])] <- venn_list[[i]]
    }
    flw_res <- get.partitions(venn_list, method = "flower", keep.elements = FALSE)
    flw_centr <- flw_res[, ncol(flw_res)][1]
    flw_dta <- data.frame(fd = flw_res[, ncol(flw_res)][-1], row.names = head(colnames(flw_res), -1))
    mat <- data.frame(mat)
    if(ncol(mat) < 6){
      plot_venn(venn_list,ncol(mat),output)
    }
    plot_flower(flw_dta,flw_centr,group_num,output,10)
    return(list(mat, flw_dta, flw_centr))
}

#argv <- commandArgs(TRUE)
#if(length(argv) == 1) write.table(main(argv[1])[[1]], "example/output/data.tsv", sep = "\t", quote = F, row.names = F, na = "")
