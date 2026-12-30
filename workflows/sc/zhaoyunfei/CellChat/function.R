zhao_netVisual_aggregate <- function (object, signaling, signaling.name = NULL, vertex.receiver = NULL, 
    color.use = NULL, vertex.size = 20, layout = c("hierarchy", 
        "circle"), thresh = 0.05, pt.title = 12, title.space = 4, 
    vertex.label.cex = 0.8) 
{
    layout <- match.arg(layout)
    pairLR <- searchPair(signaling = signaling, pairLR.use = object@LR$LRsig, 
        key = "pathway_name", matching.exact = T, pair.only = T)
    if (is.null(signaling.name)) {
        signaling.name <- signaling
    }
    net <- object@net
    pairLR.use.name <- dimnames(net$prob)[[3]]
    pairLR.name <- intersect(rownames(pairLR), pairLR.use.name)
    pairLR <- pairLR[pairLR.name, ]
    prob <- net$prob
    pval <- net$pval
    prob[pval > thresh] <- 0
    if (length(pairLR.name) > 1) {
        pairLR.name.use <- pairLR.name[apply(prob[, , pairLR.name], 
            3, sum) != 0]
    }
    else {
        pairLR.name.use <- pairLR.name[sum(prob[, , pairLR.name]) != 
            0]
    }
    if (length(pairLR.name.use) == 0) {
        stop(paste0("There is no significant communication of ", 
            signaling.name))
    }
    else {
        pairLR <- pairLR[pairLR.name.use, ]
    }
    nRow <- length(pairLR.name.use)
    prob <- prob[, , pairLR.name.use]
    pval <- pval[, , pairLR.name.use]
    if (length(dim(prob)) == 2) {
        prob <- replicate(1, prob, simplify = "array")
        pval <- replicate(1, pval, simplify = "array")
    }
    prob <- (prob - min(prob))/(max(prob) - min(prob))
    if (layout == "hierarchy") {
        prob.sum <- apply(prob, c(1, 2), sum)
        prob.sum <- (prob.sum - min(prob.sum))/(max(prob.sum) - 
            min(prob.sum))
        par(mfrow = c(1, 2), ps = pt.title)
        zhao_netVisual_hierarchy1(prob.sum, vertex.receiver = vertex.receiver, 
            color.use = color.use, vertex.size = vertex.size, 
            signaling.name = NULL, vertex.label.cex = vertex.label.cex)
        zhao_netVisual_hierarchy2(prob.sum, vertex.receiver = setdiff(1:nrow(prob.sum), 
            vertex.receiver), color.use = color.use, vertex.size = vertex.size, 
            signaling.name = NULL, vertex.label.cex = vertex.label.cex)
        graphics::mtext(paste0(signaling.name, " signaling pathway network"), 
            side = 3, outer = TRUE, cex = 1, line = -title.space)
    }
    else if (layout == "circle") {
        prob.sum <- apply(prob, c(1, 2), sum)
        prob.sum <- (prob.sum - min(prob.sum))/(max(prob.sum) - 
            min(prob.sum))
        zhao_netVisual_circle(prob.sum, top = 1, color.use = color.use, 
            vertex.size = vertex.size, signaling.name = paste0(signaling.name, 
                " signaling pathway network"), vertex.label.cex = vertex.label.cex)
    }
}


zhao_netVisual_circle <- function (net, color.use = NULL, signaling.name = NULL, top = 1, 
    weight.scale = FALSE, label.edge = FALSE, edge.curved = 0.2, 
    shape = "circle", layout = in_circle(), vertex.size = 20, 
    margin = 0.2, vertex.label.cex = 0.8, vertex.label.color = "black", 
    arrow.width = 1, arrow.size = 0.2, edge.label.color = "black", 
    edge.label.cex = 0.5, edge.max.width = 8, alpha.edge = 0.6) 
{
    options(warn = -1)
    thresh <- stats::quantile(net, probs = 1 - top)
    net[net < thresh] <- 0
    g <- graph_from_adjacency_matrix(net, mode = "directed", 
        weighted = T)
    edge.start <- igraph::ends(g, es = E(g), names = FALSE)
    coords <- layout_(g, layout)
    if (nrow(coords) != 1) {
        coords_scale = scale(coords)
    }
    else {
        coords_scale <- coords
    }
    if (is.null(color.use)) {
        color.use = scPalette(length(V(g)))
    }
    vertex.size <- vertex.size/max(vertex.size) * 15 + 5
    loop.angle <- ifelse(coords_scale[V(g), 1] > 0, -atan(coords_scale[V(g), 
        2]/coords_scale[V(g), 1]), pi - atan(coords_scale[V(g), 
        2]/coords_scale[V(g), 1]))
    V(g)$size <- vertex.size
    V(g)$color <- color.use[V(g)]
    V(g)$frame.color <- color.use[V(g)]
    V(g)$label.color <- vertex.label.color
    V(g)$label.cex <- vertex.label.cex
    if (label.edge) {
        E(g)$label <- E(g)$weight
    }
    if (weight.scale == TRUE) {
        E(g)$width <- 0.3 + edge.max.width/(max(E(g)$weight) - 
            min(E(g)$weight)) * (E(g)$weight - min(E(g)$weight))
    }
    else {
        E(g)$width <- 0.3 + edge.max.width * E(g)$weight
    }
    E(g)$arrow.width <- arrow.width
    E(g)$arrow.size <- arrow.size
    E(g)$label.color <- edge.label.color
    E(g)$label.cex <- edge.label.cex
    E(g)$color <- grDevices::adjustcolor(V(g)$color[edge.start[, 
        1]], alpha.edge)
    if (sum(edge.start[, 2] == edge.start[, 1]) != 0) {
        E(g)$loop.angle[which(edge.start[, 2] == edge.start[, 
            1])] <- loop.angle[edge.start[which(edge.start[, 
            2] == edge.start[, 1]), 1]]
    }
    radian.rescale <- function(x, start = 0, direction = 1) {
        c.rotate <- function(x) (x + start)%%(2 * pi) * direction
        c.rotate(scales::rescale(x, c(0, 2 * pi), range(x)))
    }
    label.locs <- radian.rescale(x = 1:length(V(g)), direction = -1, 
        start = 0)
    label.dist <- vertex.size/max(vertex.size) + 2
    plot(g, edge.curved = edge.curved, vertex.shape = shape, 
        layout = coords_scale, margin = margin, vertex.label.dist = label.dist, 
        vertex.label.degree = label.locs, vertex.label.family = "serif")
    if (!is.null(signaling.name)) {
        text(0, 1.5, signaling.name, cex = 1.1)
    }
}
zhao_netVisual_hierarchy1<- function (net, vertex.receiver, color.use = NULL, signaling.name = NULL, 
    weight.scale = FALSE, label.dist = 2.8, space.v = 1.5, space.h = 1.6, 
    shape = NULL, label = FALSE, edge.curved = 0, vertex.size = 20, 
    margin = 0.2, vertex.label.cex = 0.6, vertex.label.color = "black", 
    arrow.width = 1, arrow.size = 0.2, edge.label.color = "black", 
    edge.label.cex = 0.5, edge.max.width = 8, alpha.edge = 0.6) 
{
    options(warn = -1)
    if (is.null(color.use)) {
        color.use <- scPalette(nrow(net))
    }
    vertex.size <- vertex.size/max(vertex.size) * 15 + 7
    m <- length(vertex.receiver)
    net2 <- net
    net2 <- net2[, vertex.receiver]
    m1 <- nrow(net2)
    n1 <- ncol(net2)
    net3 <- rbind(cbind(matrix(0, m1, m1), net2), matrix(0, n1, 
        m1 + n1))
    row.names(net3) <- c(row.names(net)[vertex.receiver], row.names(net)[setdiff(1:m1, 
        vertex.receiver)], rep("", m))
    colnames(net3) <- row.names(net3)
    color.use3 <- c(color.use[vertex.receiver], color.use[setdiff(1:m1, 
        vertex.receiver)], rep("#FFFFFF", length(vertex.receiver)))
    color.use3.frame <- c(color.use[vertex.receiver], color.use[setdiff(1:m1, 
        vertex.receiver)], color.use[vertex.receiver])
    if (length(vertex.size) != 1) {
        vertex.size = c(vertex.size[vertex.receiver], vertex.size[setdiff(1:m1, 
            vertex.receiver)], vertex.size[vertex.receiver])
    }
    if (is.null(shape)) {
        shape <- c(rep("circle", m), rep("circle", m1 - m), rep("circle", 
            m))
    }
    g <- graph_from_adjacency_matrix(net3, mode = "directed", 
        weighted = T)
    edge.start <- ends(g, es = E(g), names = FALSE)
    coords <- matrix(NA, nrow(net3), 2)
    coords[1:m, 1] <- 0
    coords[(m + 1):m1, 1] <- space.h
    coords[(m1 + 1):nrow(net3), 1] <- space.h/2
    coords[1:m, 2] <- seq(space.v, 0, by = -space.v/(m - 1))
    coords[(m + 1):m1, 2] <- seq(space.v, 0, by = -space.v/(m1 - 
        m - 1))
    coords[(m1 + 1):nrow(net3), 2] <- seq(space.v, 0, by = -space.v/(n1 - 
        1))
    coords_scale <- coords
    V(g)$size <- vertex.size
    V(g)$color <- color.use3[V(g)]
    V(g)$frame.color <- color.use3.frame[V(g)]
    V(g)$label.color <- vertex.label.color
    V(g)$label.cex <- vertex.label.cex
    if (label) {
        E(g)$label <- E(g)$weight
    }
    if (weight.scale == TRUE) {
        E(g)$width <- 0.3 + edge.max.width/(max(E(g)$weight) - 
            min(E(g)$weight)) * (E(g)$weight - min(E(g)$weight))
    }
    else {
        E(g)$width <- 0.3 + edge.max.width * E(g)$weight
    }
    E(g)$arrow.width <- arrow.width
    E(g)$arrow.size <- arrow.size
    E(g)$label.color <- edge.label.color
    E(g)$label.cex <- edge.label.cex
    E(g)$color <- adjustcolor(V(g)$color[edge.start[, 1]], alpha.edge)
    label.dist <- c(rep(space.h * label.dist, m), rep(space.h * 
        label.dist, m1 - m), rep(0, nrow(net3) - m1))
    label.locs <- c(rep(-pi, m), rep(0, m1 - m), rep(-pi, nrow(net3) - 
        m1))
    text.pos <- cbind(c(-space.h/1.5, space.h/22, space.h/1.5), 
        space.v - space.v/7)
    add.vertex.shape("fcircle", clip = igraph.shape.noclip, plot = mycircle,
        parameters = list(vertex.frame.color = 1, vertex.frame.width = 1))
    plot(g, edge.curved = edge.curved, layout = coords_scale, 
        margin = margin, rescale = T, vertex.shape = "fcircle", 
        vertex.frame.width = c(rep(1, m1), rep(2, nrow(net3) - 
            m1)), vertex.label.degree = label.locs, vertex.label.dist = label.dist, 
        vertex.label.family = "serif")
    text(text.pos, c("Source", "Target", "Source"), cex = 0.8, 
        col = c("#c51b7d", "#c51b7d", "#2f6661"))
    arrow.pos1 <- c(-space.h/1.5, space.v - space.v/4, space.h/1e+05, 
        space.v - space.v/4)
    arrow.pos2 <- c(space.h/1.5, space.v - space.v/4, space.h/20, 
        space.v - space.v/4)
    shape::Arrows(arrow.pos1[1], arrow.pos1[2], arrow.pos1[3], 
        arrow.pos1[4], col = "#c51b7d", arr.lwd = 1e-04, arr.length = 0.2, 
        lwd = 0.8, arr.type = "triangle")
    shape::Arrows(arrow.pos2[1], arrow.pos2[2], arrow.pos2[3], 
        arrow.pos2[4], col = "#2f6661", arr.lwd = 1e-04, arr.length = 0.2, 
        lwd = 0.8, arr.type = "triangle")
    if (!is.null(signaling.name)) {
        title.pos = c(space.h/8, space.v)
        text(title.pos[1], title.pos[2], paste0(signaling.name, 
            " signaling pathway network"), cex = 1)
    }
}


zhao_netVisual_hierarchy2<- function (net, vertex.receiver, color.use = NULL, signaling.name = NULL, 
    weight.scale = FALSE, label.dist = 2.8, space.v = 1.5, space.h = 1.6, 
    shape = NULL, label = FALSE, edge.curved = 0, vertex.size = 20, 
    margin = 0.2, vertex.label.cex = 0.6, vertex.label.color = "black", 
    arrow.width = 1, arrow.size = 0.2, edge.label.color = "black", 
    edge.label.cex = 0.5, edge.max.width = 8, alpha.edge = 0.6) 
{
    options(warn = -1)
    if (is.null(color.use)) {
        color.use <- scPalette(nrow(net))
    }
    vertex.size <- vertex.size/max(vertex.size) * 15 + 6
    m <- length(vertex.receiver)
    m0 <- nrow(net) - length(vertex.receiver)
    net2 <- net
    net2 <- net2[, vertex.receiver]
    m1 <- nrow(net2)
    n1 <- ncol(net2)
    net3 <- rbind(cbind(matrix(0, m1, m1), net2), matrix(0, n1, 
        m1 + n1))
    row.names(net3) <- c(row.names(net)[setdiff(1:m1, vertex.receiver)], 
        row.names(net)[vertex.receiver], rep("", m))
    colnames(net3) <- row.names(net3)
    color.use3 <- c(color.use[setdiff(1:m1, vertex.receiver)], 
        color.use[vertex.receiver], rep("#FFFFFF", length(vertex.receiver)))
    color.use3.frame <- c(color.use[setdiff(1:m1, vertex.receiver)], 
        color.use[vertex.receiver], color.use[vertex.receiver])
    if (length(vertex.size) != 1) {
        vertex.size = c(vertex.size[setdiff(1:m1, vertex.receiver)], 
            vertex.size[vertex.receiver], vertex.size[vertex.receiver])
    }
    if (is.null(shape)) {
        shape <- rep("circle", nrow(net3))
    }
    g <- graph_from_adjacency_matrix(net3, mode = "directed", 
        weighted = T)
    edge.start <- ends(g, es = E(g), names = FALSE)
    coords <- matrix(NA, nrow(net3), 2)
    coords[1:m0, 1] <- 0
    coords[(m0 + 1):m1, 1] <- space.h
    coords[(m1 + 1):nrow(net3), 1] <- space.h/2
    coords[1:m0, 2] <- seq(space.v, 0, by = -space.v/(m0 - 1))
    coords[(m0 + 1):m1, 2] <- seq(space.v, 0, by = -space.v/(m1 - 
        m0 - 1))
    coords[(m1 + 1):nrow(net3), 2] <- seq(space.v, 0, by = -space.v/(n1 - 
        1))
    coords_scale <- coords
    V(g)$size <- vertex.size
    V(g)$color <- color.use3[V(g)]
    V(g)$frame.color <- color.use3.frame[V(g)]
    V(g)$label.color <- vertex.label.color
    V(g)$label.cex <- vertex.label.cex
    if (label) {
        E(g)$label <- E(g)$weight
    }
    if (weight.scale == TRUE) {
        E(g)$width <- 0.3 + edge.max.width/(max(E(g)$weight) - 
            min(E(g)$weight)) * (E(g)$weight - min(E(g)$weight))
    }
    else {
        E(g)$width <- 0.3 + edge.max.width * E(g)$weight
    }
    E(g)$arrow.width <- arrow.width
    E(g)$arrow.size <- arrow.size
    E(g)$label.color <- edge.label.color
    E(g)$label.cex <- edge.label.cex
    E(g)$color <- adjustcolor(V(g)$color[edge.start[, 1]], alpha.edge)
    label.dist <- c(rep(space.h * label.dist, m), rep(space.h * 
        label.dist, m1 - m), rep(0, nrow(net3) - m1))
    label.locs <- c(rep(-pi, m0), rep(0, m1 - m0), rep(-pi, nrow(net3) - 
        m1))
    text.pos <- cbind(c(-space.h/1.5, space.h/22, space.h/1.5), 
        space.v - space.v/7)
    add.vertex.shape("fcircle", clip = igraph.shape.noclip,plot = mycircle,
        parameters = list(vertex.frame.color = 1, vertex.frame.width = 1))
    plot(g, edge.curved = edge.curved, layout = coords_scale, 
        margin = margin, rescale = T, vertex.shape = "fcircle", 
        vertex.frame.width = c(rep(1, m1), rep(2, nrow(net3) - 
            m1)), vertex.label.degree = label.locs, vertex.label.dist = label.dist, 
        vertex.label.family = "serif")
    text(text.pos, c("Source", "Target", "Source"), cex = 0.8, 
        col = c("#c51b7d", "#2f6661", "#2f6661"))
    arrow.pos1 <- c(-space.h/1.5, space.v - space.v/4, space.h/1e+05, 
        space.v - space.v/4)
    arrow.pos2 <- c(space.h/1.5, space.v - space.v/4, space.h/20, 
        space.v - space.v/4)
    shape::Arrows(arrow.pos1[1], arrow.pos1[2], arrow.pos1[3], 
        arrow.pos1[4], col = "#c51b7d", arr.lwd = 1e-04, arr.length = 0.2, 
        lwd = 0.8, arr.type = "triangle")
    shape::Arrows(arrow.pos2[1], arrow.pos2[2], arrow.pos2[3], 
        arrow.pos2[4], col = "#2f6661", arr.lwd = 1e-04, arr.length = 0.2, 
        lwd = 0.8, arr.type = "triangle")
    if (!is.null(signaling.name)) {
        title.pos = c(space.h/8, space.v)
        text(title.pos[1], title.pos[2], paste0(signaling.name, 
            " signaling pathway network"), cex = 1)
    }
}


mycircle <- function(coords, v=NULL, params) {
  vertex.color <- params("vertex", "color")
  if (length(vertex.color) != 1 && !is.null(v)) {
    vertex.color <- vertex.color[v]
  }
  vertex.size  <- 1/200 * params("vertex", "size")
  if (length(vertex.size) != 1 && !is.null(v)) {
    vertex.size <- vertex.size[v]
  }
  vertex.frame.color <- params("vertex", "frame.color")
  if (length(vertex.frame.color) != 1 && !is.null(v)) {
    vertex.frame.color <- vertex.frame.color[v]
  }
  vertex.frame.width <- params("vertex", "frame.width")
  if (length(vertex.frame.width) != 1 && !is.null(v)) {
    vertex.frame.width <- vertex.frame.width[v]
  }

  mapply(coords[,1], coords[,2], vertex.color, vertex.frame.color,
         vertex.size, vertex.frame.width,
         FUN=function(x, y, bg, fg, size, lwd) {
           symbols(x=x, y=y, bg=bg, fg=fg, lwd=lwd,
                   circles=size, add=TRUE, inches=FALSE)
         })
}

zhao_identifyCommunicationPatterns <-  function (object, slot.name = "netP", pattern = c("outgoing", 
    "incoming"), k = NULL, k.range = seq(2, 10), heatmap.show = TRUE, 
    color.use = NULL, color.heatmap = "Spectral", title.legend = "Contributions", 
    width = 4, height = 6, font.size = 8) 
{
    pattern <- match.arg(pattern)
    prob <- methods::slot(object, slot.name)$prob
    if (pattern == "outgoing") {
        data_sender <- apply(prob, c(1, 3), sum)
        data_sender = sweep(data_sender, 2L, apply(data_sender, 
            2, function(x) max(x, na.rm = TRUE)), "/", check.margin = FALSE)
        data0 = as.matrix(data_sender)
    }
    else if (pattern == "incoming") {
        data_receiver <- apply(prob, c(2, 3), sum)
        data_receiver = sweep(data_receiver, 2L, apply(data_receiver, 
            2, function(x) max(x, na.rm = TRUE)), "/", check.margin = FALSE)
        data0 = as.matrix(data_receiver)
    }
    options(warn = -1)
    data <- data0
    data <- data[rowSums(data) != 0, ]
    if (is.null(k)) {
        res <- NMF::nmfEstimateRank(data, range = k.range, method = "lee", 
            nrun = 10)
        idx <- min(which(abs(diff(res$measures$cophenetic)) > 
            1 * sd(res$measures$cophenetic)))
        k = res$measures$rank[idx]
        cat("Plot the cophenetic measure over a given range of rank (i.e., number of patterns): ", 
            "\n")
        pdf(file = paste0("cophenetic measure_", k, "_.pdf"), 
            width = 4, height = 3)
        plot(res, "cophenetic", xlab = "Number of patterns", 
            ylab = "Cophenetic", main = " ")
        dev.off()
        cat("Based on the cophenetic measure, the optimal number of patterns is", 
            k, "\n")
    }
    outs_NMF <- NMF::nmf(data, rank = k, method = "lee", seed = "nndsvd")
    W <- scaleMat(outs_NMF@fit@W, "r1")
    H <- scaleMat(outs_NMF@fit@H, "c1")
    colnames(W) <- paste0("Pattern ", seq(1, ncol(W)))
    rownames(H) <- paste0("Pattern ", seq(1, nrow(H)))
    if (heatmap.show) {
        net <- W
        if (is.null(color.use)) {
            color.use <- scPalette(length(rownames(net)))
        }
        color.heatmap = (grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(n = 9, 
            name = color.heatmap))))(100)
        df <- data.frame(group = rownames(net))
        rownames(df) <- rownames(net)
        cell.cols.assigned <- setNames(color.use, unique(as.character(df$group)))
        row_annotation <- HeatmapAnnotation(df = df, col = list(group = cell.cols.assigned), 
            which = "row", show_legend = FALSE, show_annotation_name = FALSE, 
            simple_anno_size = grid::unit(0.2, "cm"))
        ht1 = Heatmap(net, col = color.heatmap, na_col = "white", 
            name = "x", left_annotation = row_annotation, cluster_rows = T, 
            cluster_columns = F, clustering_method_rows = "average", 
            row_names_side = "left", row_names_rot = 0, row_names_gp = gpar(fontsize = font.size), 
            column_names_gp = gpar(fontsize = font.size), width = unit(width, 
                "cm"), height = unit(height, "cm"), show_heatmap_legend = F, 
            column_title = "Cell patterns", column_title_gp = gpar(fontsize = 10))
        df <- data.frame(group = rownames(net))
        rownames(df) <- rownames(net)
        cell.cols.assigned <- setNames(color.use, unique(as.character(df$group)))
        row_annotation <- HeatmapAnnotation(df = df, col = list(group = cell.cols.assigned), 
            which = "row", show_legend = FALSE, show_annotation_name = FALSE, 
            simple_anno_size = grid::unit(0.2, "cm"))
        net <- t(H)
        ht2 = Heatmap(net, col = color.heatmap, na_col = "white", 
            name = "y", cluster_rows = T, cluster_columns = F, 
            clustering_method_rows = "average", row_names_side = "left", 
            row_names_rot = 0, row_names_gp = gpar(fontsize = font.size), 
            column_names_gp = gpar(fontsize = font.size), width = unit(width, 
                "cm"), height = unit(height, "cm"), column_title = "Communication patterns", 
            column_title_gp = gpar(fontsize = 10), heatmap_legend_param = list(title = title.legend, 
                title_gp = gpar(fontsize = 8, fontface = "plain"), 
                title_position = "leftcenter-rot", border = NA, 
                at = c(round(min(net, na.rm = T), digits = 1), 
                  round(max(net, na.rm = T), digits = 1)), legend_height = unit(20, 
                  "mm"), labels_gp = gpar(fontsize = 6), grid_width = unit(2, 
                  "mm")))
        gb_ht1 = grid.grabExpr(draw(ht1))
        gb_ht2 = grid.grabExpr(draw(ht2))
        pushViewport(viewport(x = 0.1, y = 0.1, width = 0.2, 
            height = 0.5, just = c("left", "bottom")))
        grid.draw(gb_ht1)
        popViewport()
        pushViewport(viewport(x = 0.6, y = 0.1, width = 0.2, 
            height = 0.5, just = c("left", "bottom")))
        grid.draw(gb_ht2)
        popViewport()
    }
    data_W <- as.data.frame(as.table(W))
    colnames(data_W) <- c("CellGroup", "Pattern", "Contribution")
    data_H <- as.data.frame(as.table(H))
    colnames(data_H) <- c("Pattern", "Signaling", "Contribution")
    res.pattern = list(cell = data_W, signaling = data_H)
    methods::slot(object, slot.name)$pattern[[pattern]] <- list(data = data0, 
        pattern = res.pattern)
    return(object)
}
