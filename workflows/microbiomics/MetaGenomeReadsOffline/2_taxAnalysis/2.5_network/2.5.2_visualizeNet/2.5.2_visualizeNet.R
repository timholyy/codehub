#!/usr/bin/env /PERSONALBIO/Publicsoftware/R/R-3.5.1/bin/Rscript
set.seed(666)
#suppressMessages(library(igraph, quietly = T))
#suppressMessages(library(base64enc, quietly = T))
suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(base64enc)))

## modified by graphics::legend
legend.m <- function(x, y = NULL, legend, fill = NULL, col = par("col"),
                     border = "black", lty, lwd, pch, angle = 45, density = NULL,
                     bty = "o", bg = par("bg"), box.lwd = par("lwd"), box.lty = par("lty"),
                     box.col = par("fg"), pt.bg = NA, cex = 1, pt.cex = cex, pt.lwd = lwd,
                     xjust = 0, yjust = 1, x.intersp = 1, y.intersp = 1, adj = c(
                       0,
                       0.5
                     ), text.width = NULL, text.col = par("col"), text.font = NULL,
                     merge = do.lines && has.pch, trace = FALSE, plot = TRUE,
                     ncol = 1, horiz = FALSE, title = NULL, inset = 0, xpd, title.col = text.col,
                     title.adj = 0.5, seg.len = 2, title.family = "serif", label.family = "serif", title.cex = title.cex) {
  if (missing(legend) && !missing(y) && (is.character(y) ||
    is.expression(y))) {
    legend <- y
    y <- NULL
  }
  mfill <- !missing(fill) || !missing(density)
  if (!missing(xpd)) {
    op <- par("xpd")
    on.exit(par(xpd = op))
    par(xpd = xpd)
  }
  title <- as.graphicsAnnot(title)
  if (length(title) > 1) {
    stop("invalid 'title'")
  }
  legend <- as.graphicsAnnot(legend)
  n.leg <- if (is.call(legend)) {
    1
  } else {
    length(legend)
  }
  if (n.leg == 0) {
    stop("'legend' is of length 0")
  }
  auto <- if (is.character(x)) {
    match.arg(x, c(
      "bottomright", "bottom", "bottomleft",
      "left", "topleft", "top", "topright", "right", "center"
    ))
  } else {
    NA
  }
  if (is.na(auto)) {
    xy <- xy.coords(x, y, setLab = FALSE)
    x <- xy$x
    y <- xy$y
    nx <- length(x)
    if (nx < 1 || nx > 2) {
      stop("invalid coordinate lengths")
    }
  } else {
    nx <- 0
  }
  xlog <- par("xlog")
  ylog <- par("ylog")
  rect2 <- function(left, top, dx, dy, density = NULL, angle,
                    ...) {
    r <- left + dx
    if (xlog) {
      left <- 10^left
      r <- 10^r
    }
    b <- top - dy
    if (ylog) {
      top <- 10^top
      b <- 10^b
    }
    rect(left, top, r, b,
      angle = angle, density = density,
      ...
    )
  }
  segments2 <- function(x1, y1, dx, dy, ...) {
    x2 <- x1 + dx
    if (xlog) {
      x1 <- 10^x1
      x2 <- 10^x2
    }
    y2 <- y1 + dy
    if (ylog) {
      y1 <- 10^y1
      y2 <- 10^y2
    }
    segments(x1, y1, x2, y2, ...)
  }
  points2 <- function(x, y, ...) {
    if (xlog) {
      x <- 10^x
    }
    if (ylog) {
      y <- 10^y
    }
    points(x, y, ...)
  }
  text2 <- function(x, y, ...) {
    if (xlog) {
      x <- 10^x
    }
    if (ylog) {
      y <- 10^y
    }
    text(x, y, ...)
  }
  if (trace) {
    catn <- function(...) {
      do.call(cat, c(lapply(
        list(...),
        formatC
      ), "\n"))
    }
    fv <- function(...) {
      paste(vapply(lapply(list(...), formatC),
        paste,
        collapse = ",", ""
      ), collapse = ", ")
    }
  }
  Cex <- cex * par("cex")
  if (is.null(text.width)) {
    text.width <- max(abs(strwidth(legend,
      units = "user",
      cex = cex, font = text.font
    )))
  } else if (!is.numeric(text.width) || text.width < 0) {
    stop("'text.width' must be numeric, >= 0")
  }
  xyc <- xyinch(par("cin"), warn.log = FALSE)
  xc <- Cex * xyc[1L]
  yc <- Cex * xyc[2L]
  if (any(n_ <- xc < 0)) {
    text.width[n_] <- -text.width[n_]
  }
  xchar <- xc
  xextra <- 0
  yextra <- yc * (y.intersp - 1)
  ymax <- yc * max(1, strheight(legend, units = "user", cex = cex) / yc)
  ychar <- yextra + ymax
  if (trace) {
    catn("  xchar=", fv(xchar), "; (yextra, ychar)=", fv(
      yextra,
      ychar
    ))
  }
  if (mfill) {
    xbox <- xc * 0.8
    ybox <- yc * 0.5
    dx.fill <- max(xbox)
  }
  do.lines <- (!missing(lty) && (is.character(lty) || any(lty >
    0))) || !missing(lwd)
  n.legpercol <- if (horiz) {
    if (ncol != 1) {
      warning(gettextf(
        "horizontal specification overrides: Number of columns := %d",
        n.leg
      ), domain = NA)
    }
    ncol <- n.leg
    1
  } else {
    ceiling(n.leg / ncol)
  }
  has.pch <- !missing(pch) && length(pch) > 0
  if (do.lines) {
    x.off <- if (merge) {
      -0.7
    } else {
      0
    }
  } else if (merge) {
    warning("'merge = TRUE' has no effect when no line segments are drawn")
  }
  if (has.pch) {
    if (is.character(pch) && !is.na(pch[1L]) && nchar(pch[1L],
      type = "c"
    ) > 1) {
      if (length(pch) > 1) {
        warning("not using pch[2..] since pch[1L] has multiple chars")
      }
      np <- nchar(pch[1L], type = "c")
      pch <- substr(rep.int(pch[1L], np), 1L:np, 1L:np)
    }
    if (!is.character(pch)) {
      pch <- as.integer(pch)
    }
  }
  if (is.na(auto)) {
    if (xlog) {
      x <- log10(x)
    }
    if (ylog) {
      y <- log10(y)
    }
  }
  if (nx == 2) {
    x <- sort(x)
    y <- sort(y)
    left <- x[1L]
    top <- y[2L]
    w <- diff(x)
    h <- diff(y)
    w0 <- w / ncol
    x <- mean(x)
    y <- mean(y)
    if (missing(xjust)) {
      xjust <- 0.5
    }
    if (missing(yjust)) {
      yjust <- 0.5
    }
  } else {
    h <- (n.legpercol + !is.null(title)) * ychar + yc
    xch1 <- max(xchar)
    w0 <- text.width + (x.intersp + 1) * xch1
    if (mfill) {
      w0 <- w0 + dx.fill
    }
    if (do.lines) {
      w0 <- w0 + (seg.len + x.off) * xch1
    }
    w <- ncol * w0 + 0.5 * xch1
    if (!is.null(title) && (abs(tw <- strwidth(title,
      units = "user",
      cex = cex
    ) + 0.5 * xchar)) > abs(w)) {
      xextra <- (tw - w) / 2
      w <- tw
    }
    if (is.na(auto)) {
      left <- x - xjust * w
      top <- y + (1 - yjust) * h
    } else {
      usr <- par("usr")
      inset <- rep_len(inset, 2)
      insetx <- inset[1L] * (usr[2L] - usr[1L])
      left <- switch(auto,
        bottomright = ,
        topright = ,
        right = usr[2L] - w - insetx,
        bottomleft = ,
        left = ,
        topleft = usr[1L] + insetx,
        bottom = ,
        top = ,
        center = (usr[1L] + usr[2L] - w) / 2
      )
      insety <- inset[2L] * (usr[4L] - usr[3L])
      top <- switch(auto,
        bottomright = ,
        bottom = ,
        bottomleft = usr[3L] +
          h + insety,
        topleft = ,
        top = ,
        topright = usr[4L] -
          insety,
        left = ,
        right = ,
        center = (usr[3L] +
          usr[4L] + h) / 2
      )
    }
  }
  if (plot && bty != "n") {
    if (trace) {
      catn("  rect2(", left + usr[2L] - left, ",", top, ", w=", w, ", h=",
        h, ", ...)",
        sep = ""
      )
    }
    rect2(left + usr[2L] - left, top,
      dx = w, dy = h, col = bg, density = NULL,
      lwd = box.lwd, lty = box.lty, border = box.col
    )
  }
  # print(left)
  xt <- left + xchar + xextra + (w0 * rep.int(
    0:(ncol - 1),
    rep.int(n.legpercol, ncol)
  ))[1L:n.leg]
  yt <- top - 0.5 * yextra - ymax - (rep.int(
    1L:n.legpercol,
    ncol
  )[1L:n.leg] - 1 + !is.null(title)) * ychar
  if (mfill) {
    if (plot) {
      if (!is.null(fill)) {
        fill <- rep_len(fill, n.leg)
      }
      rect2(
        left = xt + usr[2L] - left, top = yt + ybox / 2, dx = xbox, dy = ybox,
        col = fill, density = density, angle = angle,
        border = border
      )
    }
    xt <- xt + dx.fill
  }
  if (plot && (has.pch || do.lines)) {
    col <- rep_len(col, n.leg)
  }
  if (missing(lwd) || is.null(lwd)) {
    lwd <- par("lwd")
  }
  if (do.lines) {
    if (missing(lty) || is.null(lty)) {
      lty <- 1
    }
    lty <- rep_len(lty, n.leg)
    lwd <- rep_len(lwd, n.leg)
    ok.l <- !is.na(lty) & (is.character(lty) | lty > 0) &
      !is.na(lwd)
    if (trace) {
      catn(
        "  segments2(", xt[ok.l] + x.off * xchar + usr[2L] - left, ",",
        yt[ok.l], ", dx=", seg.len * xchar, ", dy=0, ...)"
      )
    }
    if (plot) {
      segments2(xt[ok.l] + x.off * xchar + usr[2L] - left, yt[ok.l],
        dx = seg.len *
          xchar, dy = 0, lty = lty[ok.l], lwd = lwd[ok.l],
        col = col[ok.l]
      )
    }
    xt <- xt + (seg.len + x.off) * xchar
  }
  if (has.pch) {
    pch <- rep_len(pch, n.leg)
    pt.bg <- rep_len(pt.bg, n.leg)
    pt.cex <- rep_len(pt.cex, n.leg)
    pt.lwd <- rep_len(pt.lwd, n.leg)
    ok <- !is.na(pch)
    if (!is.character(pch)) {
      ok <- ok & (pch >= 0 | pch <= -32)
    } else {
      ok <- ok & nzchar(pch)
    }
    x1 <- (if (merge && do.lines) {
      xt - (seg.len / 2) * xchar
    } else {
      xt
    })[ok]
    y1 <- yt[ok]
    if (trace) {
      catn(
        "  points2(", x1 + usr[2L] - left, ",", y1, ", pch=", pch[ok],
        ", ...)"
      )
    }
    if (plot) {
      points2(x1 + usr[2L] - left, y1,
        pch = pch[ok], col = col[ok], cex = pt.cex[ok],
        bg = pt.bg[ok], lwd = pt.lwd[ok]
      )
    }
  }
  xt <- xt + x.intersp * xchar
  if (plot) {
    if (!is.null(title)) {
      text2(left + w * title.adj + usr[2L] - left, top - ymax,
        labels = title, family = title.family,
        adj = c(title.adj, 0), cex = title.cex, col = title.col
      )
    }
    text2(xt + usr[2L] - left, yt,
      labels = legend, adj = adj, cex = cex, family = label.family,
      col = text.col, font = text.font
    )
  }
  invisible(list(
    rect = list(w = w, h = h, left = left, top = top),
    text = list(x = xt, y = yt)
  ))
}

ntw_graph_module <- function(rmt.sparcc) {
  # Get SparCC cooc between current OTUs
  curr.sparcc <- rmt.sparcc
  pos.sparcc <- curr.sparcc
  pos.sparcc[pos.sparcc < 0] <- 0

  # Coerce into igraph object
  curr.graph <- graph.adjacency(curr.sparcc, mode = "upper", weighted = T, diag = F)
  pos.graph <- graph.adjacency(pos.sparcc, mode = "upper", weighted = T, diag = F)

  remove.vertices <- which(degree(curr.graph) == 0)
  keep.vertices <- which(degree(curr.graph) >= 1)

  curr.graph <- delete.vertices(curr.graph, remove.vertices)
  pos.graph <- delete.vertices(pos.graph, remove.vertices)

  E(curr.graph)$sim <- E(curr.graph)$weight
  E(curr.graph)$weight <- abs(E(curr.graph)$weight)

  com <- multilevel.community(pos.graph, weights = E(pos.graph)$weight)
  V(curr.graph)$sg <- paste("module", com$membership, sep = "_")

  return(list(graph = curr.graph, pos.graph = pos.graph, com = com))
}

subnetwork <- function(curr.graph, otu.abs, otu.tax, meta, topn) {
  suppressMessages(library(qgraph, quietly = T))
  library(Matrix)
  #print("curr.graph")
  #print(curr.graph)
  #print("otu.abs")
  #print(otu.abs)  
  #print("otu.tax")
  #print(otu.tax)
  topn <- min(topn, vcount(curr.graph))
  otu.abs <- otu.abs[V(curr.graph)$name, ]
  sub.graph <- induced_subgraph(curr.graph, V(curr.graph)$name %in% names(sort(rowSums(otu.abs), decreasing = T)[1:topn]),
    impl = c("copy_and_delete")
  )
  remove.vertices <- which(degree(sub.graph) == 0)
  sub.graph <- delete.vertices(sub.graph, remove.vertices)
  V(sub.graph)$size <- log2(rowSums(otu.abs)[V(sub.graph)$name] * 1000000 / ncol(otu.abs)) / 6

  if (vcount(sub.graph) >= 100) {
    node.id <- c(1:length(V(sub.graph)$name))
    names(node.id) <- V(sub.graph)$name
    edge <- get.edgelist(sub.graph)
    edge.list <- cbind(node.id[edge[, 1]], node.id[edge[, 2]])
    layout <- qgraph.layout.fruchtermanreingold(edge.list,
      vcount = vcount(sub.graph),
      area = 10 * (vcount(sub.graph)^2), repulse.rad = (vcount(sub.graph)^3.1)
    )
  } else if (vcount(sub.graph) < 100) {
    layout <- layout_nicely(sub.graph)
  }

  V(sub.graph)$layout.X <- layout[, 1]
  V(sub.graph)$layout.Y <- layout[, 2]

  otu.tax <- otu.tax[V(sub.graph)$name, , drop = F]
  tax.split <- strsplit(as.character(otu.tax$taxonomy), ";")
  names(tax.split) <- rownames(otu.tax)
  f <- function(i) unlist(lapply(tax.split, function(x) x[i]))
  tax.mat <- do.call("cbind", lapply(1:7, f))
  colnames(tax.mat) <- c("domain", "phylum", "class", "order", "family", "genus", "species")
  tax.mat <- gsub("^[dpcofgs]_", "", tax.mat)
  # pattern_del = "^Not annotated$|^No blast hit$|^None$|[Uu]nclassified|[Uu]ncultured|[Uu]nidentified|[Uu]ncultivated|^Other$|[Ii]ncertae|[Uu]nknow|[Uu]nassigned"
  pattern_del <- "[Uu]nclassified"
  tax.mat <- gsub(pattern_del, NA, tax.mat)


  for (level in colnames(tax.mat)) {
    # level <- "phylum"
    sub.graph <- set_vertex_attr(sub.graph, paste0(level), value = tax.mat[, level])
    tax.list <- unique(tax.mat[, level])
    tax.list <- tax.list[!is.na(tax.list)]
    f1 <- function(x) sum(V(sub.graph)$size[which(tax.mat[, level] == x)])
    sorted <- which(sort(vapply(tax.list, f1, 0), decreasing = T) >= 0)
    sub.graph <- set_vertex_attr(sub.graph, paste0(level, ".sort"), value = sorted[vertex_attr(sub.graph)[[level]]])
  }
  # aggregate(t(otu.abs), list(meta[, 2]), mean)

  f2 <- function(i) {
    col.idx <- which(colnames(otu.abs) %in% rownames(meta)[meta[, 2] == i])
    rowSums(otu.abs[V(sub.graph)$name, col.idx, drop = F]) / length(col.idx)
  }
  otu.abs.grp <- vapply(unique(meta[, 2]), f2, rep(0, vcount(sub.graph)))
  sub.graph <- set_vertex_attr(sub.graph, "pie.size", value = lapply(rownames(otu.abs.grp), function(i) otu.abs.grp[i, ]))
  V(sub.graph)$sg.sort <- which(sort(table(V(sub.graph)$sg), decreasing = T) >= 0)[V(sub.graph)$sg]
  return(sub.graph)
}

plot_network <- function(sub.graph = sub.graph, annotation.col = "module", node.color = "NPG", edge.color = "BrBG", top = 10,
                         m.title.text = "Network Plot", m.title.family = "serif", m.title.size = 14, m.title.col = "#000000",
                         l.title.text = NULL, l.title.text.2 = "Similarity", l.title.family = "serif", l.title.size = 12, l.title.col = "#000000",
                         l.label.family = "serif", l.label.size = "12", l.label.col = "#000000", edge_col_alpha = 1.0, edge_width_exp = 1.0, number = 1.0) {
  layout <- cbind(V(sub.graph)$layout.X, V(sub.graph)$layout.Y)
  E(sub.graph)$curved <- 0.25

  # sim: [0.4,1]使用渐变色, [0,0.4)使用固定颜色(三色的中间色)
  ecolor.ls <- c(
    colorRampPalette(color.continuous.ls[[edge.color]][1:2], bias = 0.3, alpha = edge_col_alpha)(60),
    rep(paste0(color.continuous.ls[[edge.color]][2], substring(rgb(0, 0, 0, edge_col_alpha), 8)), 81),
    colorRampPalette(color.continuous.ls[[edge.color]][2:3], bias = 0.3, alpha = edge_col_alpha)(60)
  )
  ecolor <- ecolor.ls[100 + signif(E(sub.graph)$sim * 100, 1)]

  vertex.shape <- "circle"
  vertex.color <- NULL
  vertex.pie <- NULL
  vertex.pie.color <- NULL

  if (annotation.col != "group") {
    vcolor.ls <- rep_len(color.ls[[node.color]], top)
    sorted <- switch(annotation.col,
      module = "sg.sort",
      phylum = "phylum.sort",
      class = "class.sort",
      order = "order.sort",
      family = "family.sort",
      genus = "genus.sort",
      species = "species.sort"
    )

    vertex.color <- vcolor.ls[(1:top)[vertex_attr(sub.graph)[[sorted]]]]
    vertex.color[is.na(vertex.color)] <- "#bdbdbd"
    lab <- vertex_attr(sub.graph)[[gsub(".sort", "", sorted)]]
    srt <- vertex_attr(sub.graph)[[sorted]]
    lab <- lab[!is.na(lab)]
    srt <- srt[!is.na(srt)]
    sorted.lab <- unique(lab[sort(srt, index.return = T)$ix])
    legend.lab <- sorted.lab[1:top]
    legend.lab <- legend.lab[!is.na(legend.lab)]
    # sorted.col <- unique(vertex.color[vertex.color != '#bdbdbd'][sort(srt, index.return = T)$ix])
    legend.col <- vcolor.ls[1:length(legend.lab)]
    # print(legend.col)
  } else if (annotation.col == "group") {
    vertex.shape <- "pie"
    pie.size <- t(do.call(rbind, V(sub.graph)$pie.size))
    vertex.pie <- data.frame(pie.size)
    vertex.pie.color <- rep(list(rep_len(color.ls[[node.color]], nrow(pie.size))), vcount(sub.graph))
    legend.lab <- rownames(vertex.pie)
    legend.col <- unique(vertex.pie.color)[[1]]
  }

  l.title.text <- ifelse(is.null(l.title.text),
    ifelse(annotation.col %in% c("module", "group"),
      paste0(tools::toTitleCase(annotation.col), "s"),
      tools::toTitleCase(annotation.col)
    ),
    l.title.text
  )
  # l.title.text <- ifelse(annotation.col %in% c("module", "group"), paste0(l.title.text, "s"), l.title.text)
  text.font <- ifelse(annotation.col %in% c("phylum", "class", "order", "family", "genus", "species"), 3, 1)
  par(mar = c(0, 0, 2, max(max(nchar(legend.lab)) * 0.8 * l.label.size / 16, (nchar("l.label.size") - 3) * l.title.size / 16)))
  plot(sub.graph,
    layout = layout,
    fade = TRUE,
    bg = NA,
    trans = TRUE,
    edge.arrow.size = 0,
    edge.color = ecolor,
    edge.width = (E(sub.graph)$weight * 4 - min(E(sub.graph)$weight) * 4 + 0.5) * edge_width_exp,
    edge.alpha = 0.6,
    vertex.label = NA,
    vertex.size = V(sub.graph)$size * number,
    vertex.shape = vertex.shape,
    vertex.color = vertex.color,
    vertex.pie = vertex.pie,
    vertex.pie.color = vertex.pie.color,
    vertex.frame.color = NA
  )
  scl <- 11.5
  if (length(legend.lab) > 0) {
    a <- legend.m("topright",
      title = l.title.text, legend.lab, # inset=c(-0.05, 0),
      title.family = l.title.family, label.family = l.label.family,
      title.col = l.title.col, text.col = l.label.col, text.font = text.font, title.cex = l.title.size / scl,
      title.adj = 0, bty = "n", col = NA, pch = 22, cex = l.label.size / scl,
      pt.bg = legend.col
    )
  }
  b <- legend.m("bottomright",
    title = l.title.text.2, c("-1.0", "-0.9", "-0.8", "-0.7", " 0.7", " 0.8", " 0.9", " 1.0"),
    title.family = l.title.family, label.family = l.label.family,
    title.col = l.title.col, text.col = l.label.col, title.cex = l.title.size / scl,
    title.adj = 0, bty = "n", pch = "--", cex = l.label.size / scl, pt.cex = l.label.size / 8, pt.lwd = 2,
    col = ecolor.ls[100 + c(-0.99, -0.9, -0.8, -0.7, 0.7, 0.8, 0.9, 0.99) * 100]
  )
  title(m.title.text, cex.main = m.title.size / scl, font.main = 1, col.main = m.title.col, family = m.title.family)
  # print(par("usr"))
  # print(a)
  # print(b)
}

color.ls <- list(
  "Classic" = c(
    "#FF6A00", "#FFD11A", "#99A7FF", "#5FC6FF", "#ABDF67", "#56D6B6", "#80B3FF",
    "#C06CEB", "#FF6262", "#815293", "#FFCA80", "#FF9933", "#FF964A", "#FFCC00",
    "#A2AFFF", "#6CCBFF", "#ACEC58", "#49F7CC", "#A9CAFB", "#DB94FF", "#FF7F7F",
    "#AF67CA","#FFB958","#FF9831"
  ),
  "Vitality" = c(
    "#2E8AE6", "#36aee4", "#17D8E6", "#3DCC9C", "#8ADD7A", "#C0E673", "#FEDF66",
    "#FEB266", "#FA7D64", "#e7688f", "#b45fbb", "#717cdc", "#5CA3EA", "#7ACEF3",
    "#79EEF6", "#63DDB4", "#A6EC99", "#D2EC9D", "#FCEBA7", "#F9CA9B", "#FCA08D",
    "#F085A6", "#C880CE", "#939BDE"
  ),
  "Retro" = c(
    "#187679", "#E6382E", "#FFD119", "#C27F35", "#FE685F", "#887A81", "#CC525C",
    "#FA9A4B", "#44BBA4", "#A7A09F", "#5C9966", "#86BF8B", "#418E91", "#E7716A",
    "#F3D455", "#C78E4F", "#FE685F", "#A8959F", "#CC666E", "#FAB276", "#5BBDAA",
    "#BDB3B1", "#6DB97A", "#A0D6A5"
  ),
  "Summer" = c(
    "#FF735A", "#5BCCB6", "#4782B3", "#EB7BC0", "#FFAA33", "#FED840", "#AB80F5",
    "#EACC93", "#5C9966", "#A0C896", "#EB8D8E", "#CEAFAF", "#FF9B89", "#89DACB",
    "#6FA1CA", "#EC9DCE", "#FFC26D", "#FEE376", "#C3A4F8", "#F0DAB2", "#77C785",
    "#BBD8B4", "#F1ADAE", "#DCC6C6"
  ),
  "Funny" = c(
    "#7C54FF", "#FED840", "#2D928F", "#69DFDC", "#FFA367", "#BDB6E4", "#5AA4C9",
    "#98D9AD", "#5490DE", "#C574D5", "#FF5C5C", "#9777FF", "#FEE067", "#58A8A6",
    "#86E3E1", "#FFB686", "#CAC5E9", "#7CB6D4", "#8BE5A8", "#77A7E5", "#D190DD",
    "#FF7D7D", "#89D7E1"
  ),
  "Refresh" = c(
    "#F3C625", "#439A60", "#6DBDF2", "#4670C2", "#FF9139", "#BDB6E4", "#F35F25",
    "#ECBA82", "#8F6DD0", "#C24664", "#CF8395", "#A69374", "#F5D151", "#69AE80",
    "#8ACAF5", "#6B8DCE", "#FFA761", "#CAC5E9", "#F57F51", "#F0C89B", "#A58AD9",
    "#CE6B83", "#D99CAA", "#B8A990"
  ),
  "Mystery" = c(
    "#3369FF", "#36D2B8", "#7258F3", "#DB8D76", "#47B359", "#8545E6", "#E0B18B",
    "#0095FF", "#52CC8F", "#6675FF", "#CC516E", "#5CA9E6", "#5C87FF", "#5EDBC6",
    "#8E79F5", "#E2A491", "#6CC27A", "#9D6AEB", "#E6C1A2", "#33AAFF", "#75D6A5",
    "#8591FF","#D6748B","#7DBAEB"
  ),
  "Spring" = c(
    "#0F8299", "#12B3B3", "#6CD99F", "#ACE673", "#FFDB4D", "#4C993D", "#91B362",
    "#40886A", "#84C2B7", "#278C78", "#35CF80", "#99B3CC", "#3EA4B8", "#57C8C8",
    "#82DBAC", "#B9EA8A", "#FDDA54", "#71B963", "#B8D78E", "#63B794", "#98E2D5",
    "#4EAC99", "#78DCA9", "#96B8D9"
  ),
  "Science" =c(
    "#3A4892", "#ED0000", "#008B45", "#631879", "#00817F", "#BA0020", "#5F549A",
    "#A10055", "#7F807F", "#A93B52", "#9F6D25", "#545A62", "#50557D", "#8A5C4E",
    "#9A3C5D", "#883A77", "#96546A", "#626489", "#7E4372", "#C85113", "#407354",
    "#5C3B7B", "#657167", "#AC293F", "#774989", "#9D3860", "#727285", "#CC2C31",
    "#6E7E35", "#5E3F6D", "#3C6C7E", "#A54137", "#83497B", "#962866", "#8D6B75",
    "#51568D", "#666D92", "#ED7777", "#468B68", "#6E4979", "#418180", "#BA5D6D",
    "#7D779A", "#A1517B", "#808080", "#A9727D", "#9F8662", "#5B5E62", "#67697D",
    "#8A736C"
  ),
  "NPG" = c(
    "#E54B34", "#4CBAD4", "#009F86", "#3B5387", "#F29A7F", "#8491B3", "#91D1C1",
    "#DC0000", "#7E6047", "#CCCCCC", "#BC8B83", "#33ADAD", "#347988", "#9F7685",
    "#C1969A", "#8BB0BB", "#CE8662", "#B04929", "#A59487", "#E3907E", "#D46F5B",
    "#41B4C1", "#278C87", "#726486", "#DA988C", "#88A0B7", "#B9AC91", "#C63517",
    "#927A66", "#DBAEA4", "#97A4AB", "#21A69A", "#3A6688", "#C98882", "#A593A7",
    "#8EC0BE", "#D85935", "#985738", "#B9AFA9", "#E67059", "#E5BFB9", "#B2CED4",
    "#779F99", "#747A87", "#F2DCD5", "#A7ABB3", "#C1D1CD", "#DCA5A5", "#7E7770",
    "#CCCCCC"
  ),
  "Lancet" = c(
    "#00468B", "#EC0000", "#41B43F", "#0099B3", "#925E9F", "#FDAE91", "#AC002A",
    "#ACB6B6", "#9E3B4F", "#B2811E", "#40A67D", "#6B7EA9", "#C98599", "#D7675A",
    "#B86E6B", "#6A7BA1", "#6E4D6D", "#D1793E", "#5EAD73", "#6694AE", "#AE80A1",
    "#EAA392", "#B46264", "#949CAB", "#C65356", "#8D9D4B", "#4D9F9B", "#8A7CA4",
    "#E3ABA9", "#C26161", "#B69C9A", "#596D96", "#46688B", "#EC7676", "#7BB47A",
    "#5AA6B3", "#997F9F", "#FDD6C7", "#AC566B", "#B1B6B6", "#9E6D76", "#B29A68",
    "#73A692", "#8A93A9", "#C9A7B1", "#D79F99", "#B89392", "#868EA1", "#6E5E6E",
    "#D1A588"
  ),
  "NEJM" = c(
    "#BB3B28", "#0072B4", "#E08626", "#1F854D", "#7876B1", "#6E99AC", "#DC91FF",
    "#ED4C97", "#905B6E", "#A07C74", "#928A3C", "#587F7F", "#7487AF", "#A897D5",
    "#E970C9", "#D6435F", "#A86463", "#7C7E95", "#BA9554", "#52826E", "#858BB0",
    "#99A2C1", "#E39AE4", "#E26E95", "#747291", "#C2916E", "#6E8856", "#758298",
    "#8198AE", "#CCAAEA", "#EC82BF", "#C96265", "#BB7B72", "#5A93B4", "#E0B383",
    "#528569", "#9494B1", "#8DA3AC", "#EEC8FF", "#ED9DC2", "#90767F", "#A08E8A",
    "#928E67", "#6C7F7F", "#929BAF", "#BFB6D5", "#E9ACD9", "#D68D9B", "#A88686",
    "#898A95"
  ),
  "JAMA" = c(
    "#374D54", "#DF8E44", "#00A0D4", "#B24645", "#79AE97", "#6A6599", "#7F796B",
    "#8E6E4F", "#A7988E", "#91778A", "#A07F6C", "#748998", "#776E82", "#5C6360",
    "#655E52", "#C6946A", "#6F8CAF", "#AB6558", "#779C98", "#71698D", "#6E6D65",
    "#B67E4A", "#7B9DB1", "#A56167", "#919781", "#6F7798", "#7C7376", "#49585A",
    "#465154", "#DFB792", "#6ABAD4", "#B27C7B", "#93AEA3", "#827F99", "#7F7C75",
    "#8E7E6F", "#A7A09B", "#91848E", "#A09086", "#869198", "#7D7882", "#606362",
    "#65625C", "#C6AD98", "#8F9EAF", "#AB8882", "#8A9C9A", "#7F7B8D", "#6E6E6A",
    "#B69A80"
  ),
  "Report1" = c(
    "#BF5A17", "#F0017F", "#386CB0", "#FDBF85", "#BEADD3", "#7FC97F", "#FA7F72",
    "#666666", "#B4B1B1", "#D8434F", "#A95597", "#AA949D", "#E1B6AD", "#A2BCAA",
    "#C7A978", "#B1746C", "#8C8A8A", "#C28665", "#CC5036", "#CE3F8A", "#7B7FA7",
    "#EFBB9A", "#B1B5BF", "#A7BA7B", "#D67A6F", "#787878", "#BE9B8A", "#E42F67",
    "#7D63A3", "#D4A992", "#D0B2C1", "#92C394", "#E29675", "#8C6D69", "#A09D9D",
    "#C27140", "#BF8C6B", "#F079B7", "#748EB0", "#FDDEC1", "#C9C0D3", "#A4C9A4",
    "#FABCB6", "#666666", "#B4B3B3", "#D88D93", "#A97FA0", "#AA9FA3", "#E1CCC7",
    "#AFBCB3"
  ),
  "Report2" = c(
    "#FF6600", "#FFFF66", "#009966", "#FF6666", "#666600", "#CCFFCC", "#669933",
    "#339966", "#FFB637", "#9ACB68", "#A78A65", "#B26B39", "#9BAF69", "#99CA7E",
    "#52984E", "#B0893E", "#FFAC57", "#D3E587", "#7A9371", "#D88671", "#83894D",
    "#BEE4B4", "#6C9857", "#849262", "#FFE47A", "#77B27A", "#D49281", "#8C723C",
    "#BDD6A8", "#8BB16F", "#5A986A", "#D99353", "#FFB380", "#FFFFB3", "#4D9980",
    "#FFB3B3", "#666633", "#E6FFE6", "#809966", "#669980", "#FFDB9B", "#B3CB9A",
    "#A79986", "#B28F76", "#A5AF8C", "#B2CAA4", "#759873", "#B09C77", "#FFD6AB",
    "#DCE5B6")
)

color.continuous.ls <- list(
  "BrBG" = c("#8C510A", "#F5F1E7", "#01665E"),
  "PiYG" = c("#C51B7D", "#F8F0F4", "#4D9221"),
  "RdBu" = c("#B2182B", "#F8EFE9", "#2166AC"),
  "bl2rd" = c("#0000FF", "#0CE2F2", "#FF0000"),
  "gnbu" = c("#084081", "#6AC1C8", "#F7FCF0"),
  "matlablike" = c("#0000AA", "#A1FFDB", "#AA0000"),
  "Gwr" = c("#0000FF", "#ffffff", "#FF0000"),
  "Bwr" = c("#3399CC", "#ffffff", "#FF6666")
)

main <- function(conf) {
  if (conf != "") {
    source(conf)
  }
  input <- paste0(indir, "/", input)
  input <- readChar(input, file.info(input)$size)

  results <- unserialize(memDecompress(base64decode(input), "g"))
  is.wholenumber <-
    function(x, tol = .Machine$double.eps^0.5) abs(x - round(x)) < tol
  edge_col_alpha <- 1.0
  edge_width_exp <- 1.0
  if (!(top_mod <= 20 && top_mod >= 1 && is.wholenumber(top_mod))) {
    stop("invalid 'top_mod'")
  }
  if (!(top_tax <= 20 && top_tax >= 1 && is.wholenumber(top_tax))) {
    stop("invalid 'top_tax'")
  }
  if (exists("edge_col_alpha") && !(edge_col_alpha <= 1 && edge_col_alpha >= 0)) {
    stop("invalid 'edge_col_alpha'")
  }
  if (exists("edge_width_exp") && !(edge_width_exp <= 10 && edge_width_exp >= 0)) {
    stop("invalid 'edge_width_exp'")
  }
  # file name
  plot.pre <- "network"
  gml.name <- "network.gml"

  # 6.1没有结果时，输出message内容到png
  if (class(results) == "character") {
    # nchar.num <- nchar(results) - nchar(iconv(results, "UTF-8", "ASCII", "")) / 2
    str.split <- strsplit(results, "")[[1]]
    str.width <- nchar(str.split, type = "width")
    str.width[which(str.width == 2)] <- 1.625
    insert <- c()
    for (i in 1:length(str.split)) {
      if (sum(str.width[1:i]) %% 60 <= 1) if (is.null(insert) || (!is.null(insert) && (i - insert[length(insert)] > 1))) insert <- append(insert, i)
    }
    insert <- insert + 0:(length(insert) - 1)
    for (i in insert) str.split <- append(str.split, "\n", after = i)
    string <- paste0(str.split, collapse = "")

    png(file.path(outdir, paste0(plot.pre, ".png")), width = 12, height = 10, units = "in", res = 100)
    plot.new()
    text(0, 0.5, string, pos = 4, family = "mono", cex = 1.5)
    dev.off()
    return(NULL)
  }
  #print("end")
  rmt.sparcc <- results$rmt.sparcc
  otu.tax <- results$otu_tax
  otu.abs <- results$otu_abs

  graph.list <- ntw_graph_module(rmt.sparcc)
  curr.com <- graph.list[["com"]]
  curr.graph <- graph.list[["graph"]]
  pos.graph <- graph.list[["pos.graph"]]

  meta <- results$meta
  # topn <- 2000
  sub.graph <- subnetwork(curr.graph, otu.abs, otu.tax, meta, topn)
  annotation.col <- ifelse(anno_col == "taxon", level, anno_col)
  top <- switch(anno_col,
    module = top_mod,
    taxon = top_tax,
    group = NULL
  )
  if (!file.exists(outdir)) dir.create(outdir, recursive = T)
  pfun <- function() {
    plot_network(
      sub.graph = sub.graph, annotation.col = annotation.col, node.color = node_col, edge.col = edge_col, top = top,
      m.title.text = m_title_text, m.title.family = m_title_family, m.title.size = m_title_size, m.title.col = m_title_col,
      l.title.text = l_title_text, l.title.text.2 = "Similarity", l.title.family = l_title_family, l.title.size = l_title_size, l.title.col = l_title_col,
      l.label.family = l_label_family, l.label.size = l_label_size, l.label.col = l_label_col, number = number
    )
  }

  # save plot
  # svg(file.path(outdir, paste0(plot.pre, '.svg')), width = 12, height = 10)
  # pfun()
  # dev.off()


  png(file.path(outdir, paste0(plot.pre, ".png")), width = 12, height = 10, units = "in", res = 300)
  pfun()
  dev.off()

  pdf(file.path(outdir, paste0(plot.pre, ".pdf")), width = 12, height = 10)
  pfun()
  dev.off()

  # pdf to png
  # system(paste("pdftoppm -png -r 300 -singlefile", file.path(outdir, paste0(plot.pre, '.pdf')), file.path(outdir, plot.pre), sep = " "))

  # save gml
  for (attr in c("layout.X", "layout.Y", "domain.sort", "phylum.sort", "class.sort", "order.sort", "family.sort", "genus.sort", "species.sort", "sg.sort")) {
    sub.graph <- delete_vertex_attr(sub.graph, attr)
  }
  suppressWarnings(write_graph(sub.graph, file.path(outdir, gml.name), format = "gml"))
}

argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  main(argv[1])
}
