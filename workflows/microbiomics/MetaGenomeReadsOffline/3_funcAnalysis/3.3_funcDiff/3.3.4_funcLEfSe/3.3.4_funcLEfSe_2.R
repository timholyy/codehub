#!/usr/bin/env Rscript

set.seed(666)
## 用于测试
# source("input/5.5_lefse_analysis_3.conf")

## 载入R包
suppressWarnings(suppressMessages(library(phyloseq)))
suppressWarnings(suppressMessages(library(ggtree)))
suppressWarnings(suppressMessages(library(microbiomeViz)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(base64enc)))
suppressMessages(library(data.table))

load_map_from_string <- function(map_str) {
  meta <- fread(map_str, header = T, sep = "\t", colClasses = 'character', data.table = F)
  rownames(meta) <- meta[,1]
  meta <- meta[,-1]
  return(meta)
}

load_data_from_string <- function(data_str, header = F) {
  #data <- read.table(data_str, header = header, sep = "\t", row.names = 1, check.names = F, comment.char = "@")
  data <- fread(data_str, header = T, sep = "\t",  check.names = F, data.table = F)
  rownames(data) <- data[,1]
  data <- data[,-1]
  return(data)
}

## 主题样式
get_main_theme <- function(fill = "white", position = "right", sub_family = "sans", sub_face = "plain", sub_colour = "black", sub_size = 14, sub_hjust = 0.5, sub_vjust = 0.5, sub_angle = 0, family = "sans", face = "plain", colour = "black", size = 16, hjust = 0.5, vjust = 0.5, angle = 0) {
  return(theme(
    panel.background = element_rect(fill = fill), ## 背景色
    legend.position = position, ## 图例位置
    plot.title = element_text(
      family = family, ## 主标题字体
      face = face, ## 主标题加粗、倾斜等格式
      colour = colour, ## 主标题颜色
      size = size, ## 主标题字号
      hjust = hjust, ## 其他
      vjust = vjust, ## 其他
      angle = angle
    ),
    plot.subtitle = element_text(
      family = sub_family, ## 副标题字体
      face = sub_face, ## 副标题加粗、倾斜等格式
      colour = sub_colour, ## 副标题颜色
      size = sub_size, ## 副标题字号
      hjust = sub_hjust, ## 其他
      vjust = sub_vjust, ## 其他
      angle = sub_angle
    )
  ))
}
### 图例
get_legend_theme <- function(title_family = "sans", title_face = "plain", title_colour = "black", title_size = 14, title_hjust = 0, title_vjust = 0.5, title_angle = 0, text_family = "sans", text_face = "plain", text_colour = "black", text_size = 14, text_hjust = 0, text_vjust = 0.5, text_angle = 0) {
  return(theme(
    legend.title = element_text(
      family = title_family, ## 图例标题字体
      face = title_face, ## 图例标题加粗、倾斜等格式
      colour = title_colour, ## 图例标题颜色
      size = title_size, ## 图例标题字号
      hjust = title_hjust, ## 其他
      vjust = title_vjust, ## 其他
      angle = title_angle
    ), ## 其他
    legend.text = element_text(
      family = text_family, ## 图例标题字体
      face = text_face, ## 图例标题加粗、倾斜等格式
      colour = text_colour, ## 图例标题颜色
      size = text_size, ## 图例标题字号
      hjust = text_hjust, ## 其他
      vjust = text_vjust, ## 其他
      angle = text_angle
    )
  )) ## 其他
}

get_offset <- function(x) {
  (x * 0.2 + 0.2)^2
} ## 定义强调框半径

get_angle <- function(node) {
  data <- p$data
  sp <- tidytree::offspring(data, node)$node
  sp2 <- c(sp, node)
  sp.df <- data[match(sp2, data$node), ]
  mean(range(sp.df$angle))
} ## 定义角度

geom_hilight <- function(node, fill = "steelblue", alpha = .5, extend = 0, extendto = NULL) {
  data <- NULL
  stat <- "hilight"
  position <- "identity"
  show.legend <- NA
  na.rm <- TRUE
  inherit.aes <- FALSE
  check.aes <- FALSE

  default_aes <- aes_(x = ~x, y = ~y, node = ~node, parent = ~parent, branch.length = ~branch.length)
  mapping <- default_aes

  l <- layer(
    stat = StatHilight,
    data = data,
    mapping = mapping,
    geom = GeomRect,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    check.aes = check.aes,
    params = list(
      node = node,
      fill = fill,
      alpha = alpha,
      extend = extend,
      extendto = extendto,
      na.rm = na.rm
    )
  )
  return(l)
}
get_plot_single <- function(process_result, main_theme, legend_theme, legend_theme2, main_title, legend_pos, legend_pos2, legend_title, legend_title2, col, subtitle) {
  q <- process_result$q
  q2 <- process_result$q2
  data <- process_result$data
  d <- process_result$d
  nkey <- process_result$nkey
  node_ids <- process_result$node_ids
  lda_thres <- process_result$lda_thres
  q <- q + guides(fill = guide_legend(
    title = legend_title, title.position = "top", ## 主图；添加大图例标题内容，改变其位置
    override.aes = list(fill = alpha(d$color, d$alpha)), ## 大图例颜色
    nrow = ifelse((legend_pos == "left" | legend_pos == "right"), 25, ceiling(nkey / 3))
  )) + ## 大图例行数
    theme(legend.position = legend_pos) + ## 大图例位置
    labs(title = main_title, subtitle = ifelse(subtitle, paste0("The current LDA threshold is ", round(as.numeric(lda_thres), 2)), "")) + ## 主图标题
    main_theme + ## 添加整体主题
    legend_theme ## 添加大图例主题
  ### 小图例绘制
  nkey2 <- length(data$group)
  q2 <- ggplot(data) +
    geom_rect(aes_(fill = ~group, xmin = ~x, xmax = ~x, ymin = ~y, ymax = ~y), inherit.aes = F) +
    scale_fill_manual(values = col) + ## 填充颜色
    guides(fill = guide_legend(
      title = legend_title2, ## 添加小图例标题
      title.position = ifelse((legend_pos2 == "top" | legend_pos2 == "bottom"), "left", ifelse(legend_pos == legend_pos2, "left", "top")),
      ## 小图例标题位置
      override.aes = list(fill = alpha(data$col, data$alpha)), ## 小图例颜色
      nrow = ifelse((legend_pos2 == "top" | legend_pos2 == "bottom"), 1 + nkey2 %/% 6, ifelse(legend_pos == legend_pos2, 1 + nkey2 %/% 6, 5))
    )) + ## 小图例的行数
    theme(
      legend.position = ifelse(legend_pos2 == "left", "right", ifelse(legend_pos2 == "right", "left", legend_pos2)), ## 小图例相对它的图的位置
      plot.background = element_rect(I(0), linetype = 0), ## 绘图区域背景透明，无外框
      panel.background = element_rect(I(0)), ## 面板区域背景透明
      panel.grid = element_line(color = NA), ## 网格线透明
      axis.title = element_blank(), ## 坐标标题为空
      axis.text = element_blank(), ## 坐标标签为空
      axis.ticks = element_blank(), ## 坐标刻度为空
      legend.background = element_rect(I(0), linetype = 1)
    ) + ## 图例背景透明
    legend_theme2 ## 添加小图例主图
  return(list(q, q2, nkey2))
}
process <- function(map, lefse.data, tax.data, otu.data, level_max, lda, top, abund_aft, col) {
  sample_SUM <- colSums(otu.data)
  samples <- names(sample_SUM)
  
  if (length(grep("L3__", rownames(lefse.data))) >0) {
      level_max=level_max
  } else {
      level_max="second"
  }

  ### 显示的最高分类水平
  if (level_max == "second") {
    filter <- setdiff(1:nrow(lefse.data), grep("L3__", rownames(lefse.data)))
    level <- 2
  } else {
    filter <- c(1:nrow(lefse.data))
    level <- 3
  }
  #print(level_max)
  tax.data <- tax.data[, 1:level]
  lefse.data <- lefse.data[filter, , drop = F]
  lda <- as.numeric(lda)

  ### 按照top值重新确定lda_thres
  if (length(which(lefse.data[, 3] >= lda)) > top) {
    lda_thres <- sort(lefse.data[, 3], decreasing = T)[top]
  } else {
    lda_thres <- lda
  }

  otu.data <- t(t(otu.data) / sample_SUM) ## 按样本求均值；不变
  n <- length(sample_SUM)
  otu.data2 <- log(otu.data * 1000000 + 1, 2)
  data <- list()
  OTU <- otu_table(as.matrix(otu.data2), taxa_are_rows = TRUE)
  TAX <- tax_table(tax.data)
  # physeq = fix_duplicate_tax(phyloseq(OTU, TAX))
  physeq <- phyloseq(OTU, TAX)
  ### Lefse分析后按丰度过滤
  if (as.numeric(abund_aft) != 0) { ## 丰度过滤阈值
    tr <- parsePhyloseq(physeq, use_abundance = T)
    node.data <- as.data.frame(ggtree(tr)$data)
    node.data$label <- sub("^...", "", node.data$label)
    rownames(node.data) <- node.data$label

    taxa <- list()
    taxa <- lapply(1:(level - 1), function(x) {
      levels(as.factor(as.vector(physeq@tax_table[, x + 1])))
    })
    taxa_list <- c("second", "third")[1:level]
    remain <- c()
    threshold <- log(as.numeric(abund_aft) * 1000000 + 1, 2) ## 转化阈值
    for (j in ((level - 2) + 1):1) {
      for (i in 1:length(taxa[[j]])) {
        parent <- unique(physeq@tax_table[which(physeq@tax_table[, taxa_list[j]] == taxa[[j]][i]), j])
        member <- rownames(physeq@tax_table)[which(physeq@tax_table[, taxa_list[j]] == taxa[[j]][i])]
        if (is.na(grep(paste(lefse.data[which(lefse.data[, 2] != "" & as.numeric(lefse.data[, 3]) >= lda_thres), 5], collapse = "|"), physeq@tax_table[member, taxa_list[j]])[1]) && sum(rowSums(physeq@otu_table[member, ]) / n) < threshold && (!physeq@tax_table[member, taxa_list[j]] %in% remain)) {
          physeq@tax_table[member, taxa_list[j]] <- paste("unclassified_", as.character(parent[1]), sep = "")
        } else {
          remain <- c(remain, parent)
        }
      }
    } ## 本质是通过将该taxa名添加unclassified的前缀来隐藏该taxa
    # 	physeq = fix_duplicate_tax(physeq)
  }
  ### 建树
  tr <- parsePhyloseq(physeq, use_abundance = T)
  node.data <- as.data.frame(ggtree(tr)$data)
  node.data$label <- sub("^...", "", node.data$label)
  rownames(node.data) <- node.data$label

  groups <- factor(as.character(lefse.data[which(lefse.data[, 2] != "" & as.numeric(lefse.data[, 3]) >= lda_thres), 2]), levels = unique(map[, 2])[which(unique(map[, 2]) %in% as.character(lefse.data[which(lefse.data[, 2] != "" & as.numeric(lefse.data[, 3]) >= lda_thres), 2]))])

  # col=col[1:n]    ## 注意 实际不需要这么多颜色
  lefse_lists <- data.frame(
    node = lefse.data[which(lefse.data[, 2] != "" & as.numeric(lefse.data[, 3]) >= lda_thres), 5],
    color = col[groups],
    stringsAsFactors = FALSE
  )
  return(list("lefse_lists" = lefse_lists, "lefse.data" = lefse.data, "lda_thres" = lda_thres, "tr" = tr, "color_name_bk" = color_name, "level_max_bk" = level_max, "abund_aft_bk" = abund_aft, "lda_bk" = lda, "top_bk" = top, "level" = level, "groups" = groups))
}

get_plot_full <- function(process_result, main_title, main_theme, legend_theme, legend_theme2, short.labs, legend_title, legend_pos, legend_pos2, subtitle, col) {
  tr <- process_result$tr
  lefse.data <- process_result$lefse.data
  lda_thres <- process_result$lda_thres
  lefse_lists <- process_result$lefse_lists
  level <- process_result$level
  groups <- process_result$groups

  p <- ggtree(tr, color = "grey50") + theme_tree() + layout_fan(angle = 10) ## 骨架图
  ### 如果没有显著的节点；只绘制骨架
  if (length(lefse.data[which(lefse.data[, 2] != "" & as.numeric(lefse.data[, 3]) >= lda_thres), 5]) == 0) {
    nkey <- 0
    q <- p + geom_point2(aes(size = I(nodeSize) + 1), fill = "white", shape = 21, alpha = 1) +
      labs(title = main_title, subtitle = ifelse(subtitle, paste0("The current LDA threshold is too large")), "") +
      main_theme

    return(list(q))
  } else {
    ### 存在显著节点；标准绘图
    #### 定义其他变量
    anno.data <- arrange(lefse_lists, node) ## 定义显著的节点数据集
    hilight.color <- anno.data$color ## 添加显著节点颜色
    node_list <- anno.data$node ## 获取显著节点名称列表
    p$data$label <- sub("^...", "", p$data$label) ## 删除lable中多的前三个字符"l__"
    node_ids <- (p$data %>% filter(label %in% as.character(node_list)) %>% arrange(x))$node ## 将这个列表和树图中的节点的列表校验；获取ID列表
    node_list <- (p$data %>% filter(label %in% as.character(node_list)) %>% arrange(x))$label ## 获取名称列表
    rownames(anno.data) <- anno.data$node
    anno.data <- anno.data[as.character(node_list), ] ## 显著节点整理排序
    hilight.color <- anno.data[as.character(node_list), "color"] ## 显著节点颜色
    anno <- rep("white", nrow(p$data)) ## 定义树中节点的填充颜色

    #### 添加强调框
    for (i in length(node_ids):1) {
      n <- node_ids[i]
      color <- hilight.color[i]
      anno[n] <- color
      mapping <- p$data %>% filter(node == n)
      nodeClass <- as.numeric(mapping$nodeClass)
      offset <- get_offset(nodeClass)
      p <- p + geom_hilight(node = n, fill = color, alpha = 0.4, extendto = level - 0.2 + 0.25 * as.numeric(nodeClass))
    }

    p$layers <- rev(p$layers) ## 翻转图层顺序

    #### 添加节点
    p <- p + geom_point2(aes(size = I(nodeSize) + 1), fill = anno, shape = 21, alpha = 1)

    #### 添加显著节点的标签
    short.labs.anno <- NULL
    for (i in 1:length(node_ids)) {
      n <- node_ids[i]
      mapping <- p$data %>% filter(node == n)
      # nodeClass <- as.numeric(mapping$nodeClass)
      lab <- short.labs[i]
      # short.labs <- short.labs[-1]
      if (is.null(short.labs.anno)) {
        short.labs.anno <- data.frame(lab = lab, annot = mapping$label, stringsAsFactors = F)
      } else {
        short.labs.anno <- rbind(short.labs.anno, c(lab, mapping$label))
      }
      # offset <- get_offset(nodeClass) - 0.4
      # angle <- get_angle(n) + 90
      # p <- p + geom_cladelabel(node = n, label = lab,  angle = angle, fontsize = 1.5 + sqrt(nodeClass), offset = offset, barsize = 0, hjust = 0.5)
      p$data$label[n] <- lab
    }
    p <- p + geom_text2(aes(subset = (node %in% node_ids), label = label, x = x + 0.2, angle = ifelse((angle > 80 & angle < 260), angle - 190, angle))) ##  主图基本完成

    #### 主图添加大图例
    d <- data.frame(
      color = as.character(anno.data$color), ## 大图例数据
      clade = factor(paste(short.labs.anno$lab, ": ", short.labs.anno$annot, sep = ""),
        levels = paste(short.labs.anno$lab, ": ", short.labs.anno$annot, sep = "")
      ),
      x = 0,
      y = 1,
      alpha = 1
    )
    nkey <- length(anno.data$color) ## 大图例标签数
    q <- p + geom_rect(aes_(fill = ~clade, xmin = ~x, xmax = ~x, ymin = ~y, ymax = ~y), data = d, inherit.aes = F) +
      guides(fill = guide_legend(
        title = legend_title, title.position = "top", ## 主图；添加大图例标题内容，改变其位置
        override.aes = list(fill = alpha(d$color, d$alpha)), ## 大图例颜色
        nrow = ifelse((legend_pos == "left" | legend_pos == "right"), 25, ceiling(nkey / 3))
      )) + ## 大图例行数
      theme(legend.position = legend_pos) + ## 大图例位置
      labs(title = main_title, subtitle = ifelse(subtitle, paste0("The current LDA threshold is ", round(as.numeric(lda_thres), 2)), "")) + ## 主图标题
      main_theme + ## 添加整体主题
      legend_theme ## 添加大图例主题

    #### 小图例绘制

    # print(groups)
    temp_group <- levels(groups)
    # print(groups)
    # print(temp_group)
    # print(factor(temp_group,levels=as.character(temp_group)))
    # print(col[1:length(temp_group)])
    data <- data.frame(group = factor(temp_group, levels = as.character(temp_group)), col = col[1:length(temp_group)], x = 0, y = 1, alpha = 1)
    # print(data)
    nkey2 <- length(data$group)
    q2 <- ggplot(data) +
      geom_rect(aes_(fill = ~group, xmin = ~x, xmax = ~x, ymin = ~y, ymax = ~y), inherit.aes = F) +
      scale_fill_manual(values = col) + ## 填充颜色
      guides(fill = guide_legend(
        title = legend_title2, ## 添加小图例标题
        title.position = ifelse((legend_pos2 == "top" | legend_pos2 == "bottom"), "left", ifelse(legend_pos == legend_pos2, "left", "top")),
        ## 小图例标题位置
        override.aes = list(fill = alpha(data$col, data$alpha)), ## 小图例颜色
        nrow = ifelse((legend_pos2 == "top" | legend_pos2 == "bottom"), 1 + nkey2 %/% 6, ifelse(legend_pos == legend_pos2, 1 + nkey2 %/% 6, 5))
      )) + ## 小图例的行数
      theme(
        legend.position = ifelse(legend_pos2 == "left", "right", ifelse(legend_pos2 == "right", "left", legend_pos2)), ## 小图例相对它的图的位置
        plot.background = element_rect(I(0), linetype = 0), ## 绘图区域背景透明，无外框
        panel.background = element_rect(I(0)), ## 面板区域背景透明
        panel.grid = element_line(color = NA), ## 网格线透明
        axis.title = element_blank(), ## 坐标标题为空
        axis.text = element_blank(), ## 坐标标签为空
        axis.ticks = element_blank(), ## 坐标刻度为空
        legend.background = element_rect(I(0), linetype = 1)
      ) + ## 图例背景透明
      legend_theme2 ## 添加小图例主图
    return(list(q, q2, nkey, nkey2, node_ids, d, data))
  }
}

get_params <- function(legend_pos, legend_pos2, nkey, nkey2, node_ids, d, legend_text_size) {
  ## 处理图例插入位置 OMG                                                  #test more+more more+less less+less less+more
  if (legend_pos2 == "right" & legend_pos == "top") {
    vie <- viewport(width = 0.04, height = 0.3, x = 0.87, y = 5 / (40 + (ceiling(nkey / 3))))
  } else if (legend_pos2 == "right" & legend_pos == "bottom") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = min(0.25, nkey2 / 20), x = 0.87, y = 1 - 5 / (38 + (ceiling(nkey / 3))))
  } else if (legend_pos2 == "right" & legend_pos == "left") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.3, x = 1 - 4 / ((length(node_ids) %/% 25) * 10 + 40), y = 0.88)
  } else if (legend_pos2 == "right" & legend_pos == "right") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.3, x = 1 - (2 + nkey2 %/% 2) / (length(node_ids) %/% 25 + 25), y = 0.9)
  } else if (legend_pos2 == "left" & legend_pos == "top") {
    vie <- viewport(width = 0.04, height = 0.3, x = 0.15, y = 5 / (40 + (ceiling(nkey / 3))))
  } else if (legend_pos2 == "left" & legend_pos == "bottom") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.3, x = 0.15, y = 1 - 5 / (38 + (ceiling(nkey / 3))))
  } else if (legend_pos2 == "left" & legend_pos == "left") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.3, x = (2 + nkey2 %/% 2) / (length(node_ids) %/% 25 + 25), y = 0.9)
  } else if (legend_pos2 == "left" & legend_pos == "right") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.3, x = 4 / ((length(node_ids) %/% 25) * 10 + 30), y = 0.88)
  } else if (legend_pos2 == "top" & legend_pos == "top") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.1, x = 0.5, y = 30 / (30 + 0.6 * (ceiling(nkey / 3))) - 0.12)
  } else if (legend_pos2 == "top" & legend_pos == "bottom") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.1, x = 0.5, y = 1 - 6 / (55 + 0.5 * (ceiling(nkey / 3))))
  } else if (legend_pos2 == "bottom" & legend_pos == "top") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.1, x = 0.5, y = 6 / (55 + 0.5 * (ceiling(nkey / 3))))
  } else if (legend_pos2 == "bottom" & legend_pos == "bottom") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.1, x = 0.5, y = 1.1 - 30 / (30 + 0.6 * (ceiling(nkey / 3))))
  } else if (legend_pos2 == "top" & legend_pos == "left") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.1, x = 0.60 + (length(node_ids) %/% 25) / 25, y = 0.9)
  } else if (legend_pos2 == "top" & (legend_pos == "right")) { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.1, x = 0.40 - (length(node_ids) %/% 25) / 25, y = 0.9)
  } else if (legend_pos2 == "bottom" & legend_pos == "left") { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.05, x = 0.60 + (length(node_ids) %/% 25) / 25, y = 0.07)
  } else if (legend_pos2 == "bottom" & (legend_pos == "right")) { ## ok	ok	ok	ok
    vie <- viewport(width = 0.04, height = 0.05, x = 0.40 - (length(node_ids) %/% 25) / 25, y = 0.07)
  }

  ## 输出图片尺寸计算
  nchars <- 0
  ncol <- ceiling(nkey / 25)
  for (i in 1:ncol) {
    nchars <- nchars + max(nchar(as.character(d$clade[(1 + (i - 1) * 25):min(nkey, i * 25)]))) + 8
  }

  ## 输出图片尺寸计算
  width <- ifelse((legend_pos == "top" | legend_pos == "bottom"), 10, 12) + ifelse((legend_pos == "left" | legend_pos == "right"), (legend_text_size / 12) * nchars / 16, 0)
  height <- ifelse((legend_pos == "top" | legend_pos == "bottom"), 11, 10) + ifelse((legend_pos == "top" | legend_pos == "bottom"), (ceiling(nkey / 3)) / 4, 0)
  return(list(width, height, vie))
}

color.ls <- list(
  "Classic" = c(
    "#FF6A00", "#FFD11A", "#99A7FF", "#5FC6FF", "#ABDF67", "#56D6B6", "#80B3FF",
    "#C06CEB", "#FF6262", "#815293", "#FFCA80", "#FF9933", "#FF964A", "#FFCC00",
    "#A2AFFF", "#6CCBFF", "#ACEC58", "#49F7CC", "#A9CAFB", "#DB94FF", "#FF7F7F",
    "#AF67CA", "#FFB958", "#FF9831"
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

short.labs <- c(letters, paste(letters, "1", sep = ""), paste(letters, "2", sep = ""), paste(letters, "3", sep = ""), paste(letters, "4", sep = ""), paste(letters, "5", sep = ""), paste(letters, "6", sep = ""), paste(letters, "7", sep = ""), paste(letters, "8", sep = ""), paste(letters, "9", sep = ""), paste(LETTERS, "1", sep = ""), paste(LETTERS, "2", sep = ""), paste(LETTERS, "3", sep = ""), paste(LETTERS, "4", sep = ""), paste(LETTERS, "5", sep = ""), paste(LETTERS, "6", sep = ""), paste(LETTERS, "7", sep = ""), paste(LETTERS, "8", sep = ""), paste(LETTERS, "9", sep = "")) ## 定义显著节点的标签

#################################################################
#################################################################

main <- function(conf) {
  if (conf != "") {
    # conf="input/5.5_lefse_analysis_3.conf"
    source(conf)
  } else {
    mapdir <- indir
  }

  # map <- readChar(map_file, file.info(map_file)$size)
  # lefse_result <- readChar(lefse_result, file.info(lefse_result)$size)
  # lefse_tax <- readChar(lefse_tax, file.info(lefse_tax)$size)
  # lefse_table <- readChar(lefse_table, file.info(lefse_table)$size)

  ## 主题
  main_theme <- get_main_theme(position = legend_pos, sub_family = subtitle_font, sub_colour = subtitle_color, sub_size = subtitle_size, family = main_title_font, colour = main_title_color, size = main_title_size)

  legend_theme <- get_legend_theme(title_family = legend_title_font, title_colour = legend_title_color, title_size = legend_title_size, text_family = legend_text_font, text_colour = legend_text_color, text_size = legend_text_size, text_face = taxa_italic)

  legend_theme2 <- get_legend_theme(title_family = legend_title_font2, title_colour = legend_title_color2, title_size = legend_title_size2, text_family = legend_text_font2, text_colour = legend_text_color2, text_size = legend_text_size2)

  ## 颜色
  if (color_name %in% names(color.ls)) {
    col <- color.ls[[color_name]]
  } else if (color_name %in% names(color.continuous.ls)) {
    col <- color.continuous.ls[[color_name]]
    col <- colorRampPalette(col, space = "Lab")(length(unique(map[, 3])))
  }

  ## 分析设置还是图表调整
  ## 若用户只调整了图形参数, 且颜色不变
   if ( !analysis ){
    # 	if (conf != "") {
    #    encoded <- readChar(Rdata, file.info(Rdata)$size) # 线下环境，从文件中读取base64内容
    # }
    print("test")
    Rdata_file <- paste0(outdir, "/", Rdata_file)
    encoded <- readChar(Rdata_file, file.info(Rdata_file)$size)
    rawdata.gz <- base64decode(encoded) # base64解码
    rawdata <- memDecompress(rawdata.gz, "g") # 内存中解压
    process_result <- unserialize(rawdata) # 反序列化成数据对像

    if (process_result$color_name_bk != color_name | process_result$level_max_bk != level_max | process_result$abund_aft_bk != abund_aft | process_result$lda_bk != as.numeric(lda) | process_result$top_bk != top | is.null(process_result$nkey)) { ## 颜色发生调整
      analysis <- TRUE
    } else {
      ### 主图和大图例绘制
      print("simplified")
      gg <- get_plot_single(process_result, main_theme, legend_theme, legend_theme2, main_title, legend_pos, legend_pos2, legend_title, legend_title2, col, subtitle)
      q <- gg[[1]]
      if (length(gg) != 1) {
        q2 <- gg[[2]]
        process_result$nkey2 <- gg[[3]]
      }
    
    }
  }

  ## 若用户调整了分析设置或者颜色
  if (analysis) {
    print("whole analysis")
    ### 读取作图数据文件
    map <- paste0(mapdir, "/", map)
    lefse_result <- paste0(outdir, "/", lefse_result)
    lefse_tax <- paste0(outdir, "/", lefse_tax)
    lefse_table <- paste0(outdir, "/", lefse_table)

    map <- load_map_from_string(map)
    lefse.data <- load_data_from_string(lefse_result)
    tax.data <- as.matrix(load_data_from_string(lefse_tax, header = T))
    otu.data <- as.matrix(load_data_from_string(lefse_table, header = T))
    if (length(colnames(tax.data)) < 3) {
      a <- list()
      ## 输出空文件和空表格，并结束程序
      # CairoPDF(paste0(outdir,"\\lefse_cladogram.pdf"))
      # ggplot(data=data.frame(a))+ annotate('text',x=1.2,y=7.5,label=expression("该数据不支持此图片绘制"),size=12,family="SimSun") + theme_void()
      # dev.off()
      # CairoPNG(paste0(outdir,"\\lefse_cladogram.png"))
      # ggplot(data=data.frame(a))+ annotate('text',x=1.2,y=7.5,label=expression("该数据不支持此图片绘制"),size=12,family="SimSun") + theme_void()
      # dev.off()
      # CairoSVG(paste0(outdir,"\\lefse_cladogram.svg"))
      # ggplot(data=data.frame(a))+ annotate('text',x=1.2,y=7.5,label=expression("该数据不支持此图片绘制"),size=12,family="SimSun") + theme_void()
      # dev.off()
      p <- ggplot(data = data.frame(a)) +
        annotate("text", x = 1.2, y = 7.5, label = expression("This picture drawing is not supported for this data"), size = 12) +
        theme_void()
      pdf(paste0(outdir, "/lefse_cladogram.pdf"),
        width = 12,
        height = 10,
        bg = "white", onefile = F
      )
      plot.new()
      print(p)
      dev.off()

      # ggsave(p, file=paste0(outdir,"/lefse_cladogram.pdf"))#, width=12, height=10)
      ggsave(p, file = paste0(outdir, "/lefse_cladogram.svg"), width = 10, height = 8)
      ggsave(p, file = paste0(outdir, "/lefse_cladogram.png"), width = 12, height = 10)
      # pdf(paste0(outdir,"/lefse_cladogram.pdf"))
      # svg(paste0(outdir,"/lefse_cladogram.svg"))
      # png(paste0(outdir,"/lefse_cladogram.png"))
      write.table(data.frame(a), file = paste0(outdir, "/lefse_cladogram.bin"), quote = F) # ,sep="\t",col.names=F,row.names=F,quote=F)

      return(message("数据不支持画图"))
    }
    process_result <- process(map, lefse.data, tax.data, otu.data, level_max, lda, top, abund_aft, col)

    ### 绘图
    gg <- get_plot_full(process_result, main_title, main_theme, legend_theme, legend_theme2, short.labs, legend_title, legend_pos, legend_pos2, subtitle, col)
    q <- gg[[1]]

    ## 保存作图数据供使用
    process_result$q <- q

    if (length(gg) != 1) {
      q2 <- gg[[2]]

      ## 保存作图数据供使用
      process_result$q2 <- q2
      process_result$nkey <- gg[[3]]
      process_result$nkey2 <- gg[[4]]
      process_result$node_ids <- gg[[5]]
      process_result$d <- gg[[6]]
      process_result$data <- gg[[7]]
    }
    rawdata <- serialize(process_result, NULL) # 把数据对象序列化
    rawdata.gz <- memCompress(rawdata, "g") # 在内存中压缩数据
    encoded <- base64encode(rawdata.gz, 70, "\n") # 以base64编码压缩后的二进制数据，需要导入base64enc包
    writeLines(encoded, paste0(outdir, "/lefse_cladogram.bin")) # 线下环境：把文件写入硬盘
  }

  if (length(gg) != 1) {
    params <- get_params(legend_pos, legend_pos2, process_result$nkey, process_result$nkey2, process_result$node_ids, process_result$d, legend_text_size)
  } else {
    params <- list(10, 10)
  }

  ## 输出PDF
  pdf(paste0(outdir, "/lefse_cladogram.pdf"),
    width = params[[1]],
    height = params[[2]],
    bg = "white", onefile = F
  )
  plot.new()
  print(q)
  if (!is.null(process_result$nkey)) {
    print(q2, vp = params[[3]])
  }
  dev.off()

  ## 输出svg
  svg(paste0(outdir, "/lefse_cladogram.svg"),
    width = params[[1]],
    height = params[[2]],
    bg = "white", onefile = F
  )
  plot.new()
  print(q)
  if (!is.null(process_result$nkey)) {
    print(q2, vp = params[[3]])
  }
  dev.off()

  ## 输出PNG
  png(paste0(outdir, "/lefse_cladogram.png"),
    width = params[[1]],
    height = params[[2]],
    units = "in",
    res = 100,
    bg = "white"
  )
  plot.new()
  print(q)
  if (!is.null(process_result$nkey)) {
    print(q2, vp = params[[3]])
  }
  dev.off()

  if (analysis & conf == "") {
    return(encoded) # 线上环境：在main函数最后，把编码后的数据return
  }
}

## 开始运行
argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  main(argv[1])
}
