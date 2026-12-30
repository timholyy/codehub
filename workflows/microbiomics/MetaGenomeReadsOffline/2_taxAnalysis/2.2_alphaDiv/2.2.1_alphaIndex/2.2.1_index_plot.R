#!/usr/bin/env Rscript

set.seed(666)
## 载入R包
# suppressMessages(library(grid))
# suppressMessages(library(ggplot2))
# suppressMessages(library(ggpubr))
# suppressMessages(library(cowplot))
# suppressMessages(library(PMCMRplus))
# suppressMessages(library(ggsignif))
# suppressMessages(library(RColorBrewer))
# suppressMessages(library(reshape2))
# suppressMessages(library(vegan))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(ggpubr)))
suppressWarnings(suppressMessages(library(cowplot)))
suppressWarnings(suppressMessages(library(PMCMRplus)))
suppressWarnings(suppressMessages(library(ggsignif)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
suppressWarnings(suppressMessages(library(reshape2)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(Cairo)))

# alpha多样性指数
alpha_diversity <- function(x) {
  Observed_species <- estimateR(x)[1, ] # 计算observed_species指数
  Chao1 <- estimateR(x)[2, ] # 计算chao1指数
  ACE <- estimateR(x)[4, ]
  Shannon <- diversity(x, index = "shannon", base = exp(1)) # 计算shannon指数,以e为底数
  Simpson <- diversity(x, index = "simpson") # 注意，这里是Gini-Simpson 指数
  Goods_coverage <- 1 - rowSums(x == 1) / rowSums(x) # 计算goods_Coverage指数
  Pielou_e <- Shannon / log(Observed_species, exp(1)) # 计算Pielou_e指数

  Sample <- rownames(x)
  result <- data.frame(Sample, Chao1, Goods_coverage, Simpson, Pielou_e, Shannon, Observed_species, ACE)
}

# 载入功能
load_map <- function(map_str) {
  meta <- read.table(map_str, sep = "\t", header = T, stringsAsFactors = T, check.names = F, quote = "", comment.char = "@", colClasses = "character")
  return(meta)
}

load_data <- function(data_str, map) {
  df <- read.table(data_str, sep = "\t", header = T, stringsAsFactors = T, check.names = F, quote = "", comment.char = "@")
  rownames(df) <- df$taxonomy
  df$taxonomy <- NULL
  df <- df[, -1]
  df <- as.data.frame(rrarefy(t(df), floor((min(colSums(df))) * 0.95)))
  df <- alpha_diversity(df)
  df <- df[as.character(map[, 1]), ]
  df$Group <- factor(as.character(map[, 3]), levels = unique(map[, 3]))
  return(df)
}

## 主题样式
get_main_theme <- function(justification = c(0.5, 0.5), position = "right", margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), sub_family = "sans", sub_face = "plain", sub_colour = "black", sub_size = 14, sub_hjust = 0.5, sub_vjust = 0.5, sub_angle = 0, fill = "white", grid_color = "white", family = "sans", face = "plain", colour = "black", size = 16, hjust = 0.5, vjust = 0.5, angle = 0) {
  return(theme(
    legend.justification = justification, legend.position = position,
    plot.margin = margin,
    strip.text = element_text(
      family = sub_family, ## 子标题字体
      face = sub_face, ## 子标题加粗、倾斜等格式
      colour = sub_colour, ## 子标题颜色
      size = sub_size, ## 子标题字号
      hjust = sub_hjust, ## 其他
      vjust = sub_vjust, ## 其他
      angle = sub_angle
    ),
    panel.background = element_rect(fill = fill), ## 背景色
    panel.grid = element_line(color = grid_color), ## 图表样式网格线
    plot.title = element_text(
      family = family, ## 主标题字体
      face = face, ## 主标题加粗、倾斜等格式
      colour = colour, ## 主标题颜色
      size = size, ## 主标题字号
      hjust = hjust, ## 其他
      vjust = vjust, ## 其他
      angle = angle
    )
  ))
}

get_x_theme <- function(text_family = "sans", text_face = "plain", text_colour = "black", text_size = 12, text_hjust = 0.5, text_vjust = 0.5, text_angle = 0) {
  return(theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(
      family = text_family, ## x轴标题字体
      face = text_face, ## x轴标题加粗、倾斜等格式
      colour = text_colour, ## x轴标题颜色
      size = text_size, ## x轴标题字号
      hjust = text_hjust, ## 其他
      vjust = text_vjust, ## 其他
      angle = text_angle
    )
  )) ## 其他
}
get_y_theme <- function(text_family = "sans", text_face = "plain", text_colour = "black", text_size = 12, text_hjust = 0.5, text_vjust = 0.5, text_angle = 0) {
  return(theme(
    axis.title.y = element_blank(),
    axis.text.y = element_text(
      family = text_family, ## x轴标题字体
      face = text_face, ## x轴标题加粗、倾斜等格式
      colour = text_colour, ## x轴标题颜色
      size = text_size, ## x轴标题字号
      hjust = text_hjust, ## 其他
      vjust = text_vjust, ## 其他
      angle = text_angle
    )
  )) ## 其他
}

get_legend_theme <- function(title_family = "sans", title_face = "plain", title_colour = "black", title_size = 12, title_hjust = 0.5, title_vjust = 0.5, title_angle = 0, text_family = "sans", text_colour = "black", text_size = 10, text_hjust = 0, text_vjust = 0.5, text_angle = 0) {
  return(theme(
    legend.key.width = unit(20, "pt"), legend.key.height = unit(20, "pt"),
    legend.title = element_text(
      family = title_family, ## y轴标题字体
      face = title_face, ## y轴标题加粗、倾斜等格式
      colour = title_colour, ## y轴标题颜色
      size = title_size, ## y轴标题字号
      hjust = title_hjust, ## 其他
      vjust = title_vjust, ## 其他
      angle = title_angle
    ), ## 其他
    legend.text = element_text(
      family = text_family, ## y轴标题字体
      colour = text_colour, ## y轴标题颜色
      size = text_size, ## y轴标题字号
      hjust = text_hjust, ## 其他
      vjust = text_vjust, ## 其他
      angle = text_angle
    )
  )) ## 其他
}

## 定义函数
kw_test <- function(value, group) {
  kw <- kruskalTest(x = value, g = group)
  kw_pvalue <- kw$p.value
  return(kw_pvalue)
}

dunn_test <- function(value, group) {
  dunn <- kwAllPairsDunnTest(x = value, g = group)
  return(signif(dunn$p.value, 2))
}

## 无显著性标记，无p值
alpha_boxplot <- function(data, name, nindex, ngroup, main_theme, x_theme, y_theme, legend_theme, col) {
  n <- which(colnames(data) == name)
  p <- ggplot(data = data, aes(x = Group, y = data[, name])) +
    geom_boxplot(size = 0.6, aes(fill = Group, color = Group), alpha = 0.5, outlier.colour = "black", outlier.shape = NA) +
    ylab("") +
    geom_jitter(aes(color = Group), shape = 19, size = 1.5) +
    scale_color_manual(values = col, guide = "legend") +
    scale_y_continuous(expand = expand_scale(mult = c(0.05, 0.2))) +
    facet_wrap(~ colnames(data)[n], scales = "free", nrow = 1) +
    theme_bw() + ## 清空主题
    scale_fill_manual(values = col, guide = "legend") + ## 填充颜色
    guides(
      fill = guide_legend(title = legend_title),
      color = guide_legend(title = legend_title, nrow = min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup))
    ) + ## 图例标题内容
    labs(title = main_title) + ## 主标题内容
    main_theme + ## 添加整体主题
    x_theme + ## 添加x轴主题
    y_theme + ## 添加y轴主题
    legend_theme ## 添加图例主题
  return(p)
}


## 无显著性标记，有p值
add_signif1 <- function(p, data, name) {
  data[, name] <- as.numeric(unlist(data[, name]))
  signif <- dunn_test(data[, name], data[, "Group"])
  rownames(signif) <- 2:length(levels(data[, "Group"]))
  colnames(signif) <- 1:(length(levels(data[, "Group"])) - 1)
  tmp <- melt(signif)
  df <- tmp[which(tmp$value != "NA" & tmp$value <= 0.05), ]
  p <- p + geom_label(
    data = data.frame(x = 1, y = 1), label.size = 0, x = length(levels(data[, "Group"])) / 2 + 0.5,
    y = max(data[, name]) + 0.1 * (max(data[, name]) - min(data[, name])) * 1.5,
    label = paste0("p = ", signif(kw_test(data[, name], data[, "Group"]), 2)), size = 3.5, fontface = "plain"
  )
}

## 有显著性标记，有p值
add_signif2 <- function(p, data, name, box_width) {
  data[, name] <- as.numeric(unlist(data[, name]))
  signif <- dunn_test(data[, name], data[, "Group"])
  rownames(signif) <- 2:length(levels(data[, "Group"]))
  colnames(signif) <- 1:(length(levels(data[, "Group"])) - 1)
  tmp <- melt(signif)
  df <- tmp[which(tmp$value != "NA" & tmp$value <= 0.05), ]
  if (nrow(df) > 0) {
    df$sig <- ""
    for (j in 1:nrow(df)) {
      if (df$value[j] <= 0.05 & df$value[j] > 0.01) {
        p <- p + geom_signif(
          data = df, tip_length = 0, xmin = df$Var2[j], xmax = df$Var1[j],
          y_position = max(data[, name]) + 0.1 * (max(data[, name]) - min(data[, name])) * j, aes(annotations = "*"), inherit.aes = F, manual = T
        )
      }
      if (df$value[j] <= 0.01 & df$value[j] > 0.001) {
        p <- p + geom_signif(
          data = df, tip_length = 0, xmin = df$Var2[j], xmax = df$Var1[j],
          y_position = max(data[, name]) + 0.1 * (max(data[, name]) - min(data[, name])) * j, aes(annotations = "**"), inherit.aes = F, manual = T
        )
      }
      if (df$value[j] <= 0.001) {
        p <- p + geom_signif(
          data = df, tip_length = 0, xmin = df$Var2[j], xmax = df$Var1[j],
          y_position = max(data[, name]) + 0.1 * (max(data[, name]) - min(data[, name])) * j, aes(annotations = "***"), inherit.aes = F, manual = T
        )
      }
    }
  }
  p <- p + geom_label(
    data = data.frame(x = 1, y = 1), label.size = 0, x = length(levels(data[, "Group"])) / 2 + 0.5,
    y = max(data[, name]) + 0.1 * (max(data[, name]) - min(data[, name])) * (nrow(df) + 1.5),
    label = paste0("p = ", signif(kw_test(data[, name], data[, "Group"]), 2)), size = 3.5, fontface = "plain"
  )
}

p_select <- function(kw, dunn, name, q, q1, q2, kw_p) {
  a <- q[[name]]
  a[kw == T & (dunn == F | kw_p[[name]] > 0.05)] <- q1[[name]]
  a[kw == T & dunn == T & kw_p[[name]] < 0.05] <- q2[[name]]
  return(a)
}

get_plot <- function(df2, index, map, x_text_rotate, main_theme, x_theme, y_theme, legend_theme, col) {
  ngroup <- length(levels(df2[, "Group"]))
  index <- intersect(index, colnames(df2))
  nindex <- length(index)

  q2 <- q1 <- q <- dunn_p <- kw_p <- list()
  for (i in 1:nindex) {
    kw_p[[index[i]]] <- kw_test(df2[, index[i]], df2$Group)

    dunn_p[[index[i]]] <- dunn_test(df2[, index[i]], df2$Group)
    q[[index[i]]] <- alpha_boxplot(df2, index[i], nindex, ngroup, main_theme, x_theme, y_theme, legend_theme, col)

    q1[[index[i]]] <- add_signif1(q[[index[i]]], df2, index[i])
    q2[[index[i]]] <- add_signif2(q[[index[i]]], df2, index[i])
    data <- dunn_p[[index[i]]]
    data <- cbind(rownames(data), data)
    write.table(data, paste0(outdir, "/", index[i], "_poc-test_Pvalue.xls"), sep = "\t", row.names = F, col.names = T, quote = FALSE)
  }

  ## 绘图
  p1 <- p_select(kw, dunn, index[[1]], q, q1, q2, kw_p)
  theme_temp <- theme(legend.position = "none", plot.title = element_blank())

  if (nindex == 1) { ## 1 panel
    width <- ngroup * box_width / 2 * 1 + ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)) + 1.5
    height <- (max(length(p1$layers) - 2) / 5 + 3) * 1 + +max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 1
    p <- p1 + theme(plot.title = element_blank())
  } else if (nindex == 2) { ## 2 panel
    p2 <- p_select(kw, dunn, index[[2]], q, q1, q2, kw_p)
    width <- ngroup * box_width / 2 * 2 + ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)) + 1.5
    height <- ((max(length(p1$layers), length(p1$layers)) - 2) / 5 + 3) * 1 + max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 1
    p <- plot_grid(
      p1 + theme_temp,
      p2 + theme_temp,
      get_legend(p1),
      nrow = 1,
      rel_widths = c(ngroup * box_width / 2, ngroup * box_width / 2, ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)))
    )
  } else if (nindex == 3) { ## 3 panel
    p2 <- p_select(kw, dunn, index[[2]], q, q1, q2, kw_p)
    p3 <- p_select(kw, dunn, index[[3]], q, q1, q2, kw_p)
    width <- ngroup * box_width / 2 * 2 + 1.5
    height <- ((max(length(p1$layers), length(p2$layers), length(p3$layers)) - 2) / 5 + 3) * 2 + max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 2
    p <- plot_grid(
      p1 + theme_temp,
      p2 + theme_temp,
      p3 + theme_temp,
      get_legend(p1),
      nrow = 2,
      rel_widths = c(1, 1)
    )
  } else if (nindex == 4) { ## 4 panel
    p2 <- p_select(kw, dunn, index[[2]], q, q1, q2, kw_p)
    p3 <- p_select(kw, dunn, index[[3]], q, q1, q2, kw_p)
    p4 <- p_select(kw, dunn, index[[4]], q, q1, q2, kw_p)
    width <- ngroup * box_width / 2 * 2 + ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)) + 1.5
    height <- ((max(length(p1$layers), length(p2$layers), length(p3$layers), length(p4$layers)) - 2) / 5 + 3) * 2 + max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 2
    p <- plot_grid(
      plot_grid(
        p1 + theme_temp,
        p3 + theme_temp,
        nrow = 2,
        rel_widths = c(1)
      ),
      plot_grid(
        p2 + theme_temp,
        p4 + theme_temp,
        nrow = 2,
        rel_widths = c(1)
      ),
      get_legend(p1),
      nrow = 1,
      rel_widths = c(ngroup * box_width / 2, ngroup * box_width / 2, ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)))
    )
  } else if (nindex == 5) { ## 5 panel
    p2 <- p_select(kw, dunn, index[[2]], q, q1, q2, kw_p)
    p3 <- p_select(kw, dunn, index[[3]], q, q1, q2, kw_p)
    p4 <- p_select(kw, dunn, index[[4]], q, q1, q2, kw_p)
    p5 <- p_select(kw, dunn, index[[5]], q, q1, q2, kw_p)
    width <- ngroup * box_width / 2 * 3 + 1.5
    height <- ((max(length(p1$layers), length(p2$layers), length(p3$layers), length(p4$layers), length(p5$layers)) - 2) / 5 + 3) * 2 + max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 2
    print(height)
    p <- plot_grid(p1 + theme_temp,
      p2 + theme_temp,
      p3 + theme_temp,
      p4 + theme_temp,
      p5 + theme_temp,
      get_legend(p1),
      nrow = 2,
      rel_widths = c(1, 1, 1)
    )
  } else if (nindex == 6) { ## 6 panel
    p2 <- p_select(kw, dunn, index[[2]], q, q1, q2, kw_p)
    p3 <- p_select(kw, dunn, index[[3]], q, q1, q2, kw_p)
    p4 <- p_select(kw, dunn, index[[4]], q, q1, q2, kw_p)
    p5 <- p_select(kw, dunn, index[[5]], q, q1, q2, kw_p)
    p6 <- p_select(kw, dunn, index[[6]], q, q1, q2, kw_p)
    width <- ngroup * box_width / 2 * 3 + ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)) + 1.5
    height <- ((max(length(p1$layers), length(p2$layers), length(p3$layers), length(p4$layers), length(p5$layers), length(p6$layers)) - 2) / 5 + 3) * 2 + max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 2
    p <- plot_grid(
      plot_grid(
        p1 + theme_temp,
        p4 + theme_temp,
        nrow = 2,
        rel_widths = c(1)
      ),
      plot_grid(
        p2 + theme_temp,
        p5 + theme_temp,
        nrow = 2,
        rel_widths = c(1)
      ),
      plot_grid(
        p3 + theme_temp,
        p6 + theme_temp,
        nrow = 2,
        rel_widths = c(1)
      ),
      get_legend(p1),
      nrow = 1,
      rel_widths = c(ngroup * box_width / 2, ngroup * box_width / 2, ngroup * box_width / 2, ceiling(ngroup / min(ifelse((nindex %in% c(4, 6)), 20, 8), ngroup)))
    )
  } else if (nindex == 7) { ## 6 panel
    p2 <- p_select(kw, dunn, index[[2]], q, q1, q2, kw_p)
    p3 <- p_select(kw, dunn, index[[3]], q, q1, q2, kw_p)
    p4 <- p_select(kw, dunn, index[[4]], q, q1, q2, kw_p)
    p5 <- p_select(kw, dunn, index[[5]], q, q1, q2, kw_p)
    p6 <- p_select(kw, dunn, index[[6]], q, q1, q2, kw_p)
    p7 <- p_select(kw, dunn, index[[7]], q, q1, q2, kw_p)
    width <- ngroup * box_width / 2 * 4 + 1.5
    height <- ((max(length(p1$layers), length(p2$layers), length(p3$layers), length(p4$layers), length(p5$layers), length(p6$layers), length(p7$layers)) - 2) / 5 + 3) * 2 + max(nchar(as.character(map[, 3])) - 1) / 7 / 90 * x_text_rotate * 2
    p <- plot_grid(p1 + theme_temp,
      p2 + theme_temp,
      p3 + theme_temp,
      p4 + theme_temp,
      p5 + theme_temp,
      p6 + theme_temp,
      p7 + theme_temp,
      get_legend(p1),
      nrow = 2,
      rel_widths = c(1, 1, 1)
    )
  }
  title <- plot_grid(get_title(p1))
  return(list(p, width, height, title))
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
    "#8591FF", "#D6748B", "#7DBAEB"
  ),
  "Spring" = c(
    "#0F8299", "#12B3B3", "#6CD99F", "#ACE673", "#FFDB4D", "#4C993D", "#91B362",
    "#40886A", "#84C2B7", "#278C78", "#35CF80", "#99B3CC", "#3EA4B8", "#57C8C8",
    "#82DBAC", "#B9EA8A", "#FDDA54", "#71B963", "#B8D78E", "#63B794", "#98E2D5",
    "#4EAC99", "#78DCA9", "#96B8D9"
  ),
  "Science" = c(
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
    "#DCE5B6"
  )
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

###################################################
###################################################

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  map <- paste(mapdir, map, sep = "/")
  input <- paste(indir, table, sep = "/")
  map <- load_map(map)
  df <- load_data(input, map)
  write.table(df, paste0(outdir, "/index.xls"), sep = "\t", row.names = F, col.names = T, quote = FALSE)

  ## 主题
  main_theme <- get_main_theme(grid_color = ifelse(add_grid == "TRUE", "grey", "white"), sub_family = subtitle_font, sub_colour = subtitle_color, sub_size = subtitle_size, family = main_title_font, colour = main_title_color, size = main_title_size)

  y_theme <- get_y_theme(text_family = y_text_font, text_colour = y_text_color, text_size = y_text_size, text_angle = y_text_rotate)

  x_theme <- get_x_theme(text_family = x_text_font, text_colour = x_text_color, text_size = x_text_size, text_hjust = ifelse(x_text_rotate == 0, 0.5, 1), text_vjust = ifelse((x_text_rotate == 0 | x_text_rotate == 90), 0.5, 1), text_angle = x_text_rotate)

  legend_theme <- get_legend_theme(title_family = legend_title_font, title_colour = legend_title_color, title_size = legend_title_size, text_family = legend_text_font, text_colour = legend_text_color, text_size = legend_text_size)

  ## 颜色样式选择
  if (color_name %in% names(color.ls)) {
    col <- color.ls[[color_name]]
  } else if (color_name %in% names(color.continuous.ls)) {
    col <- color.continuous.ls[[color_name]]
    col <- colorRampPalette(col, space = "Lab")(length(unique(map[, 3])))
  }
  group_samples <- aggregate(map[,3], by = list(type = map[,3]), length)
  if (any(group_samples$x < 3) | as.numeric(length(unique(map[, 3]))) < 2) { ### 有分组小于3个样本
    gg <- get_plot(df2 = df, index, map, x_text_rotate, main_theme, x_theme, y_theme, legend_theme, col)
    p <- ggplot(data = data.frame(x = 1, y = 1)) +
      geom_text(x = 0.5, y = 0.75, size = 12, label = c("只有当分组样本数都大于等于3且多于1组时，")) +
      geom_text(x = 0.5, y = 0.65, size = 12, label = c("才能作图和作差异分析。")) +
      geom_text(x = 0.5, y = 0.4, size = 12, label = c("因此只提供Alpha多样性指数表格供下载。")) +
      theme_bw()

    svg(paste0(outdir, "/alpha_boxplot.svg"),
      width = 10,
      height = 7,
      bg = "white", onefile = F
    )
    print(p)
    dev.off()

    png(paste0(outdir, "/alpha_boxplot.png"),
      width = 10,
      height = 7,
      units = "in",
      res = 300,
      bg = "white"
    )
    print(p)
    dev.off()

    CairoPDF(paste0(outdir, "/alpha_boxplot.pdf"),
      width = 10,
      height = 7,
      bg = "white", onefile = TRUE
    )
    print(p)
    dev.off()
  } else {
    gg <- get_plot(df2 = df, index, map, x_text_rotate, main_theme, x_theme, y_theme, legend_theme, col)
    p <- gg[[1]]
    title <- gg[[4]]
    vpmain <- viewport(layout = grid.layout(100, 1), name = "main")
    vp1 <- viewport(layout.pos.col = 1, layout.pos.row = 2:9)
    vp2 <- viewport(layout.pos.col = 1, layout.pos.row = 10:99)
    ## 输出PDF
    pdf(paste0(outdir, "/alpha_boxplot.pdf"),
      width = gg[[2]],
      height = gg[[3]],
      bg = "white", onefile = F
    )
    grid.newpage()
    pushViewport(vpmain)
    print(title, vp = vp1)
    print(p, vp = vp2)
    dev.off()

    ## 输出svg
    svg(paste0(outdir, "/alpha_boxplot.svg"),
      width = gg[[2]],
      height = gg[[3]],
      bg = "white", onefile = F
    )
    grid.newpage()
    pushViewport(vpmain)
    print(title, vp = vp1)
    print(p, vp = vp2)
    dev.off()

    ## 输出PNG
    png(paste0(outdir, "/alpha_boxplot.png"),
      width = gg[[2]],
      height = gg[[3]],
      units = "in",
      res = 100,
      bg = "white"
    )
    grid.newpage()
    pushViewport(vpmain)
    print(title, vp = vp1)
    print(p, vp = vp2)
    dev.off()
  }
}
## 开始运行
argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  main(argv[1])
}
