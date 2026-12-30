#!/usr/bin/env Rscript

set.seed(666)

#suppressPackageStartupMessages(library(grid))
#suppressPackageStartupMessages(library(vegan))
#suppressPackageStartupMessages(library(ape))
#suppressPackageStartupMessages(library(ggplot2))
#suppressPackageStartupMessages(library(ggstance))
#suppressPackageStartupMessages(library(ggtree))
#suppressPackageStartupMessages(library(reshape2))
#suppressPackageStartupMessages(library(gtable))
#suppressPackageStartupMessages(library(dplyr))
#suppressPackageStartupMessages(library(tidyfst))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(ape)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(ggstance)))
suppressWarnings(suppressMessages(library(ggtree)))
suppressWarnings(suppressMessages(library(reshape2)))
suppressWarnings(suppressMessages(library(gtable)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(tidyfst)))

## 用于测试
# source("input/4.3_hclust_default.conf")

load_map_from_string <- function(map_str) {
  meta <- read.table(text = map_str, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", comment.char = "@", colClasses = 'character')
  return(meta)
}

load_otu_from_string <- function(otu_str) {
  otu <- fread(text = otu_str, header = T, row.names = 1, sep = "\t", stringsAsFactors = F, check.names = F)
  return(otu)
}



## 主题样式
get_main_theme <- function(justification = c(0.5, 0.5), position = "right", margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), sub_family = "sans", sub_face = "plain", sub_colour = "black", sub_size = 20, sub_hjust = 0.5, sub_vjust = 1, sub_angle = 0, fill = "white", grid_color = "white", family = "sans", face = "plain", colour = "black", size = 16, hjust = 0.5, vjust = 1, angle = 0) {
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

### 图例 分组or物种 分类等级线
get_x_theme <- function(family = "sans", face = "plain", colour = "black", size = 12, hjust = 0.5, vjust = 0.5) {
  return(theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(
      family = family, ## x轴标题字体
      face = face, ## x轴标题加粗、倾斜等格式
      colour = colour, ## x轴标题颜色
      size = size, ## x轴标题字号
      hjust = hjust, ## 其他
      vjust = vjust
    )
  )) ## 其他
}
get_y_theme <- function(family = "sans", face = "plain", colour = "black", size = 12, hjust = 0.5, vjust = 0.5) {
  return(theme(
    axis.title.y = element_blank(),
    axis.text.y = element_text(
      family = family, ## x轴标题字体
      face = face, ## x轴标题加粗、倾斜等格式
      colour = colour, ## x轴标题颜色
      size = size, ## x轴标题字号
      hjust = hjust, ## 其他
      vjust = vjust
    )
  )) ## 其他
}

get_guides <- function(title = "", nrow, title_family = "sans", title_face = "plain", title_colour = "black", title_size = 14, title_hjust = 0, title_vjust = 0.5, title_angle = 0, text_family = "sans", text_face = "plain", text_colour = "black", text_size = 14, text_hjust = 0, text_vjust = 0.5, text_angle = 0) {
  return(guide_legend(
    title = title,
    nrow = nrow,
    title.theme = element_text(
      family = title_family, ## 图例标题字体
      face = title_face, ## 图例标题加粗、倾斜等格式
      colour = title_colour, ## 图例标题颜色
      size = title_size, ## 图例标题字号
      hjust = title_hjust, ## 其他
      vjust = title_vjust, ## 其他
      angle = title_angle
    ),
    label.theme = element_text(
      family = text_family, ## 图例标题字体
      face = text_face, ## 图例标题加粗、倾斜等格式
      colour = text_colour, ## 图例标题颜色
      size = text_size, ## 图例标题字号
      hjust = text_hjust, ## 其他
      vjust = text_vjust, ## 其他
      angle = text_angle
    )
  ))
}


process <- function(map, df, top, df3) {
  rownames(map) <- map[, 1]
  df2 <- df[as.character(map[, 1]), as.character(map[, 1])]
  rownames(df2) <- map[rownames(df2), 2]
  colnames(df2) <- map[colnames(df2), 2]
  Group <- as.character(unique(map[, 3]))
  map[, 3] <- factor(map[, 3], levels = Group)
  nchars <- max(nchar(as.character(map[, 2])))


  dist <- as.dist(df2)
  hclust <- hclust(dist, method = method1)
  tre <- as.phylo(hclust)

  Group <- as.character(unique(map[, 3]))


  df3 <- df3[, as.character(map[, 1])]
  colnames(df3) <- map[colnames(df3), 2]
  filter <- setdiff(1:nrow(df3), grep("[Uu]nclassified|[Oo]ther|[Uu]nidentified|[Uu]ncultured|[Ii]ncertae|[Mm]etagenome", rownames(df3))) ## 去除这些物种
  df4 <- df3[filter, , drop = F]
  df4$sum <- apply(df4, 1, sum)
  df4 <- df4[order(df4$sum, decreasing = T), ]
  df4$sum <- NULL

  level <- length(strsplit(rownames(df4)[1], split = ";")[[1]])
  rowname1 <- matrix(unlist(strsplit(rownames(df4), split = ";")), ncol = level, byrow = T)[, level]
  rowname <- gsub(".__", "", rowname1)
  df4 <- df4[match(unique(rowname), rowname), , drop = F] ## 去除重名物种
  rowname <- rowname[match(unique(rowname), rowname)]
  rownames(df4) <- rowname

  if (nrow(df4) > top) {
    df4 <- df4[1:top, , drop = F]
  }
  if (nrow(df4) < top) {
    top <- nrow(df4)
  }

  df5 <- data.frame(t(df4))
  df5$label <- colnames(df4)
  df6 <- melt(df5, id = "label")

  tax_nrow <- ifelse(nrow(map) >= 10, min(top, 10 + ceiling(0.15 * nrow(map))), min(top, 10))
  group_nrow <- ifelse(nrow(map) >= 10, min(length(Group), 4 + ceiling((nrow(map) + 30 - 4 * tax_nrow) / 10)), min(4, length(Group)))
  return(list("df6" = df6, "colnames_df5" = colnames(df5), "Group" = Group, "nchars" = nchars, "tre" = tre, "tax_nrow" = tax_nrow, "group_nrow" = group_nrow, "top" = top))
}

get_plot_tre <- function(process_result, y_text_color, y_text_size, y_text_font, map, col_g, guide2) {
  Group <- process_result$Group
  top <- process_result$top
  p <- ggtree(process_result$tre, branch.length = "branch.length") +
    geom_tiplab(geom = "text", color = y_text_color, size = y_text_size / 12 * 4, family = y_text_font) + theme(legend.position = "none") + theme_tree2()

  grp <- list()
  for (i in 1:length(Group)) {
    grp[[Group[i]]] <- as.character(map[which(map[, 3] == Group[i]), 2])
  }

  p2 <- groupOTU(p, grp, "Group")
  p2$data$Group[which(p2$data$Group == 0)] <- Group[1]
  p2$data$Group <- factor(as.character(p2$data$Group), levels = Group)



  p3 <- p2 + aes(color = Group) +
    scale_color_manual(values = c(col_g[1:length(Group)])) +
    scale_x_continuous(expand = expand_scale(mult = c(0, 0))) +
    guides(colour = guide2) +
    xlim_expand(c(-0.01 * p2$data$x, p2$data$x * (1.02 + process_result$nchars / 15)), "Tree") ## 避免样本名看不见
  return(p3)
}



get_plot_bar <- function(bar, p3, process_result, col_t, guide1, subtitle_bk, x_theme, y_theme, subtitle1, subtitle2, main_title, main_theme, legend_text_size, legend_text_size2, scales) {
  Group <- process_result$Group
  group_nrow <- process_result$group_nrow
  tax_nrow <- process_result$tax_nrow
  top <- process_result$top
  if (bar == "1") {
    p4 <- facet_plot(p3,
      panel = "Bar", data = process_result$df6, geom = geom_barh,
      mapping = aes(x = value, fill = as.factor(variable)),
      color = "black", width = 0.8, stat = "identity"
    ) +
      scale_fill_manual(values = c(col_t[1:top])) +
      guides(fill = guide1) +
      theme(legend.position = "right", strip.background = element_rect(fill = subtitle_bk, color = ifelse(subtitle_bk == "white", "white", "black"))) + x_theme

    if (subtitle1 != "none" && subtitle2 != "none") {
      lbs <- c(Tree = subtitle1, Bar = subtitle2)
      p5 <- facet_labeller(p4, lbs) + 
              theme(strip.text.x = element_text(size=subtitle_size,colour=subtitle_color,family=subtitle_font))
    } else {
      p5 <- p4 + theme(strip.text.x = element_blank())
    }

    p6 <- facet_widths(p5, widths = c(0.45, 0.55)) +
      labs(title = main_title) +
      main_theme

    ## 输出尺寸
    nchars2 <- 0
    for (i in 1:ceiling(top / tax_nrow)) {
      nchars2 <- nchars2 + max(nchar(process_result$colnames_df5[(1 + (i - 1) * tax_nrow):min(top, i * tax_nrow)])) + 4
    }
    nchars3 <- 0
    for (i in 1:ceiling(length(Group) / group_nrow)) {
      nchars3 <- nchars3 + max(nchar(as.character(Group)[(1 + (i - 1) * group_nrow):min(length(Group), i * group_nrow)])) + 5
    }

    width <- 6 + 2 + max((legend_text_size / 12) * (nchars2 / 20), (legend_text_size2 / 12) * (nchars3 / 20))
    height <- 5 + scales
  } else {
    nchars3 <- 0
    for (i in 1:ceiling(length(Group) / group_nrow)) {
      nchars3 <- nchars3 + max(nchar(as.character(Group)[(1 + (i - 1) * group_nrow):min(length(Group), i * group_nrow)])) + 5
    }
    p6 <- p3 + labs(title = main_title) + main_theme + y_theme + x_theme
    ## 输出尺寸
    width <- 3 + 2 + (legend_text_size2 / 12) * (nchars3 / 20)
    height <- 5 + scales
  }
  return(list(p6, width, height))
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

#######################################################
#######################################################

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}
main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  map <- read.table(path_join(mapdir, map), sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "")
  input <- paste(database, "_", level, "_",abundance,".tsv", sep = "")
  output=paste0(database,"_",level,"_",abundance,"_",method)
  #df <- read.table(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, quote = "", row.names = 1)
  #df <- df[, which(colnames(df) %in% map[, 1])]
  df <- fread(path_join(indir, input), check.names = F, sep = "\t",stringsAsFactors = F)
  df <- select(df,map[,1])
  if (nrow(df) < 2) {
    a <- list()
    p <- ggplot(data = data.frame(a)) +
        annotate("text", x = 1.2, y = 7.5, label = expression("This picture drawing is not supported for this data"), size = 12) +
        theme_void()
    ## 输出pdf
    pdf(paste0(outdir, "/",output,"_hclust_tre.pdf"),
        width = 12,
        height = 10,
        bg = "white", onefile = F)
    plot.new()
    print(p)
    dev.off()
    
    ggsave(p, file = paste0(outdir, "/",output,"_hclust_tre.svg"), width = 10, height = 8)
    ggsave(p, file = paste0(outdir, "/",output,"_hclust_tre.png"), width = 12, height = 10)
    a = list(messages = "数据小于2行，不支持该分析")
    write.table(a, paste0(outdir, "/",output,"_hclust.tre"), col.names = FALSE, row.name = FALSE)
  } else {
    if (database %in% c("KEGG", "MetaCyc") && level %in% c("L1", "L2", "L3" , "Pathway")) {
      otudf <- t(df)
    } else {
      otudf <- (rrarefy(t(df), floor((min(colSums(df))) * 0.95)))
    }
    if (method == "bray_curtis") {
      df <- vegdist(otudf, method = "bray") %>% as.matrix()
    } else {
      df <- vegdist(otudf, method = "jaccard") %>% as.matrix()
    }
    input1 <- paste(database, "_", level, "_", abundance, ".tsv", sep = "")
    level <- fread(path_join(indir, input1), check.names = F, sep = "\t",stringsAsFactors = F,data.table = F)
    #level <- read.table(path_join(indir, input1), check.names = F, sep = "\t", header = T, stringsAsFactors = F, quote = "", row.names = 1)
    row.names(level) <- level[,1]
    level <- level[, which(colnames(level) %in% map[, 1])]

    ## 主题
    main_theme <- get_main_theme(sub_family = subtitle_font, sub_colour = subtitle_color, sub_size = subtitle_size, family = main_title_font, colour = main_title_color, size = main_title_size)

    x_theme <- get_x_theme(family = x_text_font, colour = x_text_color, size = x_text_size)
    y_theme <- get_y_theme(family = y_text_font, colour = y_text_color, size = y_text_size)

    ## 颜色
    if (color_name2 %in% names(color.ls)) {
      col_g <- color.ls[[color_name2]]
    } else if (color_name2 %in% names(color.continuous.ls)) {
      col_g <- color.continuous.ls[[color_name2]]
      col_g <- colorRampPalette(col_g, space = "Lab")(length(unique(map[, 3])))
    }
    col_t <- color.ls[[color_name1]]

    ## 数据处理
    process_result <- process(map, df, top, level)
    scales <- nrow(map) / 15
    write.tree(process_result$tre, paste0(outdir, "/",output,"_hclust.tre"))

    ## 图例
    guide1 <- get_guides(title = legend_title, nrow = as.numeric(process_result$tax_nrow), title_family = legend_title_font, title_colour = legend_title_color, title_size = legend_title_size, text_family = legend_text_font, text_face = taxa_italic, text_colour = legend_text_color, text_size = legend_text_size)

    guide2 <- get_guides(title = legend_title2, nrow = as.numeric(process_result$group_nrow), title_family = legend_title_font2, title_colour = legend_title_color2, title_size = legend_title_size2, text_family = legend_text_font2, text_colour = legend_text_color2, text_size = legend_text_size2)

    ## 绘图
    p3 <- get_plot_tre(process_result, y_text_color, y_text_size, y_text_font, map, col_g, guide2)

    gg <- get_plot_bar(bar, p3, process_result, col_t, guide1, subtitle_bk, x_theme, x_theme, subtitle1, subtitle2, main_title, main_theme, legend_text_size, legend_text_size2, scales)

    p6 <- gg[[1]]
    ## 输出PDF
    pdf(paste0(outdir, "/",output,"_hclust_tre.pdf"),
      width = gg[[2]],
      height = gg[[3]],
      bg = "white", onefile = F
    )
    print(p6)
    dev.off()

    ## 输出svg
    svg(paste0(outdir, "/",output,"_hclust_tre.svg"),
      width = gg[[2]],
      height = gg[[3]],
      bg = "white", onefile = F
    )
    print(p6)
    dev.off()

    ## 输出PNG
    png(paste0(outdir, "/",output,"_hclust_tre.png"),
      width = gg[[2]],
      height = gg[[3]],
      units = "in",
      res = 900,
      bg = "white"
    )
    print(p6)
    dev.off()
  }
}
## 开始运行
argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  main(argv[1])
}
