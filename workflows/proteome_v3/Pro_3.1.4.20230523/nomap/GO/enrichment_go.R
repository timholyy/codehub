library(ggplot2)
suppressMessages(library(dplyr))

data <- read.table("Enrichment.txt", sep = "\t", header = TRUE, fill = TRUE,
                   quote = "", comment.char = "#", stringsAsFactors = F)
get_enrich_pic <- function(Enrich, tu){
  if(max(Enrich$Test)<50){
    p <- ggplot(data = Enrich,aes(x = richFactor,y = Term)) +
      geom_point(aes(size=Test,color=-1*log10(p.value))) +
      scale_colour_gradient(low="green",high="red") + 
      labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="GO Terms(Top 20)") +
      theme_bw() +
      facet_grid(cols = vars(type), scales = "free", space = "free")
    p <- p + scale_size_area(
      limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
      breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,5),#protein number 图例个数设置
      labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,5)
    )
  }else if (max(Enrich$Test)<200){
    p <- ggplot(data = Enrich,aes(x = richFactor,y = Term)) +
      geom_point(aes(size=Test,color=-1*log10(p.value))) +
      scale_colour_gradient(low="green",high="red") + 
      labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="GO Terms(Top 20)") +
      theme_bw() +
      facet_grid(cols = vars(type), scales = "free", space = "free")
    p <- p + scale_size_area(
      limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
      breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,20),#protein number 图例个数设置
      labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,20)
    )
  }else if (max(Enrich$Test)<800){
    p <- ggplot(data = Enrich,aes(x = richFactor,y = Term)) +
      geom_point(aes(size=Test,color=-1*log10(p.value))) +
      scale_colour_gradient(low="green",high="red") + 
      labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="GO Terms(Top 20)") +
      theme_bw() +
      facet_grid(cols = vars(type), scales = "free", space = "free")
    p <- p + scale_size_area(
      limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
      breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,50),#protein number 图例个数设置
      labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,50)
    )
  }else{
    p <- ggplot(data = Enrich,aes(x = richFactor,y = Term)) +
      geom_point(aes(size=Test,color=-1*log10(p.value))) +
      scale_colour_gradient(low="green",high="red") + 
      labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="GO Terms(Top 20)") +
      theme_bw() +
      facet_grid(cols = vars(type), scales = "free", space = "free")
    p <- p + scale_size_area(
      limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
      breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,200),#protein number 图例个数设置
      labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,200)
    )
  }

  num <- max(nchar(as.character(Enrich$Term)))
  print(num)
  if(num <= 60){
    append.width.png <- 0
    append.width.pdf <- 0
  }else if(num <= 100){
    append.width.png <- 5
    append.width.pdf <- 3
  }else{
    append.width.png <- 10
    append.width.pdf <- 5
  }
  png(filename = paste0(tu,"_Enrichment.png"),width = 22+append.width.png,height = 20,units = "cm",res = 600)
  print(p)
  dev.off()
  pdf(file = paste0(tu,"_Enrichment.pdf"),width = 9+append.width.pdf,height = 10)
  print(p)
  dev.off()
}
go_category <- c("P","F","C")
for (onecategory in go_category) {
  Enrich <- subset(data, data$Category == onecategory & data$Over_Under == "over",select = names(data))
  Enrich <- Enrich[order(Enrich$p.value),]
  Enrich <- head(Enrich,20)
  Enrich <- Enrich[order(Enrich$richFactor),]
  if(nrow(Enrich) == 0){
    next()
  }
  #Term <- unlist(lapply(as.character(Enrich$Term), function(x){
  #if (nchar(as.character(x)) > 50){
  #    paste0(substr(x, 1, 50), "...")
  #  }else{
  #    x
  #  }
  #}))
  #Enrich$Term <- Term
  Enrich$Term <- factor(Enrich$Term, levels=(unique(Enrich$Term)))
  f <- ifelse(onecategory == "P","B",ifelse(onecategory == "F","M","C"))
  tu <- paste0(f,onecategory)
  Enrich$type <- rep(ifelse(tu == "BP","Biological Process",ifelse(tu == "MF","Molecular Function","Cellular Component")),nrow(Enrich))
  get_enrich_pic(Enrich,tu)
}

data <- filter(data, p.value < 0.05 & Over_Under == "over") %>% arrange(p.value)
maxrol <- as.numeric(nrow(data))

maxrol_bp <- filter(data, Category == "P") %>% nrow %>% as.numeric()
maxrol_mf <- filter(data, Category == "F") %>% nrow %>% as.numeric()
maxrol_cc <- filter(data, Category == "C") %>% nrow %>% as.numeric()
len <- c(P = maxrol_bp, F = maxrol_mf, C = maxrol_cc)

if (maxrol > 20){
  len <- len[order(len, decreasing = T)]
  
  if (min(len) >= 6){
    Enrich <- base::rbind(head(filter(data, Category == names(len)[3]), 6),
                          head(filter(data, Category == names(len)[2]), 6),
                          head(filter(data, Category == names(len)[1]), 8))
    
  }else{
    if (median(len) >= 6){
      Enrich <- base::rbind(filter(data, Category == names(len)[3]),
                            head(filter(data, Category == names(len)[2]), 6),
                            head(filter(data, Category == names(len)[1]), 20-6-min(len)))
    }else{
      Enrich <- base::rbind(filter(data, Category == names(len)[3]),
                            filter(data, Category == names(len)[2]),
                            head(filter(data, Category == names(len)[1]), 20-median(len)-min(len)))
    }
  }
}else{
  Enrich <- head(data,20)
}

Term <- unlist(lapply(as.character(Enrich$Term), function(x){
  if (nchar(as.character(x)) > 60){
    tmp <- strsplit(x, split = " ")
    paste0(paste(tmp[[1]][1:ceiling(length(tmp[[1]])/2)], collapse = " "), "...")
  }else{
    x
  }
}))

Enrich$Term <- Term

Enrich <- arrange(Enrich, desc(Category))
Enrich$Category <- factor(Enrich$Category, labels = c("BP", "MF", "CC"), levels = c("P", "F", "C"))
Enrich$Term <- factor(Enrich$Term, levels = unique(Enrich$Term))

maxrol_enrich <- as.numeric(nrow(Enrich))
Enrich$richFactor <- round(Enrich$richFactor, digits = 2)
if(nrow(Enrich) == 0){
  stop()
}


if (maxrol >= 20) {
  p <- ggplot(Enrich, aes(x= Term, y = Test, fill = p.value)) +
    geom_bar(stat = "identity", width = 0.6) +
    scale_fill_gradient(low = "red", high = "gold2") +
    labs(fill = "p.value", y = "Protein Number", x = "Enriched GO Terms (Top 20)") +
    ylim(0, max(Enrich$Test)*1.1) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          axis.text.x = element_text(size = 10, face = "italic", vjust = 1,hjust = 1,angle = 75),
          axis.title.x=element_text(size = 14,margin = margin(c(15,0,0,0))),
          axis.title.y=element_text(size = 14, margin = margin(c(0,20,0,0))),
          plot.margin = unit(c(2.5,1,1.5,1.5),"lines"),
          legend.margin = margin(c(0,0,0,15)),
          legend.key.height = unit(0.5,"cm"),
          legend.key.width = unit(0.5,"cm"),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 11))+
    geom_text(aes(label = richFactor, vjust = -0.45, hjust = 0.5),size = 2.5) +
    facet_grid(.~ Category, scales = "free", space = "free")
}else{
  p <- ggplot(Enrich, aes(x= Term, y = Test, fill = p.value)) +
    geom_bar(stat = "identity", width = 0.02*maxrol+0.1) +
    scale_fill_gradient(low = "red", high = "gold2") +
    labs(fill = "p.value", y = "Protein Number", x = "Enriched GO Terms") +
    ylim(0, max(Enrich$Test)*1.1) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          axis.text.x = element_text(size = -0.13*maxrol+12.6, face = "italic", vjust = 1,hjust = 1,angle = 75),
          axis.title.x=element_text(size = -0.25*maxrol+16,margin = margin(c(10,0,0,0))),
          axis.title.y=element_text(size = -0.25*maxrol+16,margin = margin(c(0,15,0,0))),
          plot.margin = unit(c(2,1,1.5,1.5),"lines"),
          legend.margin = margin(c(0,0,0,15)),
          legend.key.height = unit(0.5,"cm"),
          legend.key.width = unit(0.45,"cm"),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 11))+
    geom_text(aes(label = richFactor, vjust = -0.45, hjust = 0.5),size = 2.5) +
    facet_grid(.~ Category, scales = "free", space = "free")
}

num <- max(nchar(as.character(Enrich$Term)))
if(num <= 60){
  append.height.png <- 0
  append.height.pdf <- 0
}else if(num <= 100){
  append.height.png <- 5
  append.height.pdf <- 3
}else{
  append.height.png <- 10
  append.height.pdf <- 5
}

ggsave(filename = "GO_Enrichment.png", p, device = "png", width = 22, height = 19 + append.height.png, units = "cm", dpi = 600)
ggsave(filename = "GO_Enrichment.pdf", p, device = "pdf", width = 10, height = 8 + append.height.pdf)
