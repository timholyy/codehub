suppressMessages(library(openxlsx))
suppressMessages(library(dplyr))
library(ggplot2)
library(httr)
library(readr)
suppressMessages(library(rvest))
library(downloader)
library(magrittr)
library(RJSONIO)
suppressMessages(library(RCurl))
library(stringr)
args <- commandArgs(T)
path <- as.character(args[1])
species <- as.character(args[2])
n <- as.numeric(args[3])
type <- as.character(args[4])
setwd(path)
pathway <- read.table(paste0(species,".pathway"),header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',check.names=F,stringsAsFactors = FALSE)
all_ko <- read.table("all.ko",header=F,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',check.names=F,stringsAsFactors = FALSE)
names(all_ko) <- c("Protein_ID", "Kegg_id")
allko <- all_ko
allko[allko == ""] <- NA
allko <- allko[complete.cases(allko),]
names(allko) <- c("proid", "keggid")

kegg.type <- read.table('/database/proteome/Pro_3.1.3.20210207/KEGG/kegg_result.txt',header = TRUE, sep = '\t',quote = "",colClasses = "character",as.is = c(1,2,3,4))
kegg.type$map <- paste0(species, kegg.type$map)
rownames(kegg.type) <- kegg.type$map

if(type != "n"){
  if(type == "r")
    remove.pathways <- kegg.type[which(kegg.type$level1 == "Human Diseases"),4]
  if(type == "m")
    remove.pathways <- kegg.type[which(kegg.type$level1 == "Human Diseases"|kegg.type$level1 == "Drug Development"),4]
  if(type == "o")
    remove.pathways <- kegg.type[which(kegg.type$level1 == "Organismal Systems"|kegg.type$level1 == "Human Diseases"|kegg.type$level1 == "Drug Development"),4]
}

alllist <- read.table("all_list.txt",header = FALSE,sep = '\t',fill = TRUE,quote = "",
                      stringsAsFactors = FALSE,check.names = TRUE)
print("kegg_batch_start")

#输出query.ko的函数
queryko <- function(x,al){
  query <- semi_join(al,x,by=c("Protein_ID" = "V1"))
  return(query)
}

#输出all(query)2map的函数 参数为all(query).ko和xxx.pathway
aq2map <- function(aqko,pathway){
  rname <- c("Protein_ID","KEGG_id/KO","Name","Definition","Map_ID","Map_Name","URL")
  result <- pathway[1,]
  result <- within(result,{
    a<-""
    b<-""
  })
  for(i in 1:nrow(aqko)){
    if(aqko[i,2] == ""){
      aline <- c(aqko[i,1],aqko[i,2],"","","","","")
    }else{
      ko2map <- merge(filter(pathway, pathway$Kegg_id == aqko[i,2]),aqko[i,],by = "Kegg_id", all.x = T)
      ko2map <- data.frame(ko2map[,6],ko2map[,1:5],stringsAsFactors=FALSE,check.names=F)
      if(nrow(ko2map)==0){
        aline <- c(aqko[i,1],aqko[i,2],"","","","","")
      }else{
        mapurl <- c()
        if(type != "n"){
          for(j in 1:nrow(ko2map)){
            if(ko2map[j,5] %in% remove.pathways){
              ko2map[j, 5:6] <- ""
              mapurl <- c(mapurl,"")
            }else{
              mapurl <- c(mapurl,paste0("http://www.kegg.jp/kegg-bin/show_pathway?",ko2map[j,5],"+",aqko[i,2]))
            }
          }
        }else{
          for(j in 1:nrow(ko2map)){
            mapurl <- c(mapurl,paste0("http://www.kegg.jp/kegg-bin/show_pathway?",ko2map[j,5],"+",aqko[i,2]))
          }
        }
        aline <- data.frame(ko2map,mapurl,stringsAsFactors=FALSE,check.names=F)
        names(aline) <- names(result)
      }
    }
    result <- rbind(result,aline)
  }
  result <- result[-1,]
  names(result) <- rname
  return(result)
}

#输出map2all(query)的函数 参数是all(query)2map
map2aq <- function(x){
  pathway <- as.factor(x[which(x[,5]!=""),5])
  if(length(levels(pathway))!=0){
    rname <- c("Map_ID","Map_Name","Seqs","Seqs_Num","URL")
    result <- c("Map_ID","Map_Name","Seqs",10,"URL")
    for (i in 1:length(levels(pathway))) {
      ap <- filter(x, x[,5]==as.character(levels(pathway)[i]))
      mapid <- as.character(levels(pathway)[i])
      myurl <- paste0("http://www.kegg.jp/kegg-bin/show_pathway?",mapid,"+",str_c(ap[,2],collapse = "+"))
      m2aq <- c(mapid,ap[1,6],str_c(ap[,1],collapse = " "),nrow(ap),myurl)
      result <- rbind(result,m2aq)
    }
    result <- as.data.frame(result,stringsAsFactors = FALSE)
    result <- result[-1,]
    names(result) <- rname
    result$Level1 <- kegg.type[result[,1],1]
    result$Level2 <- kegg.type[result[,1],2]
    result$Seqs_Num <- as.numeric(result$Seqs_Num)
    result <- result[,c("Level1", "Level2", rname)]
    result <- arrange(result,desc(Seqs_Num))
    return(result)
  }else{
    result <- data.frame(Level1="",Level2="",Map_ID="",Map_Name="",Seqs="",Seqs_Num="",URL="",stringsAsFactors = FALSE)
    result <- result[-1,]
    return(result) 
  }
}

#输出all2map.txt文件
all2map <- aq2map(all_ko,pathway)
write.table(all2map,"all2map.txt",row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)

#生成map2all文件
map2all <- map2aq(x=all2map)

#Enrichment
Enrichment <- function(x,y,difnum,allnum){
  all2query <- semi_join(x,y,by=c("Map_ID" = "Map_ID"))
  myquery <- data.frame(y[,1:6],rep(difnum,nrow(y)),stringsAsFactors = FALSE,check.names = FALSE)
  myall <- data.frame(all2query[,c(3,5,6)],rep(allnum,nrow(y)),stringsAsFactors = FALSE,check.names = FALSE)
  myresult <- merge(myquery,myall,by="Map_ID",all.x = T)
  myresult <- within(myresult,{
    testper <- round(myresult[,6]/myresult[,7],6)
  })
  myresult <- within(myresult,{
    refper <- round(myresult[,9]/myresult[,10],6)
  })
  myresult <- within(myresult,{
    ou <- apply(myresult,1,function(x){if(x[11]>=x[12]){return("over")}else{return("under")}})
  })
  myresult <- myresult[,c(2,3,1,4,6,7,9,10,11,12,5,8,13)]
  names(myresult) <- c("Level1","Level2","Map_ID","Map_Name","Test","TestAll","Ref","RefAll",
                       "Test_per","Ref_per","Test_Seq","Ref_Seq","Over_Under")
  myresult$p.value <- phyper(myresult$Test-1,myresult$Ref, myresult$RefAll-myresult$Ref,myresult$TestAll,lower.tail = FALSE)
  myresult$FDR <-p.adjust(myresult$p.value,method="fdr",n=length(myresult$p.value))
  myresult$richFactor <- myresult$Test/myresult$Ref
  myresult <- arrange(myresult, p.value)
  myresult <- arrange(myresult, Over_Under)
  return(myresult)
}

#画富集柱状图
kegg_bar <- function(data,pa){
  Enrich <- subset(data, data$Over_Under == "over",select = names(data))
  Enrich <- Enrich[order(Enrich$"p.value"),]
  Enrich <- head(Enrich,20)
  Enrich <- Enrich[order(Enrich$richFactor),]
  Enrich$Map_Name <- factor(Enrich$Map_Name, levels=(unique(Enrich$Map_Name)))
  Enrich$type <- rep("KEGG Enrichment",nrow(Enrich))
  maxrol <- as.numeric(nrow(Enrich))
  
  if(maxrol > 0){
    png(filename = paste0(pa,"/KEGG_Enrichment.png"),width = 20,height = 20,units = "cm",res = 600)
    pdf(file = paste0(pa,"/KEGG_Enrichment.pdf"),width = 9,height = 10)
    
    p <- ggplot(data = Enrich,aes(x = richFactor,y = Map_Name)) +
      geom_point(aes(size=Test,color=-1*log10(p.value))) +
      scale_colour_gradient(low="green",high="red") + 
      labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="KEGG Pathways(Top 20)") +
      theme_bw() +
      facet_grid(cols = vars(type), scales = "free", space = "free")
      p <- p + scale_size_area(
    limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
    breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,5),##点大小的设定
    labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,5)
  )
    print(p)
    dev.off()
    print(p)
    dev.off()
  }else{
    word <- "该比较组没有富集结果"
    write.table(word, file = paste0(pa,"/备注.txt"), row.names = F, col.names = F, quote = F)
  }
}

#画TopMapStat
tms <- function(TopMapStat,pa){
  TopMapStat <- head(TopMapStat, 20)
  TopMapStat <- data.frame(TopMapStat, type = rep("KEGG TopMapStat",nrow(TopMapStat)),stringsAsFactors = F)
  TopMapStat$Map_Name <- factor(TopMapStat$Map_Name, levels = TopMapStat$Map_Name[nrow(TopMapStat):1])
  maxrol<- nrow(TopMapStat)
  p <- ggplot(TopMapStat, aes(x = Map_Name, y = Seqs_Num)) +
    geom_bar(stat = "identity", fill = "#473C8B", width = 0.7) +
    labs(x = "KEGG Pathway Name(Top 20)", y = "The number of Proteins") +
    theme_bw() +
    coord_flip() +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.line.x = element_line(size = 0.5),
      axis.line.y = element_line(size = 0.5),
      axis.text.x = element_text(size = 10, vjust = 0,hjust = 1),
      axis.title.x=element_text(size = 13,vjust = -1), 
      strip.text = element_text(size = 12),
      axis.title.y=element_text(size = 13),
      plot.margin = unit(c(1.5,2,1.5,2),"lines"),
    ) +
    scale_y_continuous(expand = c(0, 0),limits = c(0,max(TopMapStat$Seqs_Num)*1.1)) +
    geom_text(aes(label = Seqs_Num, vjust = 0.4, hjust = -0.3),size=5) +
    facet_grid(cols = vars(type), scales = "free", space = "free")
  png(filename = paste0(pa,"/TopMapStat.png"),width = 22,height = 20,units = "cm",res=600)
  pdf(file=paste0(pa,"/TopMapStat.pdf"),width=10,height=8)
  print(p)
  dev.off()
  print(p)
  dev.off()
  
  map2q <- head(TopMapStat, 30)
  map2q$Level2 <- factor(map2q$Level2)
  map2q <- map2q[order(map2q$Seqs_Num),]
  map2q <- map2q[order(map2q$Level2),]
  map2q$Map_Name <- factor(map2q$Map_Name, levels = map2q$Map_Name)
  
  p <- ggplot(map2q, aes(x = Map_Name, y = Seqs_Num, fill=Level2)) +
    geom_bar(stat = "identity", width = 0.7) +
    labs(y = "The number of Proteins") +
    theme_bw() +
    coord_flip() +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.line.x = element_line(size = 0.5),
      axis.line.y = element_line(size = 0.5),
      axis.text.x = element_text(size = 20),
      axis.text.y = element_text(size = 12),
      axis.title.x=element_text(size = 13,vjust = -1), 
      strip.text = element_text(size = 12),
      axis.title.y=element_text(size = 20),
      plot.margin = unit(c(1.5,2,1.5,2),"lines"),
    ) +
    scale_y_continuous(expand = c(0, 0),limits = c(0,max(map2q$Seqs_Num)*1.1)) +
    geom_text(aes(label = Seqs_Num, vjust = 0.4, hjust = -0.3),size=5)
  png(filename = paste0(pa,"/TopMapStat_level2.png"),width = 30,height = 20,units = "cm",res=300)
  print(p)
  dev.off()
  pdf(file=paste0(pa,"/TopMapStat_level2.pdf"),width=10,height=8)
  
  print(p)
  dev.off()
}

#分上下调的获取map图的函数
get_pic_ud <- function(url, pathway_id){
  pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(2) %>% html_attr("src"), silent = T)
  error <- 1
  while (class(pic) == "try-error"){
    if (error > 20){
      stop(paste0(url, " read_html error !!!"))
    }
    Sys.sleep(2)
    pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(2) %>% html_attr("src"), silent = T)
    error <- error + 1
  }
  info <- try(download(paste0("https://www.kegg.jp", pic), paste0(pathway_id, ".png"), mode = "wb"), silent = T)
  error <- 1
  while (class(info) == "try-error"){
    if (error > 20){
      stop(paste0(url, " download error !!!"))
    }
    Sys.sleep(2)
    info <- try(download(paste0("https://www.kegg.jp", pic), paste0(pathway_id, ".png"), mode = "wget"), silent = T)
    error <- error + 1
  }
}
#正常获取map图的函数
get_pic <- function(x){
  pathway_id <- map2query$Map_ID[x]
  url <- map2query$URL[x]
  pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(2) %>% html_attr("src"), silent = T)
  error <- 1
  while (class(pic) == "try-error"){
    if (error > 20){
      stop(paste0(url, " read_html error !!!"))
    }
    Sys.sleep(2)
    pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(2) %>% html_attr("src"), silent = T)
    error <- error + 1
  }
  info <- try(download(paste0("https://www.kegg.jp", pic), paste0(pathway_id, ".png"), mode = "wget"), silent = T)
  error <- 1
  while (class(info) == "try-error"){
    if (error > 20){
      stop(paste0(url, " download error !!!"))
    }
    Sys.sleep(2)
    info <- try(download(paste0("https://www.kegg.jp", pic), paste0(pathway_id, ".png"), mode = "wget"), silent = T)
    error <- error + 1
  }
}

#遍历map2query,标记上下调
get_map2query <- function(map2query,DEP_info,upko,downko,targetname){
  for(i in 1:nrow(map2query)){
    if (paste0(map2query$Map_ID[i], ".png") %in% list.files(pattern = ".png") & paste0(map2query$Map_ID[i], ".html") %in% list.files(pattern = ".html")){
      next
    }
    url <- paste0("https://www.genome.jp/kegg-bin/show_pathway?", map2query$Map_ID[i])
    result <- try(read_html(url),silent=T)
    num <- 1
    while (!class(result)[1] == "xml_document") {
      result <- try(read_xml(url), silent = T)
      if(num == 3){
        print(paste0("please check map ",map2query$Map_ID[i]))
        break()
      }
    }
    res_list <- result %>% html_nodes("area")
    res <- plyr::llply(res_list, function(x){
      shape <- html_attr(x, "shape")
      coords <- html_attr(x, "coords")
      title <- html_attr(x, "title")
      href <- paste0("http://www.kegg.jp", html_attr(x, "href"))
      keggid <- strsplit(strsplit(href, "entry\\/")[[1]][2], "\\+")[[1]]
      info <- list()
      if (any(upko$keggid %in% keggid)){
        pro_up_ids <- upko$proid[upko$keggid %in% keggid]
        for(j in 1:length(pro_up_ids)){
          proid2keggid <- upko$keggid[pro_up_ids[j] == upko$proid]
          proid2information <- DEP_info$information[pro_up_ids[j] == DEP_info$proid]
          info <- dplyr::combine(info, list(c(list(title = proid2keggid), list(subTitle = targetname), list(text = proid2information))))
        }
      }
      if (any(downko$keggid %in% keggid)){
        pro_down_ids <- downko$proid[downko$keggid %in% keggid]
        for(j in 1:length(pro_down_ids)){
          proid2keggid <- downko$keggid[pro_down_ids[j] == downko$proid]
          proid2information <- DEP_info$information[pro_down_ids[j] == DEP_info$proid]
          info <- dplyr::combine(info, list(c(list(title = proid2keggid), list(subTitle = "Down regulated protein"), list(text = proid2information))))
        }
      }
      if (length(info) == 0){
        list(shape = shape, coords = coords, href = href, title = title)
      }else{
        list(shape = shape, coords = coords, href = href, title = title, info = info)
      }
    })
    col_url <- lapply(res, function(x){
      if (!is.null(x$info)){
        subtitle <- unlist(lapply(x$info, function(x)x["subTitle"]))
        
        if (any(grepl("up", subtitle, ignore.case = T)) & any(grepl("down", subtitle, ignore.case = T))){
          col <- paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "yellow")
        }else{
          col <- ifelse(grepl("up|target", subtitle, ignore.case = T), 
                        paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "red"),
                        paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "green"))
        }
      }
    })
    col_url <- unique(na.omit(unlist(col_url)))
    if (is.null(col_url)){
      res_url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?", map2query$Map_ID[i])
    }else{
      res_url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?", map2query$Map_ID[i], "/", paste(col_url, collapse = "/"))
    }
    if(!paste0(map2query$Map_ID[i], ".png") %in% list.files(pattern = ".png")){
      #get_pic_ud(url = res_url, pathway_id = map2query$Map_ID[i])
    }
    dd <- toJSON(res)
    content <- read_lines(file = "/database/KEGGdb/template.html")
    json <- paste0("var imageList = ", dd)
    content <- sub("pathway_id", map2query$Map_ID[i], content)
    content <- sub("js_local", json, content) 
    write_lines(content, path = paste0(map2query$Map_ID[i], ".html"))
  }
}

check.ud.kegg <- function(keggpath, x, ud){
  path <- paste0(keggpath, '/', ifelse(ud == 'u', "up", "down"))
  if(!dir.exists(path))
    dir.create(path)
  if(length(x) == 0){
    word <- "该比较组没有KEGG结果"
    write.table(word, file = paste0(path,"/备注.txt"), row.names = F, col.names = F, quote = F)
    em <- data.frame(Level1 = "", Level2 = "", Map_ID = "", Test = "", TestAll = "", Ref = "",
                     RefAll = "", Test_per = "", Ref_per = "", Test_Seq = "", Ref_Seq = "",
		     Over_Under = "", p.value = "", stringsAsFactors = FALSE)
    return(em[-1,])
  }
  diflist <- as.data.frame(unique(x))
  colnames(diflist) <- "V1"
  query2ko <- queryko(diflist,all_ko)
  query2map <- aq2map(aqko = query2ko,pathway = pathway)
  map2query <- map2aq(query2map)
  if(nrow(map2query) == 0){
    word <- "该比较组没有KEGG结果"
    write.table(word, file = paste0(path,"/备注.txt"), row.names = F, col.names = F, quote = F)
    em <- data.frame(Level1 = "", Level2 = "", Map_ID = "", Test = "", TestAll = "", Ref = "",
                     RefAll = "", Test_per = "", Ref_per = "", Test_Seq = "", Ref_Seq = "",
		     Over_Under = "", p.value = "", stringsAsFactors = FALSE)
    return(em[-1,])
  }
  em <- Enrichment(x=map2all,y=map2query,nrow(diflist),nrow(alllist))
  names(em)[14] <- "P value"
  row_num <- as.numeric(nrow(filter(em, `P value` < 0.05 & Over_Under == "over")))
  wb <- createWorkbook()
  modifyBaseFont(wb, fontName = "Arial", fontSize = 10.5)
  addWorksheet(wb, sheetName = "query2map")
  addWorksheet(wb, sheetName = "map2query")
  header_style <- createStyle(textDecoration = "bold", halign = "left")
  addStyle(wb, sheet = "query2map", rows = 1, cols = 1:ncol(query2map), style = header_style)
  addStyle(wb, sheet = "map2query", rows = 1, cols = 1:ncol(map2query), style = header_style)
  setColWidths(wb, sheet = "query2map", cols = 3, widths = 11)
  setColWidths(wb, sheet = "query2map", cols = 6, widths = 56)
  setColWidths(wb, sheet = "map2query", cols = 4, widths = 50)
  writeData(wb, sheet = "query2map", x = query2map)
  writeData(wb, sheet = "map2query", x = map2query)
  addWorksheet(wb, sheetName = "Enrichment")
  addStyle(wb, sheet = "Enrichment", rows = 1, cols = 1:ncol(em), style = header_style)
  setColWidths(wb, sheet = "Enrichment", cols = 4, widths = 55)
  setColWidths(wb, sheet = "Enrichment", cols = 13, widths = 10)
  if (row_num > 0){
    addStyle(wb, sheet = "Enrichment", style = createStyle(fgFill="yellow"), rows = 2:(row_num + 1), cols = c(4,13,14), gridExpand = T)
  }
  writeData(wb, sheet = "Enrichment", x = em)
  saveWorkbook(wb, paste0(path,"/kegg.xlsx"), overwrite = T)
  em <- em[complete.cases(em$Map_Name),]
  rownames(em) <- em$Map_Name
  names(em)[14] <- "p.value"
  return(em)
}

get.picture.ud.enrichment <- function(path, data){
  colnames(data)[4] <- "pvalue"
  updata <- subset(data,type == "up")
  downdata <- subset(data,type == "down")
  data <- data[order(data$pvalue),]
  data$Map_Name <- factor(data$Map_Name,levels = data$Map_Name)
  bk <- seq(-ceiling(max(abs(data$pvalue))*10)/10,ceiling(max(abs(data$pvalue))*10)/10,
            ceiling(max(abs(data$pvalue))*10)/20)
  if(nrow(updata) == 0){
    color_scale <- c("#473C8B")
  }else if(nrow(downdata) == 0){
    color_scale <- c("#EE4000")
  }else{
    color_scale <- c("#473C8B","#EE4000")
  }
  p1 <- ggplot(data = data)+
    geom_bar(aes(y= pvalue,x =Map_Name, fill = type),stat="identity")+
    scale_fill_manual(values= color_scale)
  if(nrow(updata) != 0){
    p1 <- p1 + geom_text(data = updata,aes(x=Map_Name,y=0,label=Map_Name),hjust = 1,vjust=0.5,size=5)
  }
  if(nrow(downdata) != 0){
    p1 <- p1 + geom_text(data = downdata,aes(x=Map_Name,y=0,label=Map_Name),hjust = 0,vjust=0.5,size=5)
  }
  p1 <- p1 + scale_y_continuous(limits = c(-ceiling(max(abs(data$pvalue))*10)/10,
                                         ceiling(max(abs(data$pvalue))*10)/10),breaks = bk, expand = c(0,0))+
  coord_flip() +
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        panel.border = element_blank(),
        #panel.border=element_rect(colour = "black", fill = NA),  #边框
        axis.line=element_line(size=0.2),
        axis.line.y=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        axis.text.x=element_text(colour="black",size = 10, hjust = 0.5,vjust = 1),
        axis.title.x=element_text(size = 15,face="bold"),
        axis.title.y=element_text(size = 15,face="bold"),
        plot.title = element_text(size = 15, hjust=0.5,face="bold"),
        legend.text = element_text(size = 18),
        legend.title = element_blank())+
  #geom_vline(xintercept = 0,lty = 3,colour = "grey")+
  #guides(fill = guide_legend(title =NULL,override.aes = list(size = 12)))+
  labs(y = "-log10(P value)",x="KEGG Pathways" ) 
  ggsave(filename = paste(path,"/Enrich_Up_Down.png",sep=""),p1, device = "png",width = 30, height = 20, units = "cm", dpi = 300)
  ggsave(filename = paste(path,"/Enrich_Up_Down.pdf",sep=""),p1, device = "pdf",width = 30/2.54, height = 20/2.54)
}

#遍历差异文件夹，生成query.ko和query2map.txt文件等等文件
resultdir <- list.dirs(getwd(),full.names = TRUE,recursive = FALSE) 
for (difdir in resultdir) {
  print(difdir)
  if(basename(difdir) == "WGCNA"){
    for(wgcna.dir in list.dirs(paste0(difdir, "/Module_Enrichment"), full.names = TRUE,recursive = FALSE)){
      print(wgcna.dir)
      diflist <- read.table(paste0(wgcna.dir,"/diff_list.txt"),header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)
      if(!dir.exists(paste0(wgcna.dir,"/kegg"))){
        dir.create(paste0(wgcna.dir,"/kegg"))
      }
      query2ko <- queryko(diflist,all_ko)
      write.table(query2ko,paste0(wgcna.dir,"/kegg/query.ko"),row.names = FALSE,col.names = FALSE,sep = "\t",quote=F)
      query2map <- aq2map(aqko = query2ko,pathway = pathway)
      write.table(query2map,paste0(wgcna.dir,"/kegg/query2map.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      write.table(map2all,paste0(wgcna.dir,"/kegg/map2all.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      map2query <- map2aq(query2map)
      if(nrow(map2query) == 0){
        word <- "该比较组没有KEGG结果"
        write.table(word, file = paste0(wgcna.dir,"/kegg/备注.txt"), row.names = F, col.names = F, quote = F)
        next()
      }
      tms(map2query,paste0(wgcna.dir,"/kegg"))
      write.table(map2query,paste0(wgcna.dir,"/kegg/map2query.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      em <- Enrichment(x=map2all,y=map2query,nrow(diflist),nrow(alllist))
      kegg_bar(em,paste0(wgcna.dir,"/kegg"))
      row_num <- as.numeric(nrow(filter(em, p.value < 0.05 & Over_Under == "over")))
      names(em)[14] <- "P value"
      write.table(em,paste0(wgcna.dir,"/kegg/Enrichment.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      wb <- createWorkbook()
      modifyBaseFont(wb, fontName = "Arial", fontSize = 10.5)
      addWorksheet(wb, sheetName = "query2map")
      addWorksheet(wb, sheetName = "map2query")
      header_style <- createStyle(textDecoration = "bold", halign = "left")
      addStyle(wb, sheet = "query2map", rows = 1, cols = 1:ncol(query2map), style = header_style)
      addStyle(wb, sheet = "map2query", rows = 1, cols = 1:ncol(map2query), style = header_style)
      setColWidths(wb, sheet = "query2map", cols = 1, widths = 11)
      setColWidths(wb, sheet = "query2map", cols = 4, widths = 56)
      setColWidths(wb, sheet = "map2query", cols = 2, widths = 50)
      writeData(wb, sheet = "query2map", x = query2map)
      writeData(wb, sheet = "map2query", x = map2query)
      if (file.exists(paste0(wgcna.dir,"/kegg/Enrichment.txt"))){
        addWorksheet(wb, sheetName = "Enrichment")
        addStyle(wb, sheet = "Enrichment", rows = 1, cols = 1:ncol(em), style = header_style)
        setColWidths(wb, sheet = "Enrichment", cols = 2, widths = 55)
        setColWidths(wb, sheet = "Enrichment", cols = 11, widths = 10)
        if (row_num > 0){
          addStyle(wb, sheet = "Enrichment", style = createStyle(fgFill="yellow"), rows = 2:(row_num + 1), cols = c(4,13,14), gridExpand = T)
        }
        writeData(wb, sheet = "Enrichment", x = em)
      }
      saveWorkbook(wb, paste0(wgcna.dir,"/kegg/kegg.xlsx"), overwrite = T)
      pathway_folder <- paste0(wgcna.dir, "/kegg/map/")
      if (dir.exists(pathway_folder)){
        setwd(pathway_folder)
      }else{
        dir.create(pathway_folder)
        setwd(pathway_folder)
      }
      for(i in 1:nrow(map2query)){
        pathway_png <- paste0(map2query$Map_ID[i], ".png")
        pwd_files <- list.files(path = getwd(), pattern = ".png")
        if (! pathway_png %in% pwd_files){
          #get_pic(i)
        }
      }
      file.copy("/database/KEGGdb/legend.PNG", "legend.png")
    }
  }
  if(file.exists(paste0(difdir,'/onlyMP'))){
    for (pp.dir in list.dirs(difdir, full.names = TRUE,recursive = FALSE)) {
      print(pp.dir)
      diflist <- read.table(paste0(pp.dir,"/diff_list.txt"),header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)
      if(!dir.exists(paste0(pp.dir,"/kegg"))){
        dir.create(paste0(pp.dir,"/kegg"))
      }
      query2ko <- queryko(diflist,all_ko)
      write.table(query2ko,paste0(pp.dir,"/kegg/query.ko"),row.names = FALSE,col.names = FALSE,sep = "\t",quote=F)
      query2map <- aq2map(aqko = query2ko,pathway = pathway)
      write.table(query2map,paste0(pp.dir,"/kegg/query2map.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      write.table(map2all,paste0(pp.dir,"/kegg/map2all.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      map2query <- map2aq(query2map)
      if(nrow(map2query) == 0){
        word <- "该比较组没有KEGG结果"
        write.table(word, file = paste0(pp.dir,"/kegg/备注.txt"), row.names = F, col.names = F, quote = F)
        next()
      }
      tms(map2query,paste0(pp.dir,"/kegg"))
      write.table(map2query,paste0(pp.dir,"/kegg/map2query.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      em <- Enrichment(x=map2all,y=map2query,nrow(diflist),nrow(alllist))
      kegg_bar(em,paste0(pp.dir,"/kegg"))
      row_num <- as.numeric(nrow(filter(em, p.value < 0.05 & Over_Under == "over")))
      names(em)[14] <- "P value"
      write.table(em,paste0(pp.dir,"/kegg/Enrichment.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
      wb <- createWorkbook()
      modifyBaseFont(wb, fontName = "Arial", fontSize = 10.5)
      addWorksheet(wb, sheetName = "query2map")
      addWorksheet(wb, sheetName = "map2query")
      header_style <- createStyle(textDecoration = "bold", halign = "left")
      addStyle(wb, sheet = "query2map", rows = 1, cols = 1:ncol(query2map), style = header_style)
      addStyle(wb, sheet = "map2query", rows = 1, cols = 1:ncol(map2query), style = header_style)
      setColWidths(wb, sheet = "query2map", cols = 1, widths = 11)
      setColWidths(wb, sheet = "query2map", cols = 4, widths = 56)
      setColWidths(wb, sheet = "map2query", cols = 2, widths = 50)
      writeData(wb, sheet = "query2map", x = query2map)
      writeData(wb, sheet = "map2query", x = map2query)
      if (file.exists(paste0(pp.dir,"/kegg/Enrichment.txt"))){
        addWorksheet(wb, sheetName = "Enrichment")
        addStyle(wb, sheet = "Enrichment", rows = 1, cols = 1:ncol(em), style = header_style)
        setColWidths(wb, sheet = "Enrichment", cols = 2, widths = 55)
        setColWidths(wb, sheet = "Enrichment", cols = 11, widths = 10)
        if (row_num > 0){
          addStyle(wb, sheet = "Enrichment", style = createStyle(fgFill="yellow"), rows = 2:(row_num + 1), cols = c(4,13,14), gridExpand = T)
        }
        writeData(wb, sheet = "Enrichment", x = em)
      }
      saveWorkbook(wb, paste0(pp.dir,"/kegg/kegg.xlsx"), overwrite = T)
      pathway_folder <- paste0(pp.dir, "/kegg/map/")
      if (dir.exists(pathway_folder)){
        setwd(pathway_folder)
      }else{
        dir.create(pathway_folder)
        setwd(pathway_folder)
      }
      for(i in 1:nrow(map2query)){
        pathway_png <- paste0(map2query$Map_ID[i], ".png")
        pwd_files <- list.files(path = pathway_folder, pattern = ".png")
        if (! pathway_png %in% pwd_files){
          #get_pic(i)
        }
      }
      file.copy("/database/KEGGdb/legend.PNG", "legend.png")
    }
  }
  if(file.exists(paste0(difdir,"/diff_list.txt"))){
    diflist <- read.table(paste0(difdir,"/diff_list.txt"),header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)
    if(!dir.exists(paste0(difdir,"/kegg"))){
      dir.create(paste0(difdir,"/kegg"))
    }
    query2ko <- queryko(diflist,all_ko)
    write.table(query2ko,paste0(difdir,"/kegg/query.ko"),row.names = FALSE,col.names = FALSE,sep = "\t",quote=F)
    query2map <- aq2map(aqko = query2ko,pathway = pathway)
    write.table(query2map,paste0(difdir,"/kegg/query2map.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
    write.table(map2all,paste0(difdir,"/kegg/map2all.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
    map2query <- map2aq(query2map)
    if(nrow(map2query) == 0){
      word <- "该比较组没有KEGG结果"
      write.table(word, file = paste0(difdir,"/kegg/备注.txt"), row.names = F, col.names = F, quote = F)
      next()
    }
    tms(map2query,paste0(difdir,"/kegg"))
    write.table(map2query,paste0(difdir,"/kegg/map2query.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
    if(n==1){
      em <- Enrichment(x=map2all,y=map2query,nrow(diflist),nrow(alllist))
      kegg_bar(em,paste0(difdir,"/kegg"))
      row_num <- as.numeric(nrow(filter(em, p.value < 0.05 & Over_Under == "over")))
      names(em)[14] <- "P value"
      write.table(em,paste0(difdir,"/kegg/Enrichment.txt"),row.names = FALSE,col.names = TRUE,sep = "\t",quote=F)
    }
    wb <- createWorkbook()
    modifyBaseFont(wb, fontName = "Arial", fontSize = 10.5)
    addWorksheet(wb, sheetName = "query2map")
    addWorksheet(wb, sheetName = "map2query")
    header_style <- createStyle(textDecoration = "bold", halign = "left")
    addStyle(wb, sheet = "query2map", rows = 1, cols = 1:ncol(query2map), style = header_style)
    addStyle(wb, sheet = "map2query", rows = 1, cols = 1:ncol(map2query), style = header_style)
    setColWidths(wb, sheet = "query2map", cols = 1, widths = 11)
    setColWidths(wb, sheet = "query2map", cols = 4, widths = 56)
    setColWidths(wb, sheet = "map2query", cols = 2, widths = 50)
    writeData(wb, sheet = "query2map", x = query2map)
    writeData(wb, sheet = "map2query", x = map2query)
    if (file.exists(paste0(difdir,"/kegg/Enrichment.txt"))){
      addWorksheet(wb, sheetName = "Enrichment")
      addStyle(wb, sheet = "Enrichment", rows = 1, cols = 1:ncol(em), style = header_style)
      setColWidths(wb, sheet = "Enrichment", cols = 2, widths = 55)
      setColWidths(wb, sheet = "Enrichment", cols = 11, widths = 10)
      if (row_num > 0){
        addStyle(wb, sheet = "Enrichment", style = createStyle(fgFill="yellow"), rows = 2:(row_num + 1), cols = c(4,13,14), gridExpand = T)
      }
      writeData(wb, sheet = "Enrichment", x = em)
    }
    saveWorkbook(wb, paste0(difdir,"/kegg/kegg.xlsx"), overwrite = T)
    pathway_folder <- paste0(difdir, "/kegg/map/")
    if (dir.exists(pathway_folder)){
      setwd(pathway_folder)
    }else{
      dir.create(pathway_folder)
      setwd(pathway_folder)
    }
    annot <- paste0(difdir,"/1.txt")
    if(file.exists(annot)&!(grepl("oneway",tolower(basename(difdir)))|grepl("twoway",tolower(basename(difdir))))){
      DEP_file <- read.table(file = annot, sep = "\t", header = T, stringsAsFactors = F, quote = "")
      DEP_ncol <- ncol(DEP_file)
      DEP_file <- DEP_file[,c(1,DEP_ncol-1,DEP_ncol)]
      names(DEP_file) <- c("proid", "fc", "pvalue")
      print("check_0")
      #区分上下调进行各自KEGG富集，并实现蝴蝶图的绘制
      up_em <- check.ud.kegg(paste0(difdir,"/kegg"), subset(DEP_file, as.numeric(DEP_file$fc)>1|DEP_file$fc == "up")[,1],"u")
      down_em <- check.ud.kegg(paste0(difdir,"/kegg"), subset(DEP_file, as.numeric(DEP_file$fc)<1|DEP_file$fc == "down")[,1],"d")
      print("check_1")
      #合并上调和下调不相同的通路，并选取其中的p值最小的前20条进行绘图
      if(nrow(up_em) == 0){
        print("check_1.0.1")
        up.filter.em <- data.frame(Map_Name = "", p.value = "", type = "", stringsAsFactors = F)
	up.filter.em <- up.filter.em[-1,]
      }else{
        print("check_1.0.2")
        #print("up_em")
        #print(up_em)
        up.filter.em <- up_em[setdiff(up_em$Map_Name, down_em$Map_Name), c("Map_Name","p.value")] %>% head(12)
        if(nrow(up.filter.em) == 0){
        print("check_1.0.3")
        up.filter.em <- up_em[c("Map_Name","p.value")]
        }else{
        print("check_1.0.4")
        #print("up.filter.em")
        #print(up.filter.em)
        }
        print("check_1.0.5")
        print("up.filter.em")
        print(up.filter.em)
        up.filter.em$type <- "up"
        #print("up.filter.em$type")
        #print(up.filter.em$type)
      }
      print("check_1.1")
      if(nrow(down_em) == 0){
        print("check_1.1.1")
        down.filter.em <- data.frame(Map_Name = "", p.value = "", type = "", stringsAsFactors = F)
	down.filter.em <- down.filter.em[-1,]
      }else{
        print("check_1.1.2")
        #print("down_em")
        #print(down_em)
        down.filter.em <- down_em[setdiff(down_em$Map_Name, up_em$Map_Name), c("Map_Name","p.value")] %>% head(12)
        if(nrow(down.filter.em) == 0){
        print("check_1.1.3")
        down.filter.em <- down_em[c("Map_Name","p.value")]
        }else{
        print("check_1.1.4")
        #print("down.filter.em$type:")
        #print(down.filter.em)
        }
        print("check_1.1.5")
        print("down.filter.em$type:")
        print(down.filter.em)
        
        down.filter.em$type <- "down"
      }
      print("check_2")
      merge.em <- rbind(up.filter.em, down.filter.em)
      merge.em <- merge.em[order(merge.em$"p.value"),]
      merge.em$"P value" <- -log10(merge.em$"p.value")
      print("check_3")
      if(nrow(down_em) != 0)
        merge.em[which(merge.em$type == "down"), "P value"] <- -merge.em[which(merge.em$type == "down"), "P value"]
      get.picture.ud.enrichment(paste0(difdir,"/kegg"), merge.em)
      print("check_4")
      files <- list.files(path = difdir)
      if ("up_list.txt" %in% files & "down_list.txt" %in% files){
        uplist <- read.table(file = "up_list.txt", sep = "\t", header = F, stringsAsFactors = F)
        downlist <- read.table(file = "down_list.txt", sep = "\t", header = F, stringsAsFactors = F)
        upko <- filter(allko, proid %in% uplist$V1)
        downko <- filter(allko, proid %in% downlist$V1)
      }else{
        if ("up" %in% DEP_file$fc | "down" %in% DEP_file$fc){
          cls <- ifelse(DEP_file$fc == "up", 1, 
                        ifelse(DEP_file$fc == "down", 0,
                               ifelse(as.numeric(DEP_file$fc[DEP_file$fc!="up"&DEP_file$fc!="down"]) >= 1, 1, 0)))
          upko <- filter(allko, proid %in% DEP_file$proid[which(cls == 1)])
          downko <- filter(allko, proid %in% DEP_file$proid[which(cls == 0)])
        }else{
          uplist <- filter(DEP_file, fc >= 1)
          downlist <- filter(DEP_file, fc < 1)
          upko <- filter(allko, proid %in% uplist$proid)
          downko <- filter(allko, proid %in% downlist$proid)
        }
      }
      print("check_5")
      DEP_file$fc[DEP_file$fc=="up"|DEP_file$fc=="down"] <- ""
      DEP_file$pvalue[DEP_file$pvalue=="-"] <- ""
      DEP_info <- mutate(DEP_file, information = paste0(proid, " ( FC=", round(as.numeric(fc),3), "; P.value=", signif(as.numeric(pvalue), 3), " )"))
      DEP_info <- DEP_info[,c("proid", "information")]
      print("check_5.1")
      #get_map2query(map2query = map2query,DEP_info,upko,downko,"Up regulated protein")
      file.copy("/database/KEGGdb/legend.PNG", "legend.png")
    }else if((grepl("oneway",tolower(basename(difdir)))|grepl("twoway",tolower(basename(difdir))))){
      DEP_file <- read.table(file = annot, sep = "\t", header = T, stringsAsFactors = F, quote = "")
      DEP_ncol <- ncol(DEP_file)
      DEP_file <- DEP_file[,c(1,DEP_ncol)]
      names(DEP_file) <- c("proid", "pvalue")
      DEP_info <- mutate(DEP_file, information = paste0(proid, "(P.value=", signif(as.numeric(pvalue), 3), " )"))
      DEP_info <- DEP_info[,c("proid", "information")]
      upko <- filter(allko, proid %in% DEP_file[,1])
      downko <- allko[1,][-1,]
      print("check_6")
      #get_map2query(map2query = map2query,DEP_info,upko,downko,"Target protein")
      file.copy("/database/KEGGdb/legend.PNG", "legend.png")
    }
    else{
      for(i in 1:nrow(map2query)){
        pathway_png <- paste0(map2query$Map_ID[i], ".png")
        pwd_files <- list.files(path = getwd(), pattern = ".png")
        if (! pathway_png %in% pwd_files){
          #get_pic(i)
        }
      }
      file.copy("/database/KEGGdb/legend.PNG", "legend.png")
    }
  }
}
