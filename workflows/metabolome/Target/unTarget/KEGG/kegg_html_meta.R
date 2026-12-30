library(dplyr)
library(httr)
library(readr)
library(rvest)
library(magrittr)
library(downloader)
library(RJSONIO)
library(RCurl)
library(stringr)

args <- commandArgs(T)
path <- as.character(args[1])

#path <- "E:\\2\\M6045_vs_M6000\\KEGG"

setwd(path)
pwd <- getwd()
path_pack <- strsplit(pwd,"/")
folder <- path_pack[[1]][length(path_pack[[1]])-1]
#folder <- str_replace(folder,"\\+","_")   #针对两两相比 30d+_vs_30d-的情况？
#folder <- str_replace(folder,"\\+","--")   #将+替换成--
if (stringr::str_detect(folder,"_vs_")){   #可能_vs_ 或_ 作为文件夹的分隔符
  sep <- "_vs_"
  tab <-  unlist(strsplit(as.character(folder),"_vs_",perl = TRUE))
}else{
  sep <- "\\_"
  tab <- unlist(strsplit(as.character(folder),"_",perl = TRUE))  
}

#========================== FUNCTION ==========================#
#分上下调的获取map图的函数
get_pic_ud <- function(url, pathway_id){
  pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(3) %>% html_attr("src"), silent = T)
  error <- 1
  while (class(pic) == "try-error"){
    if (error > 20){
      stop(paste0(url, " read_html error !!!"))
    }
    Sys.sleep(2)
    pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(3) %>% html_attr("src"), silent = T)
    error <- error + 1
  }
  
  # info <- try(download(paste0("https://www.kegg.jp", pic), paste0(pathway_id, ".png"), mode = "wget"), silent = T)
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
#正常获取map图的函数(不去分上下调)
get_pic <- function(x){
  pathway_id <- map2query[x,3]
  url <- map2query[x,ncol(map2query)]
  pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(3) %>% html_attr("src"), silent = T)
  error <- 1
  while (class(pic) == "try-error"){
    if (error > 20){
      stop(paste0(url, " read_html error !!!"))
    }
    Sys.sleep(2)
    pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(3) %>% html_attr("src"), silent = T)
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
      keggid <- strsplit(strsplit(href, "\\?")[[1]][2], "\\+")[[1]]
      info <- list()
      if (any(upko$keggid %in% keggid)){
        pro_up_ids <- upko$metaid[upko$keggid %in% keggid]
        for(j in 1:length(pro_up_ids)){
          metaid2keggid <- upko$keggid[pro_up_ids[j] == upko$metaid]
          metaid2information <- DEP_info$information[pro_up_ids[j] == DEP_info$metaid]
          info <- dplyr::combine(info, list(c(list(title = metaid2keggid), list(subTitle = targetname), list(text = metaid2information))))
        }
      }
      if (any(downko$keggid %in% keggid)){
        pro_down_ids <- downko$metaid[downko$keggid %in% keggid]
        for(j in 1:length(pro_down_ids)){
          metaid2keggid <- downko$keggid[pro_down_ids[j] == downko$metaid]
          metaid2information <- DEP_info$information[pro_down_ids[j] == DEP_info$metaid]
          info <- dplyr::combine(info, list(c(list(title = metaid2keggid), list(subTitle = "Down regulated metabolite"), list(text = metaid2information))))
        }
      }
      if (length(info) == 0){
        list(shape = shape, coords = coords, href = href, title = title)
      }else{
        list(shape = shape, coords = coords, href = href, title = title, info = info)
      }
    })
    # col_url <- lapply(res, function(x){
    #   if (!is.null(x$info)){
    #     subtitle <- unlist(lapply(x$info, function(x)x["subTitle"]))
    # 
    #     if (any(grepl("up", subtitle, ignore.case = T)) & any(grepl("down", subtitle, ignore.case = T))){
    #       col <- paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "yellow")
    #     }else{
    #       col <- ifelse(grepl("up|target", subtitle, ignore.case = T),
    #                     paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "red"),
    #                     paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "green"))
    #     }
    #   }
    # })
    #col_url <- unique(na.omit(unlist(col_url)))
    # if (is.null(col_url)){
    #   res_url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?", map2query$Map_ID[i])
    # }else{
    #   res_url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?", map2query$Map_ID[i], "/", paste(col_url, collapse = "/"))
    # }
    get_pic(i)
    dd <- toJSON(res)
    content <- read_lines(file = "E:\\Commoncodes\\03.Non-targeted\\KEGG\\template.html")
    json <- paste0("var imageList = ", dd)
    content <- sub("pathway_id", map2query$Map_ID[i], content)
    content <- sub("js_local", json, content) 
    write_lines(content, path = paste0(map2query$Map_ID[i], ".html"))
  }
}
#========================== INPUT FILE ==========================#

#allko <- read.table(file = "all.ko", sep = "\t", header = F, stringsAsFactors = F)
allko <- read.table(file = "query.cpd", sep = "\t", header = F, stringsAsFactors = F, quote = "", fill = T)
allko[allko == ""] <- NA
allko <- allko[complete.cases(allko),]
names(allko) <- c("metaid", "keggid")

DEP_file <- read.table(file = "info-diff.txt", sep = "\t", header = T, stringsAsFactors = F, quote = "")
#========================== pathway map ==========================#

map2query <- read.table(file = "map2query.txt", sep = "\t", header = T, stringsAsFactors = F, quote = "")
map2query$URL <- str_replace_all(map2query$URL,"http://","https://") #旧版为"http://"

pathway_folder <- paste0(pwd, "/map/")
if (dir.exists(pathway_folder)){
  setwd(pathway_folder)
}else{
  dir.create(pathway_folder)
  setwd(pathway_folder)
}

files <- list.files(path = path)
if ("META_up.txt" %in% files & "META_down.txt" %in% files){
  names(DEP_file) <- c("metaid", "fc", "pvalue")
  fit_up<- try(uplist <- read.table(file = paste(path,"\\META_up.txt",sep = ""), sep = "\t", header = F, stringsAsFactors = F,quote = ""),silent = TRUE) 
  if('try-error' %in% class(fit_up)){
  upko <- allko[1,][-1,]}else{
  uplist <- read.table(file = paste(path,"\\META_up.txt",sep = ""), sep = "\t", header = F, stringsAsFactors = F,quote = "")
  upko <- filter(allko, metaid %in% uplist$V1)
  }
  fit_down<- try(downlist <- read.table(file = paste(path,"\\META_down.txt",sep = ""), sep = "\t", header = F, stringsAsFactors = F,quote = ""),silent = TRUE) 
  if('try-error' %in% class(fit_up)){
  downko <- allko[1,][-1,]}else{
  downlist <- read.table(file = paste(path,"\\META_down.txt",sep = ""), sep = "\t", header = F, stringsAsFactors = F,quote = "")
  downko <- filter(allko, metaid %in% downlist$V1)
  }
  DEP_info <- mutate(DEP_file, information = paste0(metaid, " ( FC=", round(fc,3), "; P.value=", signif(pvalue, 3), " )"))[,c(1,4)]
  DEP_info <- DEP_info[,c("metaid", "information")]
  get_map2query(map2query = map2query,DEP_info,upko,downko,"Up regulated metabolite")
}else{#oneway
  names(DEP_file) <- c("metaid", "pvalue")
  DEP_info <- mutate(DEP_file, information = paste0(metaid, "(P.value=", signif(as.numeric(pvalue), 3), " )"))
  DEP_info <- DEP_info[,c("metaid", "information")]
  uplist <- DEP_file$metaid
  upko <- filter(allko, metaid %in% uplist)
  downko <- allko[1,][-1,]
  get_map2query(map2query = map2query,DEP_info,upko,downko,"Target metabolite")
}





