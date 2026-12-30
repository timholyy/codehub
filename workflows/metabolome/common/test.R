library(stringi)
library(e1071)
library(openxlsx)
library(reshape2)
library(dplyr)
suppressMessages(library(MetAnalyzer))
library(MetCleaning)
library(stringr)
options(stringsAsFactors = FALSE)
# log 函数
login <- function(path,command,ofile=NA){
    logfile <- paste0(path,"/prolog.xls")
    if(is.na(ofile)){
      ofilepath = "-"
      oboot = "-"
    }else{
       #ofilepath = paste0(path,"/",ofile)
      ofilepath = ofile
      if(file.exists(ofilepath)){
        oboot = "true"
      }else(oboot="false")
    }
    indf <- data.frame(osystem=command,ofile = ofilepath,oboot=oboot,otime=gsub(" ","_",Sys.time()))
    if(!file.exists(logfile)){
        write.table(indf,file=logfile,sep="\t",row.names=F,quote=F)
    }else{
        logdf <- read.table(logfile,header=T,sep="\t")
        logdf2 <- rbind(logdf,indf)
        write.table(logdf2,file=logfile,sep="\t",row.names=F,quote=F)
    }
}


convert_num_to_char = function(x, prefix="FT", n=4){
  x = as.character(x)
  len = nchar(x)
  imp = rep("0", n-len)
  imp = paste(imp, collapse="")
  char = paste(prefix,imp, x, sep="",collapse="")
  return(char)
}




options(stringsAsFactors = FALSE)
arg = commandArgs(T)

# --- set input ---- #
path = arg[1]
setwd(path)
if (is.na(arg[2])){
  cutoff <- 0.6
}else{
  cutoff <- as.numeric(Arg[2])
}
print("meta_filterlu.R 开始分析")
login(path,paste0("进入工作路径",path))
login(path,paste0("进入工作路径",path),"success.Extract.ok")


# if(file.exists("newname.xlsx")){
#     newname <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)
#     Name <- melt(newname, id = colnames(newname)[1])
#     inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% filter(value != "")
#     names(inputname) <- c("name", "group")
#     inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一起
#     if (all(unique(inputname[,1]) %in% colnames(data))){    
#         alldata_QC <- data[,unique(inputname[,1])] 
#     }else{
#         stop("--------Error!!!!dele-iso.csv sample != newname.xlsx sample----------") 
#     }
#     if (!all(all_tab %in% unique(inputname[,2]))){    
#         stop("--------Error!!!!groupvs not in  newname.xlsx group----------") 
#     }
# }else{
#     alldata_QC <- data[,c(grep("-\\d+$",colnames(data),fixed=FALSE))] 
#     samplename <- colnames(data)[grep("-\\d+$", colnames(data))]
#     inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
#     inputname <- inputname[order(inputname$group),] 
# }
# if ("QC" %in% inputname$group){
#     inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC")) 
# }
# inputname$name = stringi::stri_replace_all(str=inputname$name,replacement=".",regex="-")
# inputname$group = stringi::stri_replace_all(str=inputname$group,replacement=".",regex="-")

for (ion in c("POS","NEG")){
    login(path,paste0("开始进行  ",ion,"  的分析"))
    negfile = list.files(path,pattern="NEG_quant_quali.txt")
    posfile = list.files(path,pattern ="POS_quant_quali.txt")
    file = ifelse(ion=="POS", paste0(path,"/",posfile), paste0(path,"/",negfile))
    raw = read.csv(file=file, header=TRUE, check.names = FALSE,sep="\t",stringsAsFactors=FALSE)
    rownames(raw) = sapply(1:nrow(raw), convert_num_to_char, prefix=ion, n=5)
    #  ------ change the colnames ---------- #
    colnames(raw) <- sub("Qualitive","Qualitative",colnames(raw ))
    colnames(raw) <- sub("Ref_Name.Name","Ref_Name",colnames(raw ))
    colnames(raw) <- sub("Precursor_Type.Precursor_Type","Precursor_Type",colnames(raw ))
    colnames(raw) <- sub("HMDB.HMDB","HMDB",colnames(raw ))
    colnames(raw) <- sub("KEGG.KEGG","KEGG",colnames(raw ))
    colnames(raw) <- sub("Cas.Cas","Cas",colnames(raw ))
    colnames(raw) <- sub("PUBCHEM.Pubchem","PUBCHEM",colnames(raw ))
    colnames(raw) <- sub("Species.Species","Species",colnames(raw ))
    colnames(raw) <- sub("Biospecimen.Biospecimen","Biospecimen",colnames(raw ))
    colnames(raw) <- sub("Class.Class","Class",colnames(raw ))
    raw$Score_reverse = raw$Score_forward


  
    # split data into anno and data matrix
    npeaksindex = which(colnames(raw)=="npeaks")
    annoCol = c(1:npeaksindex, (ncol(raw)-14):ncol(raw))
    anno = as.matrix(raw[,annoCol])
    data = as.matrix(raw[,-annoCol])

    #sampleNames = sapply(colnames(data), function(s){unlist(strsplit(s,split="_"))[1]})
    sampleNames = sapply(colnames(data), function(s){unlist(strsplit(s,split=paste("_",ion, sep="")))[1]})
    # isotopes = sapply(anno[,"isotopes"], function(x){
    #   suffix = unlist(strsplit(x, split="M"))[2]
    #   ifelse(is.na(suffix), "", paste("[M",suffix,sep=""))
    # })
    
    colnames(data) = sampleNames
    #anno[,"isotopes"] = isotopes

    result = cbind(anno[,1:npeaksindex], data, anno[,(npeaksindex+1):ncol(anno)])
    outfile = sprintf("%s-del-iso.csv", tolower(ion))

    write.csv(result, file=outfile, fileEncoding = "utf-8", row.names = FALSE)
  
}

print("xxxxxxxxxxxxxxxxx metcleaning!")

data_func <- function(ION = ION){
          ion <- tolower(ION)
          #setwd(paste0(path,"/",ION,"/report"))
          #setwd(paste0(path,"/",ION,"/"))
          setwd(path)
          if (ION == "POS"){
            polar <- "positive"
            file_idresults = "pos-del-iso.csv"
          }else{
            polar <- "negative"
            file_idresults = "neg-del-iso.csv"
          }
          #file_idresults <- paste0(path,"/",ION,"/idresults.csv")
         print("a")
          idresults <- read.csv(file_idresults,sep=",",header=TRUE,encoding='UTF-8',check.names=F,stringsAsFactors = FALSE)

          colnames(idresults) <- sub("mzmed","mz",colnames(idresults ))
          colnames(idresults) <- sub("rtmed","rt",colnames(idresults ))
          colnames(idresults) <- str_replace_all(colnames(idresults),".HILIC.*","")  #HILIC常用情况
          colnames(idresults) <- str_replace_all(colnames(idresults),paste0("_",ION,".*"),"")  #_NEG常用情况
          colnames(idresults) <- str_replace_all(colnames(idresults),paste0("_",ion,".*"),"")  #_neg常用情况
          colnames(idresults)[1:(ncol(idresults)-15)] <- str_replace_all(colnames(idresults)[1:(ncol(idresults)-15)],"\\.","-")  #HILIC常用情况
         print("b")
        if(file.exists(paste0(path,"/newname.xlsx"))){
          newname <- read.xlsx(paste0(path,"/newname.xlsx"), rowNames = F, check.names = F)
          newname <- newname[,1:2]
          Name <- melt(newname, id = colnames(newname)[1])
          inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% filter(value != "")
          names(inputname) <- c("name", "group")
          inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一起
          }else{
            samplename <- colnames(idresults)[grep("-\\d+$", colnames(idresults))]
            inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
          }
          if ("QC" %in% inputname$group){
            inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC"))
          }
          taball <- unique(inputname$group)
            print("c")
        #MetCleaning
        shape_func<- function(data,ION){
            tabnoQC <- taball[taball != "QC"]
            if (nrow(data) <= 20000) {
              threshold <- 0.3
            }else if (nrow(data) > 20000 & nrow(data) <= 30000){
              threshold <- 0.5
            }else if (nrow(data) > 30000 & nrow(data) <= 50000){
              threshold <- 0.66
            }else{
              threshold <- 0.8
            }
            k <- 1
            tmp <- data
            sample_num <-length(inputname[inputname$group != "QC" ,]$name)*threshold
            for (x in 1:nrow(data)){
              m <- 0
              sample_2 <- data[x,colnames(data) %in% tabnoQC]
              if ( data$hits.forward_zhumetlib[x] == "" & data$hits.forward_metlinlib[x] == "" & data$Ref_Compound[x] == "" & sum(sample_2) <= sample_num ){
                m <- m+1
              } 
              if (m==0){
                tmp[k,] <- data[x,]
                k <- k+1
              }
            }
            data <- tmp[1:(k-1),]
            return(data)
          }
        print("d")


        amide_ms1  <- shape_func(idresults,ION = ION)
        # if( nrow(amide_ms1) > 15000) {
        #   amide_ms1  <- shape_func(idresults,ION = ION,threshold = (2/3))
        # }


        amide_ms1  <- amide_ms1[,colnames(amide_ms1) != "X"]
        amide_path <- paste0(path,"/amide ",ion," identification")
        dir.create(amide_path)
        setwd(amide_path)



        write.table(amide_ms1,paste0("amide ",ion," ms1.csv"),sep = ",",na = "",row.names = F)
        file.copy(paste0(path,"/sample.information.csv"),amide_path)
        MetCleaning(data=paste0("amide ",ion," ms1.csv"), polarity = polar, mz.tolerance=30,rt.tolerance=60, qc.outlier.filter=FALSE, subject.outlier.filter=FALSE)

        #data_filter for neg-dele-iso.csv, pos-dele-iso.csv
              filter_func <- function(data,ION){
                data <- data[,colnames(data) != "polarity"]
                colnames(data) <- sub("mz","mzmed",colnames(data))
                colnames(data) <- sub("rt","rtmed",colnames(data))
                data$name <- str_replace_all(data$name,paste0("_",ION),"")
                data$isotopes <- str_replace_all(data$isotopes,'\\[\\d+\\]',"")   #isotopes:[M]—&""
                data <- subset(data,data$isotopes == "[M]+"|data$isotopes == ""|data$isotopes == "[M]-")

                # 空值处理
                for (q in 1:length(inputname$name)) {
                    data[,inputname$name[q]] <- ifelse(data[,inputname$name[q]]==0,NA,data[,inputname$name[q]])
                }
                # 样本种如果有一个空值，就去掉这一行
                if(FALSE){
                    k <- 1
                    tmp <- data
                    for (x in 1:nrow(data)){
                        m <- 0
                        sample_1 <- data[x,colnames(data) %in% inputname$name]
                        if (any(is.na(sample_1))){
                            m <- m+1
                        }
                        if (m==0){
                            tmp[k,] <- data[x,]
                            k <- k+1
                        }
                    }
                    data <- tmp[1:(k-1),]
                }
                # 用knn方法对数据进行NA值填充
                
                if(TRUE){
                    library(impute)
                    #knndf = data.frame()
                    knnlist = list()
                    #data=preProcess(data,method="knnImpute",k=5)
                    samplegroup = unique(inputname$group[which(inputname$group!="QC")])
                    samplename = c()
                    for(eachgroup in samplegroup){
                        eachgroupsample = data[,colnames(data) %in% inputname[inputname$group==eachgroup,]$name]
                        knngroupample = impute.knn(as.matrix(eachgroupsample))$data
                        #knndf=cbind(knndf,as.data.frame(knngroupample))
                        knnlist[[eachgroup]] = knngroupample
                        samplename = c(samplename,colnames(knngroupample))
                    }
                    knndf = data.frame(knnlist)
                    colnames(knndf) = samplename
                    for(eachcol in colnames(knndf)){
                        # names = strsplit(eachcol,"\\.")[[1]]
                        # groupname = names[1]
                        # samname = paste(names[2:length(names)],collapse="-")
                        # print(samname)
                        data[,eachcol] = knndf[,eachcol]
                        }

                }



                QC <-data[,colnames(data) %in% inputname[inputname$group== "QC",]$name]
                QC[QC =="N/A"] <- NA
                QC[QC =="NA"] <- NA
                # 计算RSD(RSD=STDEV/Average,stdev=sd,average=mean)
                RSD <- function(x){
                  m <- mean(x,na.rm=TRUE)
                  s <- sd(x,na.rm=TRUE)
                  RSD <- s/m
                  return(RSD=RSD)
                }
                QC_RSD <- apply(QC,1,RSD)
                data$RSD<- QC_RSD
                loc <- grep("isotopes",colnames(data))
                data <- data.frame(data[,1:(loc-1)],data[,colnames(data) %in% inputname$name],RSD =data[,ncol(data)],data[,loc:(loc+14)],check.names = F)
                data <- data %>% dplyr::arrange(RSD,desc(isotopes))

                FilterByRsd = function(data){
                    nnum = nrow(data)
                    less05 = sum(data$RSD>0.5)
                    lassnum = nnum - less05

                    if(lassnum<=5000){
                        data = data

                    }else{
                        data = data[data$RSD<0.5,]
                    }
                    return(data)
                }
                # 根据nrow进行Rsd的过滤
                data = FilterByRsd(data)


                QC_stat1<- data[(data$isotopes == "[M]+"|data$isotopes == "[M]-") & data$RSD < 0.5,colnames(data) %in% inputname[inputname$group== "QC",]$name]
                QC_stat1_sum <- apply(QC_stat1,2,sum,na.rm =T)
                QC_stat<- data[data$isotopes == "[M]+"|data$isotopes == "[M]-",colnames(data) %in% inputname[inputname$group== "QC",]$name]
                QC_stat_sum <- apply(QC_stat,2,sum,na.rm =T)
                percent30 <- max(QC_stat1_sum/QC_stat_sum)
                feature_numb <- nrow(data)
                meta_numb <- nrow(data[data$hits.forward_zhumetlib != "",])
                record <- c()
                record <- c("ION",ION)
                record <- rbind(record,c("percent30", percent30))
                record <- rbind(record,c("feature_numb",feature_numb))
                record <- rbind(record,c("meta_numb",meta_numb))
                report <- paste0(path,"/POS_report_info.txt")
                write.table(record,file=paste0(path,"/",ION,"_report_info.txt"),sep="\t",na=" ",row.names = FALSE, col.names =FALSE,quote=FALSE)
                if(file.exists(report )){
                  record1 <- read.table(report,header = F,stringsAsFactors = F,sep = "\t",quote = "")
                  record_out <- left_join(record1,as.data.frame(record),by = "V1")
                  write.table(record_out,file=paste0(path,"/report_info.xls"),sep="\t",na=" ",row.names = FALSE, col.names =FALSE,quote=FALSE)
                }
                return(data)
            }
        file_data_after_pre <- paste0(amide_path,"/data_after_pre.csv")
        data_after_pre <- read.csv(file_data_after_pre,sep=",",header=TRUE,encoding='UTF-8',check.names=F,stringsAsFactors = FALSE)
        colnames(data_after_pre)[grep("^QC\\d+$",colnames(data_after_pre))] <- str_replace_all(colnames(data_after_pre)[grep("^QC\\d+$",colnames(data_after_pre))] ,"^QC","QC-")
        dele_iso <- filter_func(data_after_pre,ION = ION)
        write.table(dele_iso,paste0(path,"/",ion,"-dele-iso.csv"),sep = ",",na = "",row.names = F)
}

data_func(ION ="POS")
data_func(ION ="NEG")
