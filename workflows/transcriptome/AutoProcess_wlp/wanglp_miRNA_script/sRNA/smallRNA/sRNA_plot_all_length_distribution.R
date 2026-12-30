library(hash)
library(ggplot2,lib.loc="/home/transcriptome/Work/Shenl/bin/R.lib")

#library(ggplot2)
library(reshape2)
library(grid)
library(scales)
argv <- commandArgs(TRUE)
config <- argv[1]
target_dir <- argv[2]
    
    h <- hash()
    build_hash <- function(ve){
        groups <- strsplit(ve[3], split = ';')[[1]]
        sapply(groups, function(x) h[[x]] = ifelse(has.key(x, h), paste(h[[x]], ve[1], sep = ';'), ve[1]))
    }
    cf <- read.table(config, sep = '\t', stringsAsFactors = F, header = F)
    apply(cf, 1, build_hash)
    #get *.count
    pathes <- cf[,1]
    #A closure
    get_part_of_table <- function(selected_col){
        function(path){
            file_name = paste0(path, '.count')
            file_name <- dir(path = target_dir, pattern = file_name, 
                          recursive = T, include.dirs = T, full.names = T)[1]
            df <- read.table(file_name, sep = "\t", header = T, 
                            stringsAsFactors = F, check.names = F)
            unlist(df[, selected_col])
        }
    }
    total <- sapply(pathes, get_part_of_table(2))
    unique <- sapply(pathes, get_part_of_table(3))
    
    plot_len_dis <- function(mt, label){
        mt <- as.data.frame(mt)
        one_file <- dir(path = target_dir, pattern = ".count", 
                        recursive = T, include.dirs = T, full.names = T)[1]
        df <- read.table(one_file, sep = '\t', header = T, 
                         stringsAsFactors = F, check.names = F, colClasses = 'character')
        df <- df[, 1, drop = F]
        #将属于一组的序列数相加
        for (group in keys(h)){
            df[[group]] <- 0
            samples <- strsplit(h[[group]], split = ';')[[1]]
                for (sample in samples){
                    df[[group]] <- df[[group]] + mt[[sample]]
                }
        }
        me <- melt(df, id = 'Length')
        qplot(data = me, x = Length, y = value, fill = variable, 
              geom = 'histogram', stat = 'identity', position = 'dodge', width = 0.75) +
            ylab(paste(label, ' reads', sep = ' ')) + scale_y_continuous(labels = scientific) +
            theme(legend.title = element_blank())
        ggsave(paste0('all_', label, '_length_ditribution.pdf'), width = 10, height = 7)
    }
    plot_len_dis(total, 'Total')
    plot_len_dis(unique, 'Unique')

