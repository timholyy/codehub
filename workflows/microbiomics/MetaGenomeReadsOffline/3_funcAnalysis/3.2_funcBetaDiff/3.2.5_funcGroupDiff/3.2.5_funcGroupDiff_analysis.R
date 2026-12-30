#!/usr/bin/env Rscript

set.seed(666)

suppressPackageStartupMessages(library(vegan))
suppressPackageStartupMessages(library(RJSONIO))
suppressPackageStartupMessages(library(tidyfst))
suppressPackageStartupMessages(library(dplyr))

path_join <- function(path1, path2) {
  return(paste(path1, path2, sep = "/"))
}
main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  map <- path_join(mapdir, map)
  map <- read.table(map, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", colClasses = 'character')
  input <- paste0(database, "_", level, "_", abundance, ".tsv")
  for(test in test_a){
    for(method in method_a){
      outfile<-paste0("funcGroupDiff_",database,"_",level,"_",method,"_",test)
      #df <- read.table(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, quote = "", row.names = NULL)
      #df <- df[, which(colnames(df) %in% map[, 1])]
      df <- fread(path_join(indir, input), check.names = F, sep = "\t",stringsAsFactors = F)
      df <- select(df,map[,1])
      list2 <- list()
      for(i in unique(map[,3])){
        cell_g = t(map[which(map[,3] %in% i),][,2])
        list1 <- sum(df[, which(colnames(df) %in% cell_g[1,])])
        list2 <- c(list2,list1)
      }  
      if(0 %in% list2){
        a = list(messages = "各分组的丰度数据存在总和为0的情况,做不了该分析")
        write.table(a, file = paste0(outdir,"/",outfile,".tsv"), sep = "\t", col.names = F, row.names = F, quote = F)
        #json_df <- toJSON(a,pretty=TRUE)
        #cat(json_df,file=paste0(outdir,"/funcGroupDiff_data.json"))
      } else {
      if (database %in% c("KEGG", "MetaCyc") && level %in% c("L1", "L2", "L3","Pathway")) {
        df_eval <- t(df)
      } else {
        df_eval <- (rrarefy(t(floor(df)), floor((min(colSums(df))) * 0.95)))
      }
      if (method == "bray_curtis") {
        df <- vegdist(df_eval, method = "bray")
      } else {
        df <- vegdist(df_eval, method = "jaccard")
      }
      p <- factor(map[,3])
      group_samples <- aggregate(map[,3], by = list(type = map[,3]), length)
      if (length(unique(p)) < 2) {
        if (test == "adonis") {
          a <- c("", "Df", "SumsOfSqs", "MeanSqs", "F.Model", "R2", "Pr(>F)")
        } else if (test == "anosim") {
          a <- c("Group1", "Group2", "Sample size", "Permutations", "R", "p-value", "q-value")
        } else {
          a <- c("Group1", "Group2", "Sample size", "Permutations", "F-value", "p-value", "q-value")
        }
        write.table(data.frame(t(a)), file = paste0(outdir, "/",outfile,".tsv"), sep = "\t", col.names = F, row.names = F, quote = F)
      } else {
        if (any(group_samples$x < 3)) {
          if (test == "adonis") {
            a <- c("", "Df", "SumsOfSqs", "MeanSqs", "F.Model", "R2", "Pr(>F)")
          } else if (test == "anosim") {
            a <- c("Group1", "Group2", "Sample size", "Permutations", "R", "p-value", "q-value")
          } else {
            a <- c("Group1", "Group2", "Sample size", "Permutations", "F-value", "p-value", "q-value")
          }
          write.table(data.frame(t(a)), file = paste0(outdir, "/",outfile,".tsv"), sep = "\t", col.names = F, row.names = F, quote = F)
        } else {
          if (test == "adonis") {
            df_a <- adonis(formula = df ~ map[,3], data = map, permutations = 999)
            output <- data.frame(round(df_a$aov.tab, digits = 4), check.names = FALSE, stringsAsFactors = FALSE)
            #write.table(output, file = paste0(outdir, "/funcGroupDiff_data.tsv"), sep = "\t", row.names = T, col.names = T, quote = F)
            output <- t(output)
            colnames(output) = c('Treat1','Residuals','Total')
            output <- rbind(colnames(output),output)
            colnames(output) = NULL
            rownames(output) = c('Table','Df', 'SumsOfSqs', 'MeanSqs', 'F.Model', 'R2', 'Pr(>F)')
            output <- t(cbind(rownames(output),output))
            output[c(2:4),c(2:7)] <- as.numeric(output[c(2:4),c(2:7)])
            colnames(output) = NULL
            write.table(output, file = paste0(outdir, "/",outfile,".tsv"), sep = "\t", row.names = F, col.names = F, quote = F)
    	# output_json = list()
            # output_json[["table_data"]] <- output
            # json_df <- toJSON(output_json,pretty=TRUE)
            # json_df <- gsub("null","\"NaN\"",json_df)
            # json_df <- stringr::str_replace_all(json_df,"\"([0-9.\\-]+)\"","\\1")
            # cat(json_df,file=paste0(outdir,"/funcGroupDiff_data.json"))
          } else if (test == "anosim") {
            df_a <- anosim(x = df, grouping = map[,3], permutations = 999)
            df <- as.matrix(df)
            df_a1 <- c("all", "_", nrow(df), df_a$permutations, round(df_a$statistic, digits = 4), round(df_a$signif, digits = 4))
            g <- as.data.frame(t(unique(map[,3])))
            if (ncol(g) > 2) {
              k <- 0
              for (i in g) {
                k <- k + 1
                for (j in g[, -c(1:k)]) {
                  map_i <- map[which(map[,3] == i), ]
                  map_j <- map[which(map[,3] == j), ]
                  map_ij <- rbind(map_i, map_j)
                  df_i <- df[which(rownames(df) %in% map_ij$SampleID), which(colnames(df) %in% map_ij$SampleID)]
                  df_b <- anosim(x = df_i, grouping = map_ij[,3], permutations = 999)
                  i <- as.character(i)
                  j <- as.character(j)
                  df_b1 <- c(i, j, nrow(df_i), df_b$permutations, round(df_b$statistic, digits = 4), round(df_b$signif, digits = 4))
                  df_a1 <- rbind(df_a1, df_b1)
                }
              }
              Q.Values <- round(p.adjust(df_a1[-1, 6], method = "fdr"), digits = 4)
              q.value <- c("_", Q.Values)
              df_a1 <- cbind(df_a1, q.value)
            }
            colnames(df_a1) <- c("Group1", "Group2", "Sample size", "Permutations", "R", "p-value", "q-value")
            df_a1 <- rbind(colnames(df_a1), df_a1)
            colnames(df_a1) <- NULL
            write.table(df_a1, file = paste0(outdir, "/",outfile,".tsv"), sep = "\t", row.names = F, col.names = F, quote = F)
            # output_json = list()
            # output_json[["table_data"]] <- df_a1
            # json_df <- toJSON(output_json,pretty=TRUE)
            # json_df <- stringr::str_replace_all(json_df,"\"([0-9.\\-]+)\"","\\1")
            # cat(json_df,file=paste0(outdir,"/funcGroupDiff_data.json"))
          } else if (test == "permdisp") {
            df_a <- betadisper(d = df, group = map[,3])
            df_p <- permutest(df_a, pairwise = FALSE, permutations = 999)
            df <- as.matrix(df)
            df_a1 <- c("all", "_", nrow(df), df_p$tab[1, 5], round(df_p$tab[1, 4], digits = 4), round(df_p$tab[1, 6], digits = 4))
            g <- as.data.frame(t(unique(map[,3])))
            if (ncol(g) > 2) {
              k <- 0
              for (i in g) {
                k <- k + 1
                for (j in g[, -c(1:k)]) {
                  map_i <- map[which(map[,3] == i), ]
                  map_j <- map[which(map[,3] == j), ]
                  map_ij <- rbind(map_i, map_j)
                  df_i <- df[which(rownames(df) %in% map_ij$SampleID), which(colnames(df) %in% map_ij$SampleID)]
                  df_d <- as.dist(df_i)
                  df_a <- betadisper(d = df_d, group = map_ij[,3])
                  df_p <- permutest(df_a, pairwise = FALSE, permutations = 999)
                  i <- as.character(i)
                  j <- as.character(j)
                  df_b1 <- c(i, j, nrow(df_i), df_p$tab[1, 5], round(df_p$tab[1, 4], digits = 4), round(df_p$tab[1, 6], digits = 4))
                  df_a1 <- rbind(df_a1, df_b1)
                }
              }
              Q.Values <- round(p.adjust(df_a1[-1, 6], method = "fdr"), digits = 4)
              q.value <- c("_", Q.Values)
              df_a1 <- cbind(df_a1, q.value)
            }
            colnames(df_a1) <- c("Group1", "Group2", "Sample size", "Permutations", "F-value", "p-value", "q-value")
            df_a1 <- rbind(colnames(df_a1), df_a1)
            colnames(df_a1) <- NULL
            write.table(df_a1, file = paste0(outdir, "/",outfile,".tsv"), sep = "\t", row.names = F, col.names = F, quote = F)
            # output_json=list()
            # output_json[["table_data"]]<-df_a1
            # json_df <- toJSON(output_json,pretty=TRUE)
            # json_df <- stringr::str_replace_all(json_df,"\"([0-9.\\-]+)\"","\\1")
            # cat(json_df,file=paste0(outdir,"/funcGroupDiff_data.json"))
          }
        }
      }
    }  
  }
 }
}

## 开始运行
argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  main(argv[1])
}


