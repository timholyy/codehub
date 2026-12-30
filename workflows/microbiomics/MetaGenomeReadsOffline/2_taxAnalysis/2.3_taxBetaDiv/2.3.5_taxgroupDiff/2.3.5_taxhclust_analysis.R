#!/usr/bin/env Rscript

set.seed(666)

#suppressPackageStartupMessages(library(vegan))
#suppressPackageStartupMessages(library(dplyr))
#suppressPackageStartupMessages(library(RJSONIO))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(RJSONIO)))
suppressWarnings(suppressMessages(library(data.table)))

## 用于测试
# source("input/4.3_hclust_default.conf")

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
  map <- path_join(mapdir, map)
  map <- read.table(map, sep = "\t", header = T, stringsAsFactors = F, check.names = F, quote = "", colClasses = 'character')
  input <- paste("taxa_table_", level, "_RC.tsv", sep = "")
  #df <- read.table(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, quote = "", row.names = 1)
  df <- fread(path_join(indir, input), check.names = F, sep = "\t", header = T, stringsAsFactors = F, data.table=F)
  row.names(df) <- df[,1]
  df[,1] <- NULL 
  df <- df[, which(colnames(df) %in% map[, 1])] 
  level <- as.data.frame(t(rrarefy(t(df), floor((min(colSums(df))) * 0.95))))
  for(method in method_a){
    for(test in test_a){
      if (method == "bray_curtis") {
        df <- vegdist(t(level), method = "bray") %>% as.matrix()
      } else {
        df <- vegdist(t(level), method = "jaccard") %>% as.matrix()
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
        write.table(data.frame(t(a)), file = paste0(outdir, "/taxGroupDiff_",method,"_",test,".tsv"), sep = "\t", col.names = F, row.names = F, quote = F)
      } else {
        if (any(group_samples$x < 3)) {
          if (test == "adonis") {
            a <- c("", "Df", "SumsOfSqs", "MeanSqs", "F.Model", "R2", "Pr(>F)")
          } else if (test == "anosim") {
            a <- c("Group1", "Group2", "Sample size", "Permutations", "R", "p-value", "q-value")
          } else {
            a <- c("Group1", "Group2", "Sample size", "Permutations", "F-value", "p-value", "q-value")
          }
          write.table(data.frame(t(a)), file = paste0(outdir, "/taxGroupDiff_",method,"_",test,".tsv"), sep = "\t", col.names = F, row.names = F, quote = F)
        } else {
          if (test == "adonis") {
            df_a <- adonis(formula = df ~ map[,3], data = map, permutations = 999)
            output <- data.frame(round(df_a$aov.tab, digits = 4), check.names = FALSE, stringsAsFactors = FALSE)
             output <- t(output)
             colnames(output) <- c('Treat1','Residuals','Total')
             output <- rbind(colnames(output),output)
             colnames(output) <- NULL
             rownames(output) <- c('','Df', 'SumsOfSqs', 'MeanSqs', 'F.Model', 'R2', 'Pr(>F)')
             output <- cbind(rownames(output),output)
             output<-t(output)
             colnames(output) <- NULL
    	 write.table(output, file = paste0(outdir, "/taxGroupDiff_",method,"_",test,".tsv"), sep = "\t", row.names = F, col.names = F, quote = F)
    	# output_json=list()
            # output_json[["table_data"]]<-output
            # json_df <- toJSON(output_json,pretty=TRUE)
            # json_df <- gsub("null","NaN",json_df)
            # json_df <- stringr::str_replace_all(json_df,"\"([0-9.\\-]+)\"","\\1")
            # cat(json_df,file=paste0(outdir,"/taxgroupDiff_data.json"))
          } else if (test == "anosim") {
            df_a <- anosim(x = df, grouping = map[,3], permutations = 999)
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
            if (length(unique(map[,3]))== 2){
              name <- c("Group", "_", "Sample size", "Permutations", "R", "p-value")
            } else {
              name <- c("Group1", "Group2", "Sample size", "Permutations", "R", "p-value", "q-value")
            }
            df_a1 <- rbind(name, df_a1)
            colnames(df_a1) <- NULL
            write.table(df_a1, file = paste0(outdir, "/taxGroupDiff_",method,"_",test,".tsv"), sep = "\t", row.names = F, col.names = F, quote = F)
            # output_json=list()
            # output_json[["table_data"]]<-df_a1
            # json_df <- toJSON(output_json,pretty=TRUE)
            # json_df <- stringr::str_replace_all(json_df,"\"([0-9.\\-]+)\"","\\1")
            # cat(json_df,file=paste0(outdir,"/taxgroupDiff_data.json"))
          } else if (test == "permdisp") {
            df_d <- as.dist(df)
            df_a <- betadisper(d = df_d, group = map[,3])
            #  df_a <- TukeyHSD(df_a,ordered = TRUE)
            df_p <- permutest(df_a, pairwise = FALSE, permutations = 999)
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
            if (length(unique(map[,3]))== 2){
              name <- c("Group", "_", "Sample size", "Permutations", "F-value", "p-value")
            } else {
              name <- c("Group1", "Group2", "Sample size", "Permutations", "F-value", "p-value", "q-value")
            }
            df_a1 <- rbind(name, df_a1)
            write.table(df_a1, file = paste0(outdir, "/taxGroupDiff_",method,"_",test,".tsv"), sep = "\t", row.names = F, col.names = F, quote = F)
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
