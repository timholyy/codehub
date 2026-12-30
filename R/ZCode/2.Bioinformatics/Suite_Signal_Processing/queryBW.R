# #' @TODO 基于bigwig文件，计算给定区间对的信号
# #' @param bwfiles bigwig文件
# #' @param which.gr 输入区间
# #' @param 
# #' @returnType
# #' @return
# #'
# #' @author ZGX
# queryBW <- function(bwfiles, which.gr, colnames="score", aggregate.function=mean, return.coverage=FALSE, multicore=FALSE, ...){
# 	#由于import.bw函数会考虑到which.gr的seqlevels，即使该which.gr没有某些chr，因此很容易报错。
# 	#修正which.gr的seqlevels
# 	seqlevels(which.gr) <- unique(as.character(seqnames(which.gr)))

# 	####################################START######################################
# 	# SUMMARY : read bigwig from a specific GRanges
# 	#
# 	library(rtracklayer);

# 	if(!multicore){
# 		#each file and then each region
# 		for(t.file in bwfiles){
# 			print(t.file);
# 			t.bwf <- BigWigFile(t.file);
# 			t.bgs <- BigWigSelection(ranges=which.gr, colnames=colnames);
# 			#return signals for each base, then we should calculate an ingetrative score for each regions
# 			t.data <- import.bw(t.bwf, asRangedData=FALSE, selection=t.bgs);

# 			if(return.coverage){
# 				return(coverage(t.data, weight = t.data$score))
# 			}

# 			#从GR对象中取出返回的scores，get scores for each base (or region) in the BW file
# 			#得到的是区间还是单个碱基，依赖于建立bw文件时的窗口，如果为1bp那就是单碱基，如果是窗口，则就是与which.gr重叠的窗口并附有分值
# 			temp <- values(t.data)[[colnames]];

# 			#assign each base (or region) in the BW file to each region
# 			t1 <- findOverlaps(t.data, which.gr);
# 			#using aggregate function to calculate the antegrative function for the regions
# 			t2 <- tapply(queryHits(t1), subjectHits(t1), function(x){
# 						return(aggregate.function(temp[x], ...));
# 					});

# 			t3 <- vector(length=length(which.gr));
# 			t3[as.numeric(names(t2))] <- t2;
# 			#some regions could get any signals, so make them the score of NA
# 			t3[as.numeric(setdiff(as.character(1:length(which.gr)), names(t2)))] <- NA;

# 			values(which.gr)[[basename(t.file)]] <- t3;
# 		}
# 	}else{
# 		library(multicore);
# 		temp <- mclapply(bwfiles, function(t.file){
# 					print(t.file);
# 					t.bwf <- BigWigFile(t.file);
# 					t.bgs <- BigWigSelection(ranges=which.gr, colnames=colnames);
# 					t.data <- import.bw(t.bwf, asRangedData=FALSE, selection=t.bgs);

# 					if(return.coverage){
# 						return(coverage(t.data, weight = t.data$score))
# 					}

# 					temp <- values(t.data)[[colnames]];

# 					t1 <- findOverlaps(t.data, which.gr);

# 					t2 <- tapply(queryHits(t1), subjectHits(t1), function(x){
# 								return(aggregate.function(temp[x], ...));
# 							});

# 					#t3 <- t2[as.character(1:length(which.gr))];
# 					t3 <- vector(length=length(which.gr));
# 					t3[as.numeric(names(t2))] <- t2;
# 					t3[as.numeric(setdiff(as.character(1:length(which.gr)), names(t2)))] <- NA;

# 					return(t3);

# 				})
# 		temp <- as(do.call(cbind, temp), "DataFrame");
# 		colnames(temp) <- basename(bwfiles);
# 		values(which.gr) <- cbind(values(which.gr), temp);
# 	}


# 	return(which.gr);
# 	#
# 	######################################END######################################

# }
