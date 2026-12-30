# OK: Add comment
# 
# Author: Yun Xiao
###############################################################################
# source('/pub5/xiaoyun/Programs/Bioc/Bioinformatics/Survival/plotSurv.R');

##########################################################
##MAIN: 给定marker如何分类样本，即参数Method.group
##ref: profile.data与clinical.data的样本名字已经对应好了
##########################################################
#' 生存分析，由于生存分析主要涉及到预后markder的问题，因此，不同数量的预后marker处理方式有所不同。而且，
#' 即使是相同数目的markder，也可有不同的方法以作选择。总之：marker的数目最为重要。

#' 依据单个markers的中位值进行分类样本
#' @param profile.data 
#' @param markers 
#' @returnType 
#' @return 返回的必须是一个factor，该factor表示样本分的类别，与profile.data的样本对应
#' 
#' @author xiaoyun
#' @export
grouping.median.singleMarkers <- function(markers, #字符型向量
		profile.data, #行名为markers的名字，列名为样本名,（矩阵）
		clinical.data#行名为样本名字（data.frame），列名为表型名字，至少含有两列：time为样本的生存时间，event为样本生存的结局，可以是死亡，疾病复发，疾病进展等等，例如，表示生存状态（0表示存活，1表示死亡）；，最后一列必须为stra，是通过上面的分类函数产生的，必须是factor，特别注意，levels的第一项是HR的参考项
)
{
	# STEP: 所有函数均共享这一段，要求markers有效，且以markers为标准将样本分类 
	# ref: 
	#############################
	#处理markers
	markers <- intersect(markers, rownames(profile.data))
	if(length(markers) == 0)
	{
		stop("所选则的marker并未出现在谱数据中！")
	}
	
	#处理样本，只有共同出现的样本才保留，且样本顺序一样
	t.common_sample <- intersect(colnames(profile.data), rownames(clinical.data)) ;
	clinical.data <- clinical.data[t.common_sample, ] ;
	profile.data <- profile.data[, t.common_sample]

	
	# STEP: 依据特定的方法将样本分类，并添加到clinical.data数据集stra中
	# ref: 
	#############################
	#由于只有一个marker，直接转换成向量
	profile.markers <-profile.data[markers, ];
	#将样本分成两类，第一类1为小于等于阈值，第二类2为高于阈值，并且限定levels，方便后续计算
	t.name <- c(paste("High",markers), paste("Low",markers))
	t.cutoff <- median(profile.markers);
	clinical.data$stra <- factor(t.name[as.numeric(profile.markers <= t.cutoff) + 1], levels=t.name);
	return(clinical.data)
}

#' 依据两个markers的中位值进行分类样本
#' @param markers 
#' @param profile.data 
#' @param clinical.data 
#' @param groups 一共分为四类，分别指向每一类，如果具有相同的数字，则属于同一类
#' @returnType 
#' @return 
#' 
#' @author xiaoyun
#' @export
grouping.median.twoMarkers <- function(markers, profile.data, clinical.data, groups=list(High.High=1, High.Low=2, Low.High=3, Low.Low=4))
{
	
	# STEP: 所有函数均共享这一段，要求markers有效，且以markers为标准将样本分类 
	# ref: 
	#############################
	#处理markers
	markers <- intersect(markers, rownames(profile.data))
	if(length(markers) == 0)
	{
		stop("所选则的marker并未出现在谱数据中！")
	}
	
	#处理样本，只有共同出现的样本才保留，且样本顺序一样
	t.common_sample <- intersect(colnames(profile.data), rownames(clinical.data)) ;
	clinical.data <- clinical.data[t.common_sample, ] ;
	profile.data <- profile.data[, t.common_sample]
	
	
	# STEP: 依据特定的方法将样本分类，并添加到clinical.data数据集stra中
	# ref: 
	#############################                                                                                                                  
	profile.markers1 <-profile.data[markers[1], ];
	profile.markers2 <-profile.data[markers[2], ];
	
	t.name1 <- c(paste("High",markers[1]), paste("Low",markers[1]))
	t.name2 <- c(paste("High",markers[2]), paste("Low",markers[2]))
	
	names(groups) <- c(paste(t.name1[1], t.name2[1], sep="&"), 
			paste(t.name1[1], t.name2[2], sep="&"),
			paste(t.name1[2], t.name2[1], sep="&"),
			paste(t.name1[2], t.name2[2], sep="&")
			)
	t.cutoff1 <- median(profile.markers1);
	t.cutoff2 <- median(profile.markers2);
	
	t.stra1 <- factor(t.name1[as.numeric(profile.markers1 <= t.cutoff1) + 1], levels=t.name1);
	t.stra2 <- factor(t.name2[as.numeric(profile.markers2 <= t.cutoff2) + 1], levels=t.name2);
	
	#如果直接分为四类
	t.stra <- paste(t.stra1, t.stra2, sep="&");
	
	#根据设定的类别将相同group的合并
	t.groups <- tapply(names(groups), unlist(groups), function(x) x)
	
	for(i in 1:length(t.groups))
	{
		t.stra[t.stra %in% t.groups[[i]]] <- paste(t.groups[[i]], collapse=" | ")
	}
	
	clinical.data$stra <- factor(t.stra)
	
	return(clinical.data)
}

#' 基于层次聚类的样本分类，该函数会首先画一张聚类图，以便确认样本类
#' @param markers 
#' @param profile.data 
#' @param clinical.data 
#' @param num.groups 分类的数目
#' @returnType 
#' @return 
#' 
#' @author xiaoyun
#' @export
grouping.cluster.multipleMarkers <- function(markers, profile.data, clinical.data, num.groups)
{
	# STEP: 所有函数均共享这一段，要求markers有效，且以markers为标准将样本分类 
	# ref: 
	#############################
	#处理markers
	markers <- intersect(markers, rownames(profile.data))
	if(length(markers) == 0)
	{
		stop("所选则的marker并未出现在谱数据中！")
	}
	
	#处理样本，只有共同出现的样本才保留，且样本顺序一样
	t.common_sample <- intersect(colnames(profile.data), rownames(clinical.data)) ;
	clinical.data <- clinical.data[t.common_sample, ] ;
	profile.data <- profile.data[, t.common_sample]
	
	
	# STEP: 依据特定的方法将样本分类，并添加到clinical.data数据集stra中
	# ref: 
	#############################                              
	profile.markers <- profile.data[markers, ]
	hcutree <- cutree(hclust(dist(t(profile.markers))),k=num.groups)
	t.stra <- factor(paste("Cluster", hcutree[colnames(profile.data)], sep=" "));
	
	t.cols <- rainbow(num.groups)
	heatmap(profile.markers, scale="column", ColSideColors=t.cols[hcutree[colnames(profile.data)]], labRow=NA, labCol=NA)
	
	
	clinical.data$stra <- factor(t.stra)
	
	return(clinical.data)
}


grouping.kmean.multipleMarkers <- function(markers, profile.data, clinical.data, num.groups)
{
	
}


#' 特别注意的是：由于我们提供的markers可能不存在谱数据中，因此，程序内部先进行了取交集得到的markers，才是用于后续分析的真正的markders
#' @param clinical.data #行名为样本名字（data.frame），列名为表型名字，至少含有两列：time为样本的生存时间，event为样本生存的结局，
#' 可以是死亡，疾病复发，疾病进展等等，例如，表示生存状态（0表示存活，1表示死亡）；除了这些还可以包含其他的表型信息，例如age
#' （但是，如果具有其他的表型列，那么该函数会自动利用那些表型信息完成multiple cox PH模型），最后一列必须为stra，是通过上面的分类函数产生的，
#' 必须是factor，特别注意，levels的第一项是HR的参考项。time必须按天进行计算
#' @param interval 在所规定的时间单位基础上（例如年，月等），我们绘制km曲线的X轴（时间轴）的间隔，非常重要的参数，涉及到返回结果中哪些时候的生存率
#' @param unit.date 特别注意，我们临床数据中的生存时间必须是以天为单位，如果不是以天为单位，此处只能选择"day"
#' 。如果是，那么我们可以进一步重新定义新的时间单位。这样显示在KM曲线中的基础时间单位为所设定的单位了。interval参数与该参数有关
#' @param main 画图中的main
#' @param survival.type KM曲线的Y坐标
#' @returnType 
#' @return KM曲线；并且返回所定义时间间隔上的生存率（lower与upper分别表示 95%的置信区间）；
#' log rank test p值；同时返回单因素的cox PH模型；如果clinical.data包含其他表型列，还会返回多因素的cox PH模型（lower与upper分别表示 95%的置信区间）
#' 
#' @author xiaoyun
#' @export
SurvivalAnalysis <- function(clinical.data,
		upper.time=NULL, #请务必按天计算, 超过多少时间的样本去除，例如计算5-year生存率
		interval=NULL, #按时间单位计算
		unit.date=c("year", "month", "week", "day"),#所用生存时间的单位,
		main=NULL,
		survival.type=c("Overall Survival", "Progress Free Survival")#整体生存率，还是无进展生存时间等，该参数只是告诉我们当前一些存在的主流生存分析类型，影响图像的Y轴
		) 
{

	require(survival);
	
	survival.type <- survival.type[1]
	unit.date <- unit.date[1]
	
	#select the form of date 
	xSL <- data.frame(xScale=c(1,7,30,365.25),xLab=c("Days","Weeks","Months","Years"), stringsAsFactors=FALSE)
	switch(unit.date, year={xScale <- 365.25;}, month={xScale <- 30;}, week={xScale <- 7;}, day={xScale <- 1})
	xLab <- xSL[which(xSL[,1]==xScale),2]
	

	t.results <- list()
	
	#去除包含NA的行
	clinical.data <- clinical.data[!apply(clinical.data, 1, function(x) any(is.na(x))),]
	if(!is.null(upper.time))
	{
		clinical.data <- clinical.data[clinical.data$time <= upper.time,]
	}
	
	
	#将样本分成类
	t.name <- levels(clinical.data$stra);
	t.col <- rainbow(length(t.name))
	t.event <- tapply(clinical.data$event, clinical.data$stra, function(x) sum(x==1))
	t.name.text <- paste(t.name, " (", t.event, " events)", sep="");
	
	#绘制Kaplan Meier Curves
	km.curves <- survfit(Surv(time, event)~stra, data=clinical.data);
	
	# STEP: 每组的中位生存时间
	# ref: 
	#############################
	#特别注意：如果又NA值，表示50%生存率没有办法交集到特定的曲线
	#R compute the confidence interval for the median using the method of Brookmeyer and Crowley (1982) 
	#based on inverting a sign test (Therneau, T., personal communication, September 23, 2008). The 
	#estimates of the lower and upper limit may be obtained by drawing a horizontal line at 0.5 on the
	#vertical axis （即y轴）, and drawing a perpendicular line to the x-axis at the points where the 
	#horizontal line intersects the confidence intervals. NA or inf is reported where the horizontal line
	#does not intersect a confidence interval.
	temp <- survival:::survmean(km.curves, rmean="none")$matrix;
	t.median <- temp[,"median"]
	t.lcl <- temp[,"0.95LCL"]
	t.ucl <- temp[,"0.95UCL"]
	t.lcl[is.na(t.lcl)] <- "not reached";
	t.ucl[is.na(t.ucl)] <- "not reached";
	t.median.text <- paste(paste("Median", survival.type), 
		paste(t.name,", ", t.median, " ", unit.date, " ", "(95% CI, ", t.lcl, "-", t.ucl, ")", sep="", collapse="\n"), sep="\n"
	)

	# STEP: 完成 log rank test 
	# ref: 如果完成多条曲线的比较，需要进行FDR校正（或者采用Bonferroni correction）
	#############################
	temp <- survdiff(Surv(time, event)~stra, data=clinical.data);
	test.logrank <- pchisq(temp$chisq, length(t.name)-1, lower.tail=F);
	t.logrank.text <- paste("P=", round(test.logrank, digits=3), " by log-rank test", sep="")

	

	tt.results <- plot.survfit.xiao(km.curves, col=t.col, ylab=survival.type, main=main, lwd=2, 
			cex.lab=0.9, mark.time=FALSE, xscale=xScale,
			xlab=paste("Time (", unit.date, ")", sep=""),
			interval=interval);
	t.results$SurvivalRate <- tt.results;
	t.results$test.logrank <- test.logrank;
	
	
	#由于后面的风险比，是一个相对值，就是将levels的第二个 vs. levels的第一个
	legend("topright", t.name.text, lty=1, col=t.col, bty="n", xpd=TRUE);
	
	
	# STEP: 风险比（univar cox）
	# ref: t.name中的第一个表示基础类，其他类分别与基础类计算风险比
	#############################
	temp <- summary(coxph(Surv(time, event)~stra, data=clinical.data));
	if(class(temp$coefficients) == "matrix"){
		
		t.HR <- round(temp$coefficients[ ,2], digits=2);
		t.p <- round(temp$coefficients[ ,5], digits=2);
		t.HR.lcl <- round(temp$conf.int[ ,3], digits=2);
		t.HR.ucl <- round(temp$conf.int[ ,4], digits=2);
		t.HR.lcl[is.na(t.HR.lcl)] <- "not reached";
		t.HR.ucl[is.na(t.HR.ucl)] <- "not reached";
		
		tt.results <- cbind(HR=t.HR, lower=t.HR.lcl, upper=t.HR.ucl, pValue=t.p);
		tt.results <- rbind("reference", tt.results)
		rownames(tt.results) <- t.name
		t.results$UniCoxPH <- tt.results
		t.HR.text <- NULL;
		#t.HR.text <- paste("Hazard ratio (", t.name[-1], " vs. ", t.name[1], "), ", t.HR, " (95% CI, ", t.HR.lcl, "-", t.HR.ucl, ")", sep="", collapse="\n")
		
	}
#	else{
#		t.HR <- round(temp$coefficients[2], digits=2);
#		t.p <- round(temp$coefficients[5], digits=2);
#		t.HR.lcl <- round(temp$conf.int[3], digits=2);
#		t.HR.ucl <- round(temp$conf.int[4], digits=2);
#		t.HR.lcl[is.na(t.HR.lcl)] <- "not reached";
#		t.HR.ucl[is.na(t.HR.ucl)] <- "not reached";
#		t.HR.text <- paste("Hazard ratio (", t.name[2], " vs. ", t.name[1], "), ", t.HR, " (95% CI, ", t.HR.lcl, "-", t.HR.ucl, "), P=", t.p, sep="")
#	}
	
	# STEP: 风险比（multivar cox）
	# ref: t.name中的第一个表示基础类，其他类分别与基础类计算风险比
	#############################
	temp.name <- setdiff(colnames(clinical.data), c("time", "event", "stra"));
	if(length(temp.name) != 0)
	{
		t1 <- eval(parse(text=paste("coxph(Surv(time, event)~stra+", paste(temp.name, collapse="+"),", data=clinical.data)", sep="")))
		temp <- summary(t1)	
	}
	if(class(temp$coefficients) == "matrix"){
		
		t.HR <- round(temp$coefficients[ ,2], digits=2);
		t.p <- round(temp$coefficients[ ,5], digits=2);
		t.HR.lcl <- round(temp$conf.int[ ,3], digits=2);
		t.HR.ucl <- round(temp$conf.int[ ,4], digits=2);
		t.HR.lcl[is.na(t.HR.lcl)] <- "not reached";
		t.HR.ucl[is.na(t.HR.ucl)] <- "not reached";
		
		tt.results <- cbind(HR=t.HR, lower=t.HR.lcl, upper=t.HR.ucl, pValue=t.p);
		tt.results <- rbind("reference", tt.results)
		rownames(tt.results) <- c(t.name,temp.name)
		t.results$MultiCoxPH <- tt.results
		
	}
	
	#在中间显示中位生存信息
	temp <- par("usr");
	text((temp[2]-temp[1])*0.5, 0.8, adj=0.5, labels=t.median.text, cex=0.8);
	#text((temp[2]-temp[1])*0.5, 0.6, adj=0.5, labels=t.HR.text, cex=0.8);
	text(0, 0, pos=4, labels=paste(t.HR.text, t.logrank.text, sep="\n"));
			
	return(t.results)
}




#exprsFile <- "E:\\tempWorkSpace\\yuanshi\\Final Data\\median\\1-median.txt";
#phenoFile <- "E:\\tempWorkSpace\\yuanshi\\Final Data\\clin\\clin-1.txt";
#
#plotSurvival <- function(genes, phenoFile, exprsFile)
#{
#	e1 <- read.table(exprsFile, stringsAsFactors=FALSE, header=FALSE, sep=",", row.names=2);
#	e1 <- e1[,-1];
#
#	e2 <- as.matrix(e1[rownames(e1) %in% genes,]);
#
#
#	#ClusteMatrix.2(as.matrix(e4[rownames(e4) %in% c(M1),]), 
#	#		key=FALSE, ColSideColors=rainbow(2)[k1$cluster])
#	
#	
#	ph1 <- read.table(phenoFile, head=TRUE, stringsAsFactors=FALSE);
#	
#	t.index <- !(is.na(ph1[,2]) | is.na(ph1[,3]));
#	e3 <- e2[, t.index];
#	ph2 <- ph1[t.index,];
#
#	k1 <- kmeans(t(e3), 2, 1000);
#	
#	
#	library(pamr)
#	
#	k2 <- k1$cluster
#
#	pamr.plotsurvival(k2, ph2[,2], ph2[,3]);
#}

#cate <- c(1:7, 9:10, 12:13, 15:16);
#par(mfrow=c(3,5))
#for(i in cate)
#{
#	exprsFile <- paste("E:\\tempWorkSpace\\yuanshi\\Final Data\\median\\", i, "-median.txt", sep="",
#			collapse="");
#	phenoFile <- paste("E:\\tempWorkSpace\\yuanshi\\Final Data\\clin\\clin-", i, ".txt", sep="",
#			collapse="");
#	plotSurvival(c(M1, M2), phenoFile, exprsFile);
#}
#This trial tested the hypothesis that the combination of anastrozole and fulvestrant would delay the development of progressive disease in postmenopausal women with HR-positive metastatic breast cancer. Progression-free survival was significantly longer with the combination therapy than with anastrozole alone. The median progression-free survival was 13.5 months (95% confidence interval [CI], 12.1 to 15.1) in the group that received anastrozole alone and 15.0 months (95% CI, 13.2 to 18.4) in the group that received the combination therapy. - See more at: http://blogs.nejm.org/now/index.php/anastrozole-and-fulvestrant-in-breast-cancer/2012/08/03/#sthash.EmvMTS25.dpuf
#
#		The PFS of patients with EGFR mutations was analyzed and compared with that of wild-type EGFR patients (Table 2). As expected, patients with EGFR mutations demonstrated longer survival times than did those with wild-type EGFR. The median PFS in EGFR mutation-positive patients was 12.6 months (95% CI, 2.2 - 19.9); meanwhile, PFS in patients with wild-type EGFR was 2.1 months (95% CI, 1.0 - 5.5), and that in patients with unknown-type EGFR was 3.9 months (95% CI, 1.0 - 11.1).
#
#				As shown in Figure 3, Kaplan-Meier analysis re-vealed a survival advantage for patients with EGFR mutations, compared with patients lacking EGFR mutations.
#
#The median OS in patients with EGFR mutations was not yet reached: however, median OS in patients with wild-type and unknown-type EGFR was 9.2 months (95% CI, 2.3 - 14.9) and 12.3 months (95% CI, 1.1 - not reached), respectively (Table 2). Statistically significant differences in OS were detected between patients with and without mutations (P = 0.0115). However, no significant difference was noted between patients with un-known status and those with wild-type EGFR.
#
