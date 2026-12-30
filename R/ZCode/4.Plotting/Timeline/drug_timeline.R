#' @TODO 绘制TCGA的患者药物使用图谱
#' @param  outfile, 输出文件路径
#' @returnType
#' @return
#'
#' @author ZGX
#
###############################################################################
#source('/pub5/xiaoyun/Programs/Bioc/Annotation/loadData.R')
#' 绘制TCGA患者药物图谱
#' @param TCGA.phe TCGA对象的表型对象
#' @param outputDir 输出文件目录
#' @param correctDrugName.file  手动校正TCGA患者用药的药物名字后文件所在路径
#' @param withoutCorrectDrugName 默认不进行校正药物名，但由于TCGA患者用药的药名较为混乱，故，一般推荐先进行药物名字的校正，需要先运行另一个函数CorrectDrugName.TCGA ()产生出一个文件，然后对该文件的药物名字进行校正
#' @param tag.time 显示在用药图谱中的特定时长标记
#' @param pdf.height 用药图谱pdf文件的高度，特别重要，当你观察的患者越多时，呈现该图谱的panel也应该也高，推荐为=(患者个数/10）*4
#' @param pdf.width
#' @returnType
#' @return
#' 一个list对象(包含两个元素)，第一个为list(drug_replace),其中每一个元素代表一个样本的用药情况(四列的matrix: 药名，治疗方法，用药起始时间，终止时间)，这里的药名是经过drugbank数据库统一了的官方名字
#' 第二个为data.frame(drug_union), 含有四列数据(oriDrugName：原始药物名字；correctDrugName：手动校正的药物名字; subject_drug: drugbank数据库中的名字; lable_changed:是否在drugbank数据库中有匹配【0,1二值】)
#' @author xiaoyun
#' @export
drugProfile <- function(TCGA.phe, outputDir, correctDrugName.file=NULL, withoutCorrectDrugName=TRUE, tag.time=60, pdf.height=7, pdf.width=7)
{


	###1)与drugbank的药物名进行统一
	temp <- unit.drugName(TCGA.phe=TCGA.phe, correctDrugName.file=correctDrugName.file, withoutCorrectDrugName=withoutCorrectDrugName)

	###2) 绘制用药图谱
	#得到三个pdf文件,首先是药物使用频数和平均用药时间的统计；然后是主图-drug timeline;最后是药物的图例
	plotDrugProfile(TCGA.phe=TCGA.phe, drug_split=temp[[1]], tag.time=tag.time, out.file=outputDir,
			pdf.height=pdf.height, pdf.width=pdf.width)
	return(temp)
}




##########################################################
##MAIN: 完成混乱药物名字的校正
##ref:
##########################################################

#' 完成混乱药物名字的校正
#' @param TCGA.phe TCGA对象里的表型对象
#' @param outputDir 输出两列的文件，第一列是来自TCGA的药物名字，第二列是空白,用以手动校正第一列药名(注意：校正完毕后，需要自行读入文件，两列均是字符向量)
#' @param internal 如果为TRUE，返回preprocess.drug()函数进行简单预处理后的得到的一个list对象(drug_split, follow_drug)，否则返回其他；默认为FALSE
#' @param withoutCorrectDrugName 如果为TRUE，返回两列一样的矩阵，否则输出一个两列的文件；默认为TRUE，即不校正
#' @returnType
#' @return
#'
#' @author xiaoyun
#' @export
CorrectDrugName.TCGA <- function(TCGA.phe, outputDir=NULL, internal=FALSE, withoutCorrectDrugName=TRUE)
{
	###1)需要用药时间与整体生存时间
	#获得表型信息中的用药数据
	drug <- TCGA.phe$drug
	#获得表型信息中的随访和最终状态的数据
	follow.OS <- TCGA.phe$follow.OS
	#两组数据的每一行注释的是同一个样本,合并成一个data.frame类型的数据
	follow_drug <- cbind(drug, follow.OS[,-1]);

	###2）简单预处理药物使用信息
	preprocess.obj <- preprocess.drug(follow_drug=follow_drug)#list,两个元素(drug_split,follow_drug)
	drug_split <- preprocess.obj[[1]]

	#首先将list所有元素组合成一个matrix,行名为样本名字
	total <- NULL
	for(j in 1:length(drug_split)){
		datas <- drug_split[[j]]
		rownames(datas)<- rep(names(drug_split)[j],dim(datas)[1])
		total <- rbind(total,datas)
	}

	if(internal)
	{
		return(preprocess.obj);
	}else{
		if(!withoutCorrectDrugName){
			###3）输出去冗余并从小到大排序的药物名字进行手工校正
			write.table(cbind(oriDrugName=sort(unique(total[,1])), correctDrugName=""), file=file.path(outputDir, "follow_drug.txt"), sep="\t", quote=F, col.names=TRUE, row.names=F);
			return(NULL)
		}else{
			return(cbind(oriDrugName=unique(total[,1]), correctDrugName=unique(total[,1])));
		}

	}

}



#数据预处理；去掉药物信息或vital_status缺失的样本及用药时间或药名为"[Not Available]"或治疗时间均为负值药物信息，去掉生存时间为小于等于0或NA的样本，并将time_end不小于0的药物的time_start赋为0
#输入: follow_drug: data.frame 来自TCGA数据对象的药物相关的表型矩阵(所有病人的用药情况及最终状态和随访时间)
#输出: 如果最终一个样本都不剩则打印"Wrong,there is not eligible sample!"，否则分割药物，并返回返回一个list对象，第一个元素为list(drug_split,每一个元素代表一个样本的用药情况(四列的matrix: 药名，治疗方法，用药起始时间，终止时间)；第二个元素为data.frame(follow_drug,预处理(去除NA和0)之后的六列:"bcr_patient_barcode" ,"drug", "vital_status", "last_contact_days_to", "death_days_to", "follow_days"
preprocess.drug <- function(follow_drug)
{
    #去掉drug列或vital_status列为NA的样本，follow_drug每一列都是character型
    locs <- which(is.na(follow_drug$drug) | is.na(follow_drug$vital_status))
    if(length(locs) > 0)
    {
        follow_drug <- follow_drug[-locs,]
    }

	#多加一列总的随访时间,如果vital_status为"Alive",last_contact_days_to为总随访时间;反之,death_days_to为总随访时间
    num <- dim(follow_drug)[1]
	if( num > 0 ){
    follow_days <- NULL
    for(i in 1:num){
        death_alive <- follow_drug$vital_status[i];
        total_contact <- as.numeric( follow_drug$last_contact_days_to[i] );
        death_days <- as.numeric( follow_drug$death_days_to[i] );
        if(death_alive=="Alive"){ total_follow <- total_contact; }else{ total_follow <- death_days }
        follow_days <- c(follow_days,total_follow)#记录随访时间
		}
    follow_drug <- cbind(follow_drug,follow_days)
	#去掉生存时间为小于等于0或NA的样本
	locs.follow.NA <- which( is.na( follow_drug$follow_days ) | follow_drug$follow_days <= 0 )
		if(length(locs.follow.NA) > 0)
		{
        follow_drug <- follow_drug[-locs.follow.NA,]
		}
	}
	#如果最终一个样本都不剩则打印Wrong，否则分割药物，并返回drug_split_NA和预处理(去除NA和0)之后的follow_drug
	if( dim(follow_drug)[1] == 0){
	print("Wrong,there is not eligible sample!")
	return(NULL)
		}else{
		#将每一个样本的对应的drug列的数据先按";"劈开,然后再按"_"劈开重新写为矩阵，并去掉时间或药名为"[Not Available]"或治疗时间均为负值药物信息，同时按照time_start进行升序排序
		drug_split <- strsplit(follow_drug$drug,split=";")
		names(drug_split) <-  follow_drug$bcr_patient_barcode
		drug_split_NA <- list(0)
		index <- 1
		for(i in 1:length(drug_split)){
        further_split <- unlist(strsplit(drug_split[[i]],split="_"))
        #将每一个样本对应的药物进一步分割形成矩阵，作为list的元素
        matrixs <- matrix(further_split,ncol=4,byrow=T)
        #去掉时间或药物名字为"[Not Available]"的药物信息
        loc <- which(matrixs[,3]=="[Not Available]" | matrixs[,4]=="[Not Available]" | matrixs[,1]=="[Not Available]")#并集
        if(length(loc) > 0){
            ddd <- matrixs[-loc,]
            matrixs <- matrix(as.character(ddd),ncol=dim(matrixs)[2])#矩阵只有一行时是向量，一行都没有还是矩阵类型
			}else{matrixs <- matrixs}
			#加一段对治疗时间均为负值的药物信息去掉#####
			loc_negative <- which(as.numeric(matrixs[,3]) < 0 & as.numeric(matrixs[,4]) < 0)
			if(length(loc_negative) > 0){
            ccc <- matrixs[-loc_negative,]
            matrixs <- matrix(as.character(ccc),ncol=dim(matrixs)[2])#矩阵只有一行时是向量，一行都没有还是矩阵类型
				}else{matrixs <- matrixs}
			#对于一个药物都没保留的情况，需判断dim()[1]是否大于0,然后按照time_start排序
			if(dim(matrixs)[1] > 0 ){
            frames <- as.numeric(matrixs[,3])
            #排序
            frames_sort1 <- matrixs[order(frames),]#矩阵只有一行是向量，不再是矩阵
            frames_sort2 <- matrix(as.character(frames_sort1),ncol=dim(matrixs)[2])
            #将只有起始时间是负值的赋值为"0",终止时间为不小于0
            frames_sort2[,3][which(as.numeric(frames_sort2[,3]) < 0)] <- "0"#向量可以不用判断locs的长度是否大于0，矩阵需要
            drug_split_NA[[index]] <- frames_sort2#将最终处理得到的4列矩阵赋给drug_split_NA
            names(drug_split_NA)[index] <- names(drug_split)[i]
            index <- index+1
			}
		}
		if( class(drug_split_NA[[1]])== "numeric"){
			print("Wrong,there is not eligible sample!")
			return(NULL)
			}else{
			return(list(drug_split=drug_split_NA,follow_drug=follow_drug));
			}
	}
}

#' 绘制药物图谱
#' @param TCGA.phe TCGA对象里的表型对象
#' @param drug_split unit.drugName返回对象的第一个元素
#' @param tag.time 标记出的每个患者的特定时间（虚线显示）
#' @param out.file 输出的pdf文件
#' @param pdf.statistic.height 基本统计信息pdf 高宽
#' @param pdf.statistic.width
#' @param pdf.height 用药图谱信息pdf 高宽
#' @param pdf.width
#' @param pdf.legend.width 图例信息pdf 高宽
#' @param pdf.legend.height
#' @returnType
#' @return
#'
#' @author xiaoyun
#' @export
plotDrugProfile <- function(TCGA.phe, drug_split, tag.time=60, out.file,
		pdf.height=7, pdf.width=7,
		pdf.statistic.height=7, pdf.statistic.width=7,
		pdf.legend.width=7, pdf.legend.height=7)
{
    ###1)统计药物的用药频率及每一种药的用药周期
    #首先还是将drug_split所有元素转为matrix存储
    total <- NULL
    for(j in 1:length(drug_split)){
        datas <- drug_split[[j]]
        rownames(datas)<- rep(names(drug_split)[j],dim(datas)[1])
        total <- rbind(total,datas)
    }
    #drug_names <- unique(total[,1])#17
    #统计信息，用药频数(从大到小)，用药周期
    drug_frequency <- sort(table(total[,1]),decreasing=T)
    drug_names <- names(drug_frequency)
	#每一种药物使用时长
    drug_time <- sapply(1:length(drug_names), function(x){
        loc <- which(drug_names[x]==total[,1]);
        time_range <- as.numeric(total[,4][loc])-as.numeric(total[,3][loc])+1;
		return(time_range);
    })
    names(drug_time) <- drug_names
    pdf(file=file.path(out.file,"1.DrugBasicInformation.pdf"),height=pdf.statistic.height,width=pdf.statistic.width)
    par(lwd=2,las=2)
	par(mfrow=c(2,1))
    barplot(drug_frequency, ylab="drug_frequency",col=rainbow(length(drug_names)))
    boxplot(drug_time, ylab="drug_time_range", col=rainbow(length(drug_names)))
    dev.off()
	#获得简单数据预处理后的整体生存时间
	preprocess.obj <- CorrectDrugName.TCGA(TCGA.phe=TCGA.phe, internal=TRUE);
	follow_drug <- preprocess.obj[[2]];

    ###2)提取能够用来画图的follow_drug样本
    match_loc <- match(names(drug_split),follow_drug$bcr_patient_barcode)
    plot_follow <- follow_drug[match_loc,]
    plot_follow_sort <- plot_follow[order(plot_follow[,6]),]#按total_follow时间,即第六列排序

	###3)药物配色和阴影线的角度
	drug_num <- length(drug_names)
	if( drug_num ==1 ){
		colos <- c(rgb(152,152,152,alpha=125,maxColorValue=255))
		angles <-  c(0,90,150,60,0)[1:drug_num]
		}else if ( drug_num <= 5 ){
			colos <- c(rgb(152,152,152,alpha=125,maxColorValue=255),rainbow(drug_num-1))
			angles <-  c(0,90,150,60,0)[1:drug_num]
			}else{
			#1)配色
			#用药次数最多的药物颜色为具有透明度的灰色，其他为彩虹色
			colos <- c(rgb(152,152,152,alpha=125,maxColorValue=255),rainbow(drug_num-1))
			#2)阴影线
			#在1到59度间产生除去top5的度数
			a <- seq(1,59,length.out=(drug_num-5))
			#随机抽一半的度数，向上取整
			b <- sample(a,ceiling((drug_num-5)/2))
			#另外一半旋转90度
			c <- b+90
			bc <- rbind(b,c)
			#如果是奇数，要去掉bc的最后一个元素
			if((drug_num-5)/2==ceiling((drug_num-5)/2)){angles <- as.vector(bc)}else{angles <- as.vector(bc)[-(length(bc))]}
			angles <-  c(0,90,150,60,0,angles)
			}

    names(colos) <- drug_names
    names(angles) <- drug_names
    ###4)画药物谱
	pdf(file=file.path(out.file,"2.DrugProfile.pdf"),height=pdf.height,width=pdf.width)
    par(lwd=2,las=2,yaxs="i")
    num <- dim(plot_follow_sort)[1]
    plot(c(-1,2),c(0,(num+3)),type="n",ann=F,axes=F,xlim=c(-0.1,1.1))
    #follow_time_changed <- NULL
    for(i in 1:num){
        #####先画一个箭头
        arrows(0,i,0.5,i,code=1,angle=90,col="black")
        death_alive <- plot_follow_sort$vital_status[(num+1-i)]
        total_follow <- as.numeric(plot_follow_sort$follow_days[(num+1-i)])
        if(death_alive=="Alive"){angle=45 }else{angle=90}
        arrows(0.5,i,1,i,code=2,angle=angle,col="black",length=0.25/4)
        #画矩形框
        patient <- plot_follow_sort$bcr_patient_barcode[(num+1-i)]
        drugs <- drug_split[[patient]] #取出第i个样本对应的drug信息
        ###加一段替换total_follow的代码##########
        #max_time <- max(as.numeric(drugs[,4]))
        #if(max_time > total_follow){total_follow <- max_time}
        #follow_time_changed <- c(follow_time_changed,total_follow)
        #########################################
        pre_end_set <- c(-1)
        for(k in 1:dim(drugs)[1]){
            drug_name <- drugs[,1][k]
            time_start <- as.numeric(drugs[,3])[k]/total_follow
            time_end <- as.numeric(drugs[,4])[k]/total_follow
            #对应药物预先设定的颜色和阴影的倾斜角度提取
            col_name <- colos[which(names(colos)==drug_name)]
            angle_name <- angles[which(names(angles)==drug_name)]
            ##对时间有交集的药物信息处理，并且用药次数最多的药物选择有透明度的灰色背景
            if(drug_name==drug_names[1])#使用次数最高的药物
            {
                densitys=NULL
            }else{densitys=15}
            #用max_end来记录之前所有time_end的最大值
            max_end <- max(pre_end_set)
            if(time_end <= max_end){
                #画真正需要画的矩形
                polygon(rep(c(time_start,time_end),each=2),c(i-0.4,i+0.4,i+0.4,i-0.4),angle=angle_name,density=densitys,col=col_name,border="black")
            }else if(time_start < max_end)
            {
                polygon(rep(c(time_start,max_end),each=2),c(i-0.4,i+0.4,i+0.4,i-0.4),angle=angle_name,density=densitys,col=col_name,border="black")
                #用白色来覆盖矩形范围内的黑色线条
                polygon(rep(c(max_end,time_end),each=2),c(i-0.4,i+0.4,i+0.4,i-0.4),col="white",border="black")
                polygon(rep(c(max_end,time_end),each=2),c(i-0.4,i+0.4,i+0.4,i-0.4),angle=angle_name,density=densitys,col=col_name,border="black")
            }else
            {
                polygon(rep(c(time_start,time_end),each=2),c(i-0.4,i+0.4,i+0.4,i-0.4),col="white",border="black")
                #画真正需要画的矩形
                polygon(rep(c(time_start,time_end),each=2),c(i-0.4,i+0.4,i+0.4,i-0.4),angle=angle_name,density=densitys,col=col_name,border="black")
            }
            #把当前的time_end加到pre_end_set中
            pre_end_set <- c(pre_end_set,time_end)
        }
        #最后加一条虚线标记特定的天数
        lines(c(tag.time/total_follow,tag.time/total_follow),c(i-0.4,i+0.4),lty=2,lwd=2)
    }
    #最右和最左边加坐标轴
    axis(side=4,pos=1.05,at=c(1:num),labels=rev(plot_follow_sort$follow_days))
    #axis(side=4,pos=1.05,at=c(1:num),labels=follow_time_changed)
    axis(side=2,pos=-0.05,at=c(1:num),labels=rep("OPT",num))
    #添加标签
    text(c(0,tag.time/as.numeric(plot_follow_sort$follow_days[1])),rep(num+0.8,2),labels=c("Surgery",paste(tag.time,"Days",sep=" ")),pos=c(4,2))
    text(1.05,num+0.8,labels="Days of Follow Up",pos=4)
    text(-0.05,num+0.8,labels="Debulking Status",pos=2)
    #箭头
    arrows(0.8,num+2,1,num+2,code=2,angle=90,col="black",length=0.05)
    arrows(0.8,num+2+0.3,1,num+2+0.3,code=2,angle=45,col="black",length=0.05)
    text(c(0.8,0.8),c(num+2,num+2+0.3),labels=c("Dead","Alive"),pos=2)
    dev.off()
    ###5)画图例
    pdf(file=file.path(out.file,"3.DrugLegend.pdf"),width=pdf.legend.width, height=pdf.legend.height)
    par(lwd=2,las=2,yaxs="i")
    num <- length(drug_names)
    plot(c(-1,2),c(0,(num+1)),type="n",ann=F,axes=F,xlim=c(0,1))
    for( j in 1:num){
        time_start <- 0
        time_end <- 0.25
        m <- num+1-j
        drug_name <- drug_names[m]
        if(drug_name==drug_names[1])#使用次数最高的药物
        {
            densitys=NULL
        }else{densitys=15}
        polygon(rep(c(time_start,time_end),each=2),c(j-0.4,j+0.4,j+0.4,j-0.4),angle=angles[m],density=densitys,col=colos[m],border="black")
        text(0.25,j,labels=drug_names[m],pos=4)
		}
    dev.off()
	return(NULL)
}


#利用drugbank数据库统一药物名字；对于在drugbank数据库中有匹配的药物赋予标签为1，否则为0
#输入:
#TCGA.phe：TCGA对象里的表型对象
#correctDrugName.file：手动校正TCGA患者用药的药物名字后文件所在路径
#withoutCorrectDrugName：是否校正药物名，默认不进行校正药物名
#输出:
#一个list对象(包含两个元素)，第一个为list(drug_replace),其中每一个元素代表一个样本的用药情况(四列的matrix: 药名，治疗方法，用药起始时间，终止时间)，这里的药名是经过drugbank数据库统一了的官方名字
#第二为data.frame(drug_union), 含有四列数据(oriDrugName：原始药物名字；correctDrugName：手动校正的药物名字; subject_drug: drugbank数据库中的名字或手动校正之后的药物名字; lable_changed:是否在drugbank数据库中有匹配【0,1二值】)
unit.drugName <-  function(TCGA.phe, correctDrugName.file=NULL, withoutCorrectDrugName=TRUE)
{
	preprocess.obj <- CorrectDrugName.TCGA(TCGA.phe=TCGA.phe, internal=TRUE)
	drug_split <- preprocess.obj[[1]]

	#提取已经存好的药物名字来自drugbank
    #drug_name_extract <- IPD("drugbank");
	drugName.file="/pub5/xiaoyun/Jobs/temp/SYY/Pictures/drugbank/drug_name.RData"
	drug_name_extract <- get(load(file=drugName.file))

	if(!withoutCorrectDrugName){
		#读取校正好的药物名字
		drug_names <- read.table(correctDrugName.file, sep="\t", stringsAsFactors=FALSE, header=TRUE)
	}else{
		drug_names <- CorrectDrugName.TCGA(TCGA.phe=TCGA.phe, withoutCorrectDrugName=TRUE)
	}

    #一个一个药物名字检查,获取官方药物名字
    drug_name_change <- sapply(drug_names[,2], function(x){
        query <- x
        #在从drugbank中提取出来的名字中匹配查询药物，返回一个向量
        subject <- sapply(drug_name_extract,function(x){
            if(is.element(query,unique(x)))
            {
                subject <- x[1]
            }else
            {
                subject <- 0
            }
            return(subject)
        },simplify=T)
        #去掉返回标签为0的，为drugbank数据库中未匹配的药物
        subject <- subject[-which(subject=="0")]
        if(length(subject)>=1)
        {
            #对匹配到drugbank信息的药物,以逗号分隔连成一个字符串,并赋予标签1
            subject <- paste(subject,collapse=",")
            label <- 1
        }else
        {
            #对没匹配到drugbank信息的药物,分别按/,()分割药物，最后没有匹配到的话就返回手动校正之后的药物名字,并赋予标签0
            #subject <- query
            #先按斜线切割一次
            query_bias <- unlist(strsplit(query,split="/",fixed=T))
            #按空格加(再分割一次
            query_bracket <- unlist(strsplit(query_bias,split=" (",fixed=T))
            #再按)分割一次
            query_right_bracket <- unlist(strsplit(query_bracket,split=")",fixed=T))
            subject <- sapply(drug_name_extract,function(x){
                if(length(which(is.element(query_right_bracket,unique(x)))) > 0)
                {
                    subject <- x[1]
                }else
                {
                    subject <- 0
                }
                return(subject)
            },simplify=T)
            #去掉返回标签为0的，为未匹配的药物
            subject <- subject[-which(subject=="0")]
            if(length(subject)>=1)
            {
                #对匹配到drugbank信息的药物,以逗号分隔连成一个字符串,并赋予标签1
                subject <- paste(subject,collapse=",")
                label <- 1
            }else
            {
                subject <- query
                label <- 0
            }
        }

		return(c(subject,label))
		})
    drug_union <- data.frame(drug_names,subject_drug=drug_name_change[1,],lable_changed=drug_name_change[2,],stringsAsFactors=F)
    #write.table(drug_union,file=paste(out.file,"drug_union.txt",sep=""),col.names=T,row.names=F,sep="\t",quote=F)
    #返回需要进行替换官方名字的药物所在的行
    final_index <- NULL
    for(i in 1:dim(drug_union)[1]){
        if(drug_union[i,1] != drug_union[i,3])
        {
            index <- i
        }else
        {
            index <- NULL
        }
        final_index <- c(final_index,index)
    }
    #将原来的drug_split数据中相应的药物进行替换,以统一药物
    if(length(final_index) > 0){
        #提取需要替换的药物
        query_drug <- drug_union[,1][final_index]
        #提取需要替换药物对应的目标药物
        subject_drug <- drug_union[,3][final_index]
        #下面对每一个drug_split元素寻找需要替换的药物并进行替换
        drug_replace <- lapply(drug_split,function(x){
            for(l in 1:length(query_drug)){
                locs <- which(x[,1]==query_drug[l])
                if(length(locs) > 0)
                {
                    x[,1][locs] <- subject_drug[l]
                }#将统一的drug_name替换原来的drug_name
                else
                {
                    x[,1] <- x[,1]}
            }
            return(x)
        })
    }else
    {
        drug_replace <- drug_split
    }
    return(list(drug_replace=drug_replace, drug_union=drug_union))
}
