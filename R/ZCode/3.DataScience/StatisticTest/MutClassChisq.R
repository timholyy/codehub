#' @TODO 使用卡方检验计算突变与分类变量的关联显著性
#' @param input 输入矩阵，需要有以下几列
#   Tumor_Sample_Barcode Hugo_Symbol cluster Variant_Classification
# 1    P-0024731-T01-IM6      PIK3CB           1      Missense_Mutation
# 2    P-0024731-T01-IM6        TP53           1      Missense_Mutation
# 3    P-0024731-T01-IM6        TP53           2      Missense_Mutation
# 4    P-0024731-T01-IM6     PIK3C2G           2      Missense_Mutation
# 5    P-0024731-T01-IM6       AXIN1           3      Missense_Mutation
# 6    P-0024731-T01-IM6      RECQL4           3           In_Frame_Del
#' @param interest_genes 感兴趣的基因向量，要与genes 指示的列的gene identifier一致
#' @param mutType 突变类型
#' @param genes 突变基因
#' @param patients 样本ID
#' @param class 样本类别
#' @returnType data.frame

MutClassChisq <- function(input=NULL, interest_genes=unique(input$Hugo_Symbol), mutType="Variant_Classification", genes="Hugo_Symbol", patients="Tumor_Sample_Barcode", class ="cluster"){
    #将基因突变信息转换为01值
    input$mut_num <- 1
    input$mut_num[which(is.na(input[, mutType]))] <- 0

    #样本类别统计
    input[, class] <- as.factor(input[, class])
    class_mat <- unique(input[, c(patients, class)])

    chisq_res <- c()
    for(g in interest_genes){
        temp_input <- input[which(input[, genes] == g),]
        mut_sample <- tapply(temp_input$mut_num, temp_input[, class], sum)
        #可能存在有些基因没有在某一类别中发生突变的情况
        mut_sample[is.na(mut_sample)] <- 0
        wt_sample <- table(class_mat[, class]) - mut_sample
        count_mat <- rbind(mut_sample, wt_sample)

        #计算理论频数矩阵
        rs <- rowSums(count_mat)
        cs <- colSums(count_mat)
        theo_count_mat <- rbind(rs[1]/sum(count_mat)*cs, rs[2]/sum(count_mat)*cs)

        if(sum(count_mat) > 40){
		    if(all(theo_count_mat > 5)){
			# 1）一般情况下使用卡方检验即可（总样本数N=n1+n2+n3+n4> 40且理论频数n1、n2、n3、n4均大于等于5）。R：chisq.test(rbind(c(n1,n2),c(n3,n4)), 2, 2), correct=F)。
			p <- chisq.test(count_mat, correct = FALSE)$'p.value'
		    }
		    if(sum(theo_count_mat <= 5) == 1){
			# 2）若四格表中其中一个数的理论频数ni<5，但N>=40，则使用连续性修正的卡方检验。R：chisq.test(rbind(c(n1,n2),c(n3,n4)), 2, 2), correct=T)。
			p <- chisq.test(count_mat, correct = FALSE)$'p.value'
		    }
		    if(sum(theo_count_mat < 5) > 1 || any(theo_count_mat < 1)){
			# 3）若两个或两个以上理论频数小于5，N > 40，则可以使用Fisher精确检验（也可以用修正的卡方检验，选择结果好的那个，一般Fisher精确检验会更好些）。如果四格表中个数差异太过明显，两种方法结果都不太好，则可以考虑其他方法，如随机抽取。R：fisher.test(rbind(c(n1,n2),c(n3,n4)), 2, 2))
			# 4）其中一个理论频数小于1，用Fisher精确检验更准确。R：fisher.test(rbind(c(n1,n2),c(n3,n4)), 2, 2))
			p <- fisher.test(count_mat)$'p.value'
		    }
	    }else{
		# 4）N<40时，或者其中一个理论频数小于1，用Fisher精确检验更准确。R：fisher.test(rbind(c(n1,n2),c(n3,n4)), 2, 2))
		p <- fisher.test(count_mat)$'p.value'
	    }
        chisq_res <- c(chisq_res, p)  
        print(which(interest_genes == g))  
    }
    names(chisq_res) <- interest_genes
    return(round(chisq_res, 3))
}