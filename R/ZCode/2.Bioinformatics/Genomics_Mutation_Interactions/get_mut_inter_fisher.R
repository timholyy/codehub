#' @TODO 利用列联表检验识别突变共发生和互斥
#' @param  mutationMat 输入的突变矩阵，要求具有行名和列名，其中行为基因，列为样本
# > head(mutationMat)
#        P192709 P192710 P192664 P193154 P193193 P193262 P193353 P193202 P193383
# SMO          1       0       0       0       0       0       0       0       0
# ATR          1       0       0       0       0       0       0       0       0
# TET2         1       0       1       0       0       0       0       0       0
# CIC          1       0       0       0       0       0       0       0       0
# GRIN2A       1       0       0       0       0       0       0       0       0
# RUNX1        1       0       0       0       0       0       0       0       0
#' @param  outfile 输出的上三角热图文件路径
#' @param  min_count 设定最少突变数，只对突变数大于min_count的基因进行检验
#' @returnType data.frame
#' @return 检验结果，包括 odds ratio, pvalue
# > head(res)
#             oddsratio      pvalue
# EGFR_KMT2C  0.6578947 0.641701796
# EGFR_SETD2  0.8571429 1.000000000
# EGFR_HGF          Inf 1.000000000
# EGFR_TP53   1.2500000 1.000000000
# EGFR_MAP2K1 0.0000000 0.007786429
#'
#' @author ZGX

get_mut_inter_fisher <- function(mutationMat=NULL, outfile=NULL, min_count=2){
    # 提取突变数大于min_count的基因
    ex_idx <- which(rowSums(mutationMat)>min_count)
    if(length(ex_idx)>0){
        mutationMat_sub <- mutationMat[ex_idx, ]
        # 获取检验基因组合
        test_genes <- rownames(mutationMat_sub)
        test_gene_combn <- combn(test_genes, 2)
        res_list <- list()
        for(comb_set_idx in 1:dim(test_gene_combn)[2]){
            # 构建检验四格表
            test_table <- matrix(NA, nrow=2, ncol=2)
            rownames(test_table) <- paste0(test_gene_combn[1, comb_set_idx], c("_MUT", "_WT"))
            colnames(test_table) <- paste0(test_gene_combn[2, comb_set_idx], c("_MUT", "_WT"))
            # 计算both突变和野生的数量，并赋值
            test_table_tmp <- table(rowSums(t(mutationMat_sub[test_gene_combn[, comb_set_idx], ])))
            test_table[1, 1] <- test_table_tmp["2"]
            test_table[2, 2] <- test_table_tmp["0"]
            # 计算只在一个样本中突变的数量，并赋值
            test_table_tmp2 <- table(mutationMat_sub[test_gene_combn[1, comb_set_idx], ]-mutationMat_sub[test_gene_combn[2, comb_set_idx], ])
            test_table[1, 2] <- test_table_tmp2["1"]
            test_table[2, 1] <- test_table_tmp2["-1"]
            # 四格表中是否有NA
            na_idx <- which(is.na(test_table))
            if(length(na_idx)>0)
                test_table[na_idx] <- 0
            # 统计检验，计算odd_ratio和pvalue
            res_tmp <- getChisqTest(testTable=test_table)
            res_list[[comb_set_idx]] <- as.data.frame(res_tmp[c("oddsratio", "pvalue")])
        }
        res <- Reduce("rbind", res_list)
        rownames(res) <- apply(test_gene_combn, 2, paste, collapse="_")
        # 是否输出热图
        if(!is.null(outfile)){
            # 提取检验的基因名
            gene_names <- unique(unlist(strsplit(rownames(res), split="_")))
            # 构建热图矩阵以及匹配的pvalue矩阵
            heatmap_arr <- matrix(NA, nrow=length(gene_names), ncol=length(gene_names))
            pvalue_arr <- matrix(NA, nrow=length(gene_names), ncol=length(gene_names))
            rownames(heatmap_arr) <- colnames(heatmap_arr) <- gene_names
            rownames(pvalue_arr) <- colnames(pvalue_arr) <- gene_names
            # 提取索引
            heatmap_arr_idx <- Reduce("rbind", strsplit(rownames(res), split="_"))
            for(i in 1:dim(heatmap_arr_idx)[1]){
                heatmap_arr[heatmap_arr_idx[i, 1], heatmap_arr_idx[i, 2]] <- res[i, "oddsratio"]
                pvalue_arr[heatmap_arr_idx[i, 1], heatmap_arr_idx[i, 2]] <- res[i, "pvalue"]
                heatmap_arr[heatmap_arr_idx[i, 1], heatmap_arr_idx[i, 1]] <- 1
                pvalue_arr[heatmap_arr_idx[i, 1], heatmap_arr_idx[i, 1]] <- 1
            }
            # log2 转换
            log2heatmap_arr <- log2(heatmap_arr)
            # 替换其中的无穷大
            if(length(which(log2heatmap_arr==Inf))>0)
                log2heatmap_arr[which(log2heatmap_arr==Inf)] <- 1000
            if(length(which(log2heatmap_arr==(-Inf)))>0)
                log2heatmap_arr[which(log2heatmap_arr==(-Inf))] <- -1000
            # 设置热图颜色
            heat_colors <- colorRampPalette(c("blue", "white", "white", "red"))(30)
            color_breaks <- seq(-4, 4, length=31)
            # 输出
            pdf(outfile)
            print(pheatmap(mat=t(log2heatmap_arr), color=heat_colors, breaks=color_breaks, cluster_rows=FALSE, cluster_cols=FALSE))
            dev.off()
        }
        return(res)
    }else{
        return(NA)
    }
}


