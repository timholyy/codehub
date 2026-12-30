#' @TODO 进行非负矩阵分解
#' @param  input, 输入的矩阵，行为特征，列为样本。注意，因为NMF是一种线性降维的方法，因此数据分布不要太偏，例如表达谱的话可以log2(TPM+1)
#' @param  outfile, 输出NMF各种指标的图
#' @param  rank_space, rank的搜索空间
#' @param  nrun, 每个rank计算多少次,以获得比较稳定的结果，实际使用30次并不够，建议更大的值
#' @param  thread, 并行的线程数
#' @returnType list
#' @return nmf_res, rank_opt_coph
#
#' @author ZGX
#
get_nmf_res <- function(input=NULL, outfile=NULL, rank_space=2:8, seed = NULL, nrun = 100, thread=4, cluster_res=FALSE){
    library(NMF)
    # nmf输入的矩阵，行为特征，列为样本
    nmf_res <- nmf(x=input, rank=rank_space, seed=seed, nrun = nrun, .options=paste0("p", thread))
    pdf(outfile)
    print(plot(nmf_res))
    dev.off()
    # We select values of k where the magnitude of the cophenetic correlation coefficient begins to fall
    # Ref: Metagenes and molecular pattern discovery using matrix factorization
    coph <- nmf_res$measures$cophenetic
    coph_diff <- coph[-length(coph)]-coph[-1]
    rank_opt <- which.max(coph_diff)+1
    if(cluster_res){
        # 提取最优rank
        opt_rank_name <- as.character(rank_opt)
        # 提取最优NMF结果
        nmf_res_opt <- nmf_res$fit[[opt_rank_name]]
        # 提取最优特征集合
        feat_opt_idx <- extractFeatures(object=nmf_res_opt, method = "max", format = "list", nodups = TRUE)
        feat_opt_idx <- as.numeric(na.omit(unique(unlist(feat_opt_idx))))
        feat_opt <- rownames(input)[feat_opt_idx]
        # 构建聚类结果
        nmf_cluster_opt <- nmf(input[feat_opt, ], rank = as.numeric(rank_opt), seed = seed)
        #, method = "lee") 
        group <- predict(nmf_cluster_opt)
        # table(group)
        # 提出亚型
        data_group <- data.frame(Sample=names(group), Group=group)
        return(list(nmf_res=nmf_res, rank_opt_coph=rank_opt, feat_opt=feat_opt, group_opt=data_group))
    }else{
        return(list(nmf_res=nmf_res, rank_opt_coph=rank_opt))
    }
}



# 3.2 Consensus Non-negative matrix factorization for cancer subtype identification

# Non-negative matrix factorization (CNMF, 2004), as an effective dimension reduction method, was used in distinguishing molecular patterns for high-dimensional genomic data and provided a powerful method for class discovery. We apply the NMF package to execute the non-negative matrix factorization for the cancer genomic dataset. So this method allows users to input the number of core-CPUs for parallel processing.

# ### The input dataset is single gene expression matrix.
# data(GeneExp)
# result=ExecuteCNMF(GeneExp,clusterNum=3,nrun=30)

# ### The input dataset is multi-genomics data as a list
# data(GeneExp)
# data(miRNAExp)
# GBM=list(GeneExp=GeneExp,miRNAExp=miRNAExp)
# result=ExecuteCNMF(GBM,clusterNum=3,nrun=30)

