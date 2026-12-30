#' @TODO 一致性聚类
#' @param input 数值型矩阵，要求行为特征，列为样本
# > head(input[,1:10])
#        P175489 P175711 P176525 P178412 P178414 P178901 P179118 P179500 P180599
# A24          1       0       0       0       1       1       0       1       1
# A02          0       1       0       0       1       0       1       1       0
# A03          1       1       1       1       0       1       1       0       1
# A01          0       0       1       0       0       0       0       0       0
# A01A03       0       0       1       0       0       0       0       0       0
# A01A24       0       0       0       0       0       0       0       0       0

#' @param outDir, 注意这里需要写成 "/path/out_dir"
# 最后面不要有"/"
#' @param maxK, 最大类别数
#' @param reps, 子抽样次数
#' @param pItem, 子抽样抽取多少比例的样本 (0-1]
#' @param pFeature, 子抽样使用多少比例的特征 (0-1]
#' @param clusterAlg, 聚类方法, hc .etc
#' @param distance, 距离计算方法
#' @param corUse，在使用基于相关性的距离进行聚类时，使用全部观测值
#' @param get_optk, 是否返回最优聚类数k
#' @param opt_heatmap, 是否输出最优聚类的热图结果。注意，如果特征数很多的时候（例如整个表达谱20000个基因），不要将此参数设置为TRUE
#' @returnType list
#' @return 两个元素都是list，分别是一致性聚类结果res_ConsensusClusterPlus，及其评估res_calcICL
#'
#' @author ZGX
#
getConsensusCluster <- function(input=NULL, outDir=NULL, maxK=8, reps=1000, pItem=0.8, pFeature=1, clusterAlg="hc", distance=c("euclidean", "pearson", "spearman"), innerLinkage="complete", corUse="complete.obs", get_optk=TRUE, opt_heatmap=FALSE){
    checkDir(outDir)
    library(ConsensusClusterPlus)
    if(!is.matrix(input)){
        print("Input is not a matrix, convert it to matrix class")
        input <- as.matrix(input)
    }
    # Ref: ConsensusClusterPlus: a class discovery tool with confidence assessments and item tracking. Bioinformatics. 2010
    # Note that we implement consensus clustering with innerLinkage="complete". 
    # We advise against using innerLinkage="average" which is the default value in this package as average linkage is not robust to outliers.
    results_ConsensusClusterPlus <- ConsensusClusterPlus(input, title=outDir, maxK=maxK, reps=reps, 
        pItem=pItem, pFeature=pFeature, clusterAlg=clusterAlg, distance=distance[1], innerLinkage=innerLinkage, plot="pdf", corUse=corUse)
    # ConsensusClusterPlus returns a list of length maxK.  Each element
    #  is a list containing consensusMatrix (numerical matrix),
    #  consensusTree (hclust), consensusClass (consensus class
    #  asssignments).  ConsensusClusterPlus also produces images.
    #
    # More details for CDF and delta area of CDF, were described in "Ref: Consensus Clustering:A Resampling-Based Method 
    # for Class Discovery and Visualization of GeneExpression Microarray Data. Machine Learning. 2003"
    # 
    names(results_ConsensusClusterPlus) <- paste0("c", 1:maxK)
    # calcICL function for calculating cluster-consensus and item-consensus
    results_calcICL <- calcICL(results_ConsensusClusterPlus, title=outDir, plot="pdf", writeTable=FALSE)
    # calcICL returns a list of two elements clusterConsensus and
    #  itemConsensus corresponding to cluster-consensus and
    #  item-consensus.  See Monti, et al (2003) for formulas.
    # 自动化识别最佳聚类数K
    if(get_optk){
        # 用PCA的方法确定最佳聚类数
        # M 为计算出共识矩阵
        # Fn = ecdf(M[lower.tri(M)]) 提取出共识矩阵下三角的数据，然后将用ecdf 方法生成拟合曲线
        # 计算0.1到0.9之间的面积
        # 面积最小值对应K为最佳K
        # https://blog.csdn.net/YJJ18636810884/article/details/83242090
        # ############## PAC implementation ##############
        Kvec = 2:maxK
        # threshold defining the intermediate sub-interval
        subinterval=c(0.1, 0.9)
        # x1 = 0.1; x2 = 0.9 
        PAC = rep(NA,length(Kvec)) 
        names(PAC) = paste0("c", Kvec)

        for(i in names(PAC)){
            M = results_ConsensusClusterPlus[[i]]$consensusMatrix
            Fn = ecdf(M[lower.tri(M)])
            PAC[i] = Fn(subinterval[2]) - Fn(subinterval[1])
        }#end for i
        # # The optimal K
        optK <- names(which.min(PAC))
        res_list <- list(res_ConsensusClusterPlus=results_ConsensusClusterPlus, res_calcICL=results_calcICL, optK=optK)
        # 是否输出最优聚类的热图
        if(opt_heatmap){
            outfile <- paste0(outDir, "/heatmap_optK.pdf")
            visual_cc_res(input_matrix=input, cc_res_list=res_list, outfile=outfile, optK=res_list$optK, distance=distance)
        }
        return(res_list)
    }else{
        res_list <- list(res_ConsensusClusterPlus=results_ConsensusClusterPlus, res_calcICL=results_calcICL)
        return(res_list)
    }
}





# 添加基于NMF方法的一致性聚类

# library(NMF)
# library(ConsensusClusterPlus)

# NMF=function(affinity, k){

#   #affinity=dat;k=3
#   dimnames=list(rownames(affinity),colnames(affinity))
#   affinity=as.matrix(affinity,nrow=nrow(affinity),dimnames=dimnames)
#   labels=as.numeric(predict(nmf(affinity,rank=k)))
#   names(labels)=colnames(affinity)     
#   return(labels)

#   #> labels
#   #TCGA-N5-A4RA TCGA-N5-A4RD TCGA-N5-A4RM TCGA-N5-A4RO TCGA-N5-A4RT TCGA-N5-A4RV TCGA-N5-A59E 
#   #1            3            3            3            3            3            3 
#   #TCGA-N7-A4Y5 TCGA-N7-A4Y8 TCGA-N8-A4PN TCGA-N8-A4PQ TCGA-N9-A4Q1 TCGA-N9-A4Q4 TCGA-NA-A4QW 
#   #1            3            1            1            2            1            1 
#   #TCGA-NA-A4QX TCGA-NA-A4R1 TCGA-ND-A4WF TCGA-NG-A4VU TCGA-N5-A4RF TCGA-N5-A4RU TCGA-N6-A4VD 
#   #1            3            3            1            3            3            3 
#   #TCGA-N6-A4VF TCGA-N7-A4Y0 
#   #3            3 
# }

# originalResult=ConsensusClusterPlus(
#   as.matrix(dat), maxK=5,clusterAlg="NMF",
#   distance="pearson",
#   reps=500, pItem=0.8, pFeature=1,
#   finalLinkage="average",,corUse="everything",
#   writeTable=F,weightsItem=NULL,
#   weightsFeature=NULL,
#   verbose=F)