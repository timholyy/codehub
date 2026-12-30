#' @TODO 对矩阵进行过滤
#' @param inputArr 输入数据矩阵，data.frame，行为样本，列为特征
# > head(inputArr)
#     Lung_met       EGFR       RAC1         ALK      FGFR1        FLT3
# CLG        0 -1.4611972 -0.3081473  0.07319524 -0.4497465  0.65993937
# CYL        0 -1.2593713 -0.6585792 -0.63305383  1.5161680 -0.84946722
# FWL        1  1.7051573  1.2816643 -0.08710579 -1.1518176  0.01983751
# GKL        0 -1.4306658  2.0298184 -0.63345267 -1.4973130 -1.11026458
# HXZ        0 -0.2456022 -1.7672042  1.90472747  0.3570722  1.38736126
# LBZ        9  0.7846588 -0.3501982 -0.55643154  1.7737365 -0.33463976
#
#' @param na_cutoff_row 如果一行中，有超过na_cutoff_row的值为NA，则删除该行
#' @param na_cutoff_column 如果一列中，有超过na_cutoff_row的值为NA，则删除该列
#' @param mode_cutoff 如果一列中，众数所占比例超过mode_cutoff，则删除该列
#' @returnType data.frame
#' @return 过滤NA和众数之后的矩阵
#'
#' @author ZGX
#
filter_arr <- function(inputArr=NULL, na_cutoff_row=0.2, na_cutoff_column=0.2, mode_cutoff=0.9){
    # 对样本进行过滤
    if(!is.null(na_cutoff_row)){
        rm_idx_row <- which(apply(inputArr, 1, function(x){
            sum(is.na(x))>na_cutoff_row*length(x)
        }))
        if(length(rm_idx_row)>0){
            print(paste("Remove", length(rm_idx_row), "cases for too many NAs"))
            print(paste("Removed cases were", rownames(inputArr)[rm_idx_row]))
            inputArr <- inputArr[-rm_idx_row, ]
        }
    }
    # 对特征进行过滤
    rm_idx_col <- NULL
    # 对NA进行过滤
    if(!is.null(na_cutoff_column)){
        rm_idx_tmp <- which(apply(inputArr, 2, function(x){
            sum(is.na(x))>na_cutoff_column*length(x)
        }))
        rm_idx_col <- c(rm_idx_col, rm_idx_tmp)
    }
    # 对众数进行过滤
    if(!is.null(mode_cutoff)){
        rm_idx_tmp <- which(apply(inputArr, 2, function(x){
            any(table(x, useNA="no")>mode_cutoff*length(x))
        }))
        rm_idx_col <- c(rm_idx_col, rm_idx_tmp)
    }
    if(length(rm_idx_col)>0){
        print(paste("Remove", length(rm_idx_col), "features for too many NAs or too many same values"))
        print(paste("Removed features were", paste(colnames(inputArr)[rm_idx_col], collapse=", ")))
        inputArr <- inputArr[, -rm_idx_col]
    }
    return(inputArr)
}


# inputArr=my_data_scale
#  na_cutoff_row=0.2
#   na_cutoff_column=0.2
#    mode_cutoff=0.9
