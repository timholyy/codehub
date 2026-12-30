#' @TODO 构建机器学习模型 -- lasso回归
#' @param  inputArr 输入矩阵
# > head(inputArr)
#      GSM_ID KEGG_Platinum_drug_resistance KEGG_Antifolate_resistance
# 1 GSM710497                    0.05206801                 -0.3804703
# 2 GSM710508                   -0.82375920                 -0.1153586
# 3 GSM710509                    0.25500564                  0.4276357
# 4 GSM710510                    0.81717771                  0.2880838
# 5 GSM710511                   -0.71477130                  0.2220685
# 6 GSM710512                    0.01810739                 -0.6034500
#   KEGG_Endocrine_resistance KEGG_ABC_transporters KEGG_Chemical_carcinogenesis
# 1                 0.6117179             0.9361991                    1.0442983
# 2                -1.0611482             0.6120437                    0.2665132
# 3                 0.1413002            -0.8231601                   -0.8811850
# 4                -0.1011530             0.4123976                   -0.8599918
# 5                -0.6872981             0.1616895                   -0.9843267
# 6                -1.1151547            -2.1819522                   -1.2306150
#   ABC_Transporters Cancer_Stemness Grade_Miller_Payne
# 1        0.4656412       1.1463989            Grade45
# 2       -0.2414655      -0.6451059            Grade45
# 3       -0.9546433      -2.0749200            Grade45
# 4        1.1510637      -0.6276642            Grade45
# 5       -1.0861093      -1.9975136            Grade45
# 6       -1.3909121       0.1651206            Grade45
#' @param  x_cols 自变量索引，可用数字或列名
#' @param  y_cols 因变量索引，可用数字或列名
#' @param  out_dir 输出图片的目录，若为NULL则不输出，注意需要有最后面的目录斜线"/"，例如"/my_path/out_dir/"
#' @param  reg_family 回归方法
# c("gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian")
#' @param  return_fitted_values 是否返回输入矩阵的预测值
#' @param  pred_type 预测值计算方法，需要根据reg_family修改
  # Type of prediction required. 
  # Type 'link' gives the linear predictors for 'binomial', 'multinomial', 'poisson' or 'cox' models; for 'gaussian' models it gives the fitted values; for 'gaussian' type 'response' is equivalent to type 'link'.
  # Type 'response' gives the fitted probabilities for 'binomial' or 'multinomial', fitted mean for 'poisson' and the fitted relative-risk for 'cox'; for 'gaussian' type 'response' is equivalent to type 'link'.
  # Type 'coefficients' computes the coefficients at the requested values for s. Note that for 'binomial' models, results are returned only for the class corresponding to the second level of the factor response. 
  # Type 'class' applies only to 'binomial' or 'multinomial' models, and produces the class label corresponding to the maximum probability.
  # Type 'nonzero' returns a matrix of logical values with each column for each value of s, indicating if the corresponding coefficient is nonzero or not.
#' @returnType list
#' @return lasso回归的最终特征系数(final_coef)，模型(model_fit)和交叉证实对象(cv.fit)
#'
#' @author ZGX
#
reg_lasso <- function(inputArr=NULL, x_cols=NULL, y_cols=NULL, out_dir=NULL, reg_family="cox", return_fitted_values=TRUE, pred_type="link"){
  # possible value of reg_family include: c("gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian")
  library(glmnet)
  
  # 交叉证实
  cv.fit <- cv.glmnet(x=as.matrix(inputArr[, x_cols]), y=inputArr[, y_cols], family=reg_family)
  # > cv.fit 
  # Call:  cv.glmnet(x = data_train3[, c(3:dim(data_train3)[2])], y = data_train3[,      1:2], family = "cox") 
  # Measure: Partial Likelihood Deviance 
  #     Lambda Measure     SE Nonzero
  # min 0.1042   9.788 0.4496       5
  # 1se 0.2408   9.997 0.4597       0
  # 变量筛选
  model_fit <- glmnet(x=as.matrix(inputArr[, x_cols]), y=inputArr[, y_cols], family=reg_family)
  # 输出建模中间结果
  if(!is.null(out_dir)){
    checkDir(out_dir)
    pdf(paste0(out_dir, "likehood_dev.pdf"))
    plot(cv.fit)
    dev.off()
    pdf(paste0(out_dir, "feat_coef_L1_Norm.pdf"))
    plot(model_fit, label = TRUE)
    dev.off()
  }
  # 提取lambda.min时的系数
  feat_coef <- coef(object=model_fit, s=cv.fit$lambda.min)
  # 提取系数不为0的变量
  ex_idx <- which(feat_coef!=0)
  final_coef <- feat_coef[ex_idx]
  final_feat <- row.names(feat_coef)[ex_idx]
  names(final_coef) <- final_feat
  if(return_fitted_values){
    # 计算拟合值
    risk_score <- predict(model_fit, newx=as.matrix(inputArr[, x_cols]), s=cv.fit$lambda.min, type=pred_type)
    # https://www.cs.tut.fi/kurssit/SGN-2556/glmnet_matlab/glmnetPredict.m
    # Type of prediction required. 
    # Type 'link' gives the linear predictors for 'binomial', 'multinomial', 'poisson' or 'cox' models; for 'gaussian' models it gives the fitted values; for 'gaussian' type 'response' is equivalent to type 'link'.
    # Type 'response' gives the fitted probabilities for 'binomial' or 'multinomial', fitted mean for 'poisson' and the fitted relative-risk for 'cox'; for 'gaussian' type 'response' is equivalent to type 'link'.
    # Type 'coefficients' computes the coefficients at the requested values for s. Note that for 'binomial' models, results are returned only for the class corresponding to the second level of the factor response. 
    # Type 'class' applies only to 'binomial' or 'multinomial' models, and produces the class label corresponding to the maximum probability.
    # Type 'nonzero' returns a matrix of logical values with each column for each value of s, indicating if the corresponding coefficient is nonzero or not.
    return(list(final_coef=final_coef, model_fit=model_fit, cv.fit=cv.fit, fitted_values=risk_score))
  }else{
    return(list(final_coef=final_coef, model_fit=model_fit, cv.fit=cv.fit))
  }
}
# 理解logistic回归的系数
# 当系数为正时，与1所代表的分类正相关，系数为负时，与1所代表的分类负相关
# 值得注意的是，为了防止迷惑，分类变量需要设置为factor
# 且levels的第一个值为0, levels的第二个值为1
# 例如
# > test_data[,"pdata"] 
#  [1] nonlesional nonlesional nonlesional nonlesional nonlesional nonlesional
#  [7] nonlesional nonlesional nonlesional nonlesional nonlesional nonlesional
# [13] nonlesional nonlesional nonlesional lesional    lesional    lesional   
# [19] lesional    lesional    lesional    lesional    lesional    lesional   
# [25] lesional   
# Levels: nonlesional lesional
# 这种情况下
# nonlesional=0, lesional=1
#
# test_data <- matrix(rnorm(100), ncol=4)
# pdata <- c(rep(1,15), rep(0,10))
# test_data[1:15,1:2] <- abs(test_data[1:15,1:2])
# test_data[16:25,1:2] <- -abs(test_data[16:25,1:2])
# test_data <- data.frame(pdata, test_data)
# colnames(test_data) <- c("pdata", letters[1:4])
# reg_lasso_res <- reg_lasso(inputArr=test_data, x_cols=letters[1:4], y_cols="pdata", out_dir=NULL, reg_family="binomial", return_fitted_values=FALSE, pred_type="link")
# reg_lasso_res$final_coef
# # > (reg_lasso_res$final_coef)
# # (Intercept)           a           b 
# #   0.3880253   3.9465812   1.5936173 
# test_data[,"pdata"] <- 1-test_data[,"pdata"]
# reg_lasso_res <- reg_lasso(inputArr=test_data, x_cols=letters[1:4], y_cols="pdata", out_dir=NULL, reg_family="binomial", return_fitted_values=FALSE, pred_type="link")
# reg_lasso_res$final_coef
# # > reg_lasso_res$final_coef
# # (Intercept)           a           b           c 
# #  -0.3792713  -4.4456009  -2.0056138  -0.1924518

# > factor(test_data[,"pdata"])
#  [1] 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 1 1 1 1 1 1 1 1
# Levels: 0 1

# test_data[,"pdata"] <- factor(test_data[,"pdata"], levels=c(1,0))
# reg_lasso_res <- reg_lasso(inputArr=test_data, x_cols=letters[1:4], y_cols="pdata", out_dir=NULL, reg_family="binomial", return_fitted_values=FALSE, pred_type="link")
# reg_lasso_res$final_coef

# test_data[,"pdata"] <- gsub("1", "lesional", gsub("0", "nonlesional", as.character(test_data[,"pdata"])))
# test_data[,"pdata"] <- factor(test_data[,"pdata"], levels=c("nonlesional", "lesional"))