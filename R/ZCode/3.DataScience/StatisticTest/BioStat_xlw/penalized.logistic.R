#' @@ LASSO, ridge, elastic net regression
#' @param  x: matrix of predictor variables
#' @param  y: the response or outcome variable, which is a binary variable.
#' @param  family: the response type. Use “binomial” for a binary outcome variable
#' @param  alpha: the elasticnet mixing parameter. Allowed values include: 1: for lasso regression, 0: for ridge regression, a value between 0 and 1 (say 0.3) for elastic net regression.
#' @param  lamba: a numeric value defining the amount of shrinkage. Should be specify by analyst.
#' @param  bestParameter 是否需要基于自身数据采用cross-validation寻找最优参数
#' @returnType 
#' @return 
#' 
#' @author dragon

# Penalized logistic regression imposes a penalty to the logistic model for having too many variables. This results in shrinking the coefficients of the less contributive variables toward zero. This is also known as regularization.
# The most commonly used penalized regression include:
# 1. ridge regression: variables with minor contribution have their coefficients close to zero. However, all the variables are incorporated in the model. This is useful when all variables need to be incorporated in the model according to domain knowledge.
# 2. lasso regression: the coefficients of some less contributive variables are forced to be exactly zero. Only the most significant variables are kept in the final model.
# 3. elastic net regression: the combination of ridge and lasso regression. It shrinks some coefficients toward zero (like ridge regression) and set some coefficients to exactly zero (like lasso regression)


penalized.logistic <- function(x, y, family = "binomial", alpha = 1, lambda = NULL, bestParameter = T){
        library(glmnet)
        x <- as.matrix(x)
        
        if(bestParameter){
                set.seed(123) 
                cv.lasso <- cv.glmnet(x = x, y = y, alpha = alpha, family = family)
                # lambda.min（误差最小）、lambda.1se（误差最小一个标准差内，模型最简单）
                model <- glmnet(x = x, y = y, alpha = alpha, family = family,
                                lambda = cv.lasso$lambda.min)
        }else{
                model <- glmnet(x = x, y = y, alpha = alpha, family = family,
                                lambda = lambda)
        }
        # 返回模型系数
        return(coef(model))
        
}