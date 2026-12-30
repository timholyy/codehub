#' @@ 从AIC、似然比、ROC比较两个model的效能
#' @param  model1 模型1
#' @param  model2 模型2
#' @param  response_info 应答信息向量
#' @param  
#' @param  
#' @returnType 
#' @return 
#' 
#' @author dragon


model.compare <- function(model1, model2, response_info, roc = T){
        # AIC
        res.aic <- c(AIC(model1), AIC(model2))
        # lrtest
        res.lrtest <- lrtest(model1, model2)
        # ROC
        if(roc){
                res.roc <- roc.test(response_info ~ fitted(model1) + fitted(model2))
                return(list(aic = res.aic, lrtest = res.lrtest, roc = res.roc))   
        }else{
                return(list(aic = res.aic, lrtest = res.lrtest))   
        }

}

#' @@ 从多种模型中分析两个预测子之间的关系
#' @param  dataInfo.univ 包含临床变量、应答信息、预测子score的数据框
#' @param  variables 分析的两个预测子变量名字
#' @param  roc 指明是否需要计算roc检验来评估模型
#' @returnType 
#' @return 
#' 
#' @author dragon


predictor.impact <- function(dataInfo.univ, variables, roc = T){
        library(lmtest)
        library(pROC)
        
        # 直接组合：第一个变量+第二个变量
        model.names <- c(paste0("Overall effect of adding ", variables[2]))
        formula.x <- as.formula(paste('response~', variables[1]))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', variables[1], "+", variables[2], "+", paste0(variables[1], "*", variables[2])))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res1 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 考虑互作影响
        model.names <- c(model.names, paste0(variables[1], ":", variables[2], " interaction"))
        formula.x <- as.formula(paste('response~', variables[1], "+", variables[2]))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', variables[1], "+", variables[2], "+", paste0(variables[1], "*", variables[2])))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res2 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 考虑协变量：第一个变量+协变量
        model.names <- c(model.names, paste0("Effect of adding ", variables[1], " to baseline variables"))
        index <- match(c("response", variables), colnames(dataInfo.univ))
        baselines <- colnames(dataInfo.univ)[-index]
        formula.x <- as.formula(paste('response~', paste(baselines, collapse="+")))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[1]))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res3 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 考虑协变量和组合：第一个变量+协变量 + 第二个变量
        model.names <- c(model.names, paste0("Overall effect of adding ", variables[2], " to baseline variables and ", variables[1]))
        formula.x <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[1]))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[1], "+", variables[2], "+", paste0(variables[1], "*", variables[2])))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res4 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 考虑协变量、组合和互作：第一个变量+协变量 + 第二个变量 + 互作
        model.names <- c(model.names, paste0(variables[1], ":", variables[2], " interaction when baseline variables included"))
        formula.x <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[1], "+", variables[2]))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[1], "+", variables[2], "+", paste0(variables[1], "*", variables[2])))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res5 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 改变组合顺序
        # 直接组合：第二个变量 + 第一个变量
        model.names <- c(model.names, paste0("Overall effect of adding ", variables[1]))
        formula.x <- as.formula(paste('response~', variables[2]))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', variables[1], "+", variables[2], "+", paste0(variables[1], "*", variables[2])))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res6 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 考虑互作效应：第二个变量 + 第一个变量 + 互作
        model.names <- c(model.names, paste0("Effect of adding ", variables[2], " to baseline variables"))
        formula.x <- as.formula(paste('response~', paste(baselines, collapse="+")))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[2]))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res7 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        # 考虑协变量： 第二个变量 + 协变量 + 第一个变量
        model.names <- c(model.names, paste0("Overall effect of adding ", variables[1], " to baseline variables and ", variables[2]))
        formula.x <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[2]))
        model1 <- glm(formula.x, data = dataInfo.univ, family=binomial(link='logit'))
        formula.y <- as.formula(paste('response~', paste(baselines, collapse="+"), "+", variables[1], "+", variables[2], "+", paste0(variables[1], "*", variables[2])))
        model2 <- glm(formula.y, data = dataInfo.univ, family=binomial(link='logit'))
        res8 <- model.compare(model1, model2, dataInfo.univ$response, roc = roc)
        
        res <- list(res1, res2, res3, res4, res5, res6, res7, res8)
        names(res) <- model.names
        return(res)
}