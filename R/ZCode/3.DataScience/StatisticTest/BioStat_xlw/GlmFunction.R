### logistic回归
#函数名称： glm_function
#' @description 对临床变量进行单多因素logistic分析，以表格形式输出结果
#' @param response 数值型向量，代表样本应答的状态（1：应答，0：非应答）
#' @param clinical.data  样本临床数据信息（如：年龄，tumor stage），当然这时候预测子也是作为临床信息输入
#' @param clinical.variate 数值型向量，用来指明clinical.data中需要分析的临床变量所在列。默认分析所有变量
#' @return 返回一个数据框，包含单多因素logistic分析的结果信息,信息包括单多因素的OR（95% CI for HR），p value
glm_function<-function(response,clinical.data,clinical.variate=NULL)
{
  ###设置工作环境
  options(stringsAsFactors = FALSE, warn = -1);
  
  ###判断协变量类型：数值型（num.covariate），非数值型(chara.covariate)。便于后续输出
  if(is.null(clinical.variate))
  {
    covariates  <- colnames(clinical.data);
  }
  if(is.numeric(clinical.variate))
  {
    covariates  <- colnames(clinical.data)[clinical.variate];
  }
  num.variate <- NULL
  for(i in covariates)
  {
    if(is.numeric(clinical.data[, i]))
    {
      num.variate <- append(num.variate, i)
    }
  }
  chara.variate <- setdiff(covariates, num.variate)
  ####单因素logistic分析函数：univariate.glm
  univariate.glm <- function(data, num, chara)
  {
    #STEP1:构建单因素分析的对象
    univ_formulas <- sapply(covariates,
                            function(x) as.formula(paste('response~', x)));
    
    #STEP2:单因素logistic分析
    univ_models <- lapply(univ_formulas, function(x){glm(x, data = data,family=binomial(link='logit'))});
    
    #STEP3:提取有用信息
    univ_results <- lapply(univ_models, function(x)
    {                             
      tmp <-summary(x);
      
      #提取p值，保留两位有效数字
      p.value <- round(tmp$coefficients[-1,4], digits = 4); ##其中-1是为了去除常数项
      p.value[which(p.value < 0.0001)] <- "<0.0001";
      
      #提取beta值，这里的coefficients为矩阵，但是只有一行，所以可以这样取值
      #beta <- round(tmp$coefficients[ ,1], digits = 4);
      
      #提取风险比
      OR <- round(exp(coef(x))[-1], digits = 4); ##其中-1是为了去除常数项
      
      #提取95%置信区间上下界
      OR.confint.lower <- round(exp(confint(x))[-1,1], 4); ##其中-1是为了去除常数项
      OR.confint.upper <- round(exp(confint(x))[-1,2], 4); ##其中-1是为了去除常数项 
      
      #合并风险比HR和置信区间为一个内容
      OR <- paste0(OR, " (", OR.confint.lower, "-", OR.confint.upper, ")");
      
      variate <- rownames(tmp$coefficients)[-1];
      
      #将所有值合并在一个矩阵中
      all.data <- as.data.frame(cbind(variate, OR, p.value));
    }
    );
    
    #STEP4:标准化输出格式
    for(i in num)
    {
      tmp <- univ_results[[i]];
      tmp$type <- " ";
      univ_results[[i]] <- tmp; 
    }
    
    for(i in chara)
    {
      tmp <- univ_results[[i]]
      tmp.variate <- substr(tmp$variate, start = 0, stop = nchar(i));
      tmp.type <- sub(pattern = i, replacement = "", tmp$variate);
      tmp$variate <- tmp.variate;
      tmp$type <- paste(tmp.type, "VS", setdiff(unique(data[, i]), tmp.type));
      univ_results[[i]] <- tmp; 
    }
    
    #STEP5: list转化为数据框输出 	
    univ.result <- do.call(rbind.data.frame, univ_results);
    univ.result <- univ.result[,c(1,4,2,3)];
    colnames(univ.result) <- c('variate', 'type', 'univ OR (95% CI for HR)', 'univ p value')
    rownames(univ.result) <- NULL;
    return(univ.result)  
  };
  ####多因素logistic分析函数：multivariate.glm
  multivariate.glm <- function(data, num, chara)
  {
    options(stringsAsFactors = FALSE);
    
    #STEP1:直接对所有选中的协变量进行多因素分析
    multiv_formula <- as.formula(paste("response~", paste(covariates, collapse="+"), sep=""));
    multiv_model<- glm(multiv_formula, data = data,family=binomial(link='logit'));
    
    #STEP2:提取有用信息
    tmp <- summary(multiv_model);
    
    #提取p值，保留两位有效数字
    p.value <- round(tmp$coefficients[-1,4], digits = 4); ##其中-1是为了去除常数项
    p.value[which(p.value < 0.0001)] <- "<0.0001"; 
    
    #提取beta值，这里得到的coefficients为矩阵，且有多行（每行对应一个协变量）
    #beta <- round(tmp$coefficients[ ,1], digits = 4);
    
    #提取风险比
    OR <- round(exp(coef(multiv_model)[-1]), digits = 4); ##其中-1是为了去除常数项
    
    #提取95%置信区间上下界
    OR.confint.lower <- round(exp(confint(multiv_model))[-1,1], digits = 4);
    OR.confint.upper <- round(exp(confint(multiv_model))[-1,2],digits = 4);
    
    #合并风险比HR和置信区间为一个内容
    OR <- paste0(OR, " (", OR.confint.lower, "-", OR.confint.upper, ")");
    
    variate <- rownames(tmp$coefficients)[-1];
    
    #整合输出内容为data.frame
    multiv_result <- as.data.frame(cbind(variate, OR, p.value));
    
    #STEP3:新建数据框储存多因素结果
    multiv.result <- NULL;
    
    for(i in num)
    {
      n.row <- grep(pattern = i, multiv_result$variate);
      tmp <- multiv_result[n.row, ];
      tmp$type <- " ";
      multiv.result <- rbind(multiv.result,tmp);
    }
    
    for(i in chara)
    {
      n.row <- grep(pattern = i, multiv_result$variate);
      tmp <- multiv_result[n.row, ];
      tmp.variate <- substr(tmp$variate, start = 0, stop = nchar(i));
      tmp.type <- sub(pattern = i, replacement = "", tmp$variate);
      tmp$variate <- tmp.variate;
      tmp$type <- paste(tmp.type, "VS", setdiff(unique(data[, i]), tmp.type));
      multiv.result <- rbind(multiv.result,tmp);         
    }
    multiv.result <- multiv.result[,c(1,4,2,3)]
    colnames(multiv.result) <- c("variate", "type","multiv OR (95% CI for OR)", "multiv p value");
    rownames(multiv.result) <- NULL;
    
    return(multiv.result);
  };
  
  ###运行上述函数
  UniGlm <- univariate.glm(data = clinical.data, num = num.variate, chara = chara.variate);
  MultiGlm <- multivariate.glm(data = clinical.data, num = num.variate, chara = chara.variate);
  
  ###合并两个数据框
  glm.result <- merge(UniGlm, MultiGlm, by = c("variate", "type"), all = T);
  colnames(glm.result) <- c("variate", " ", "univ OR (95% CI for OR)", "univ p value","multiv OR (95% CI for OR)", "multiv p value");
  
  ###更改表格格式
  for(i in chara.variate)
  {
    tmp.row <- which(glm.result[,1] == i);
    tmp.vec <- c(i, rep(" ", times = 5));
    glm.result <- rbind(glm.result[1 : (tmp.row-1),], tmp.vec, glm.result[tmp.row : nrow(glm.result),]); 
  };
  glm.result[duplicated(glm.result[,1]),1] <- " ";
  rownames(glm.result) <- 1:nrow(glm.result);
  
  return(glm.result)
  
}