# #为了符合习惯用法，把table1函数修改为表示mean±sd和p值，并重新封装
# func_table1 <- function(df=NULL, ycol=NULL, xcol=NULL, xlabels=c("Control", "Treatment")){
#   if( any(c(missing(df),missing(xcol),missing(ycol)))){
#     return("parameters missing! arg1 data.frame, arg2 ycol, arg3 xcol")
#   }
#   else if(!all(c(is.data.frame(df),is.character(xcol),is.character(ycol)))==TRUE){
#     return("parameter type error! arg1 data.frame, arg2,arg3 character vector")
#   }
#   df[[ycol]] <- as.numeric(df[[ycol]])
#   df[[ycol]] <- factor(df[[ycol]],levels=c(0, 1, 2), labels=c(xlabels, "P-value"))
  
#   rndr <- function(x, name, ...) {
#     if (length(x) == 0) {
#       y <- df[[name]]
#       s <- rep("", length(render.default(x=y, name=name, ...)))
#       if (is.numeric(y)) {
#         p <- t.test(y ~ df[[ycol]])$p.value
#       } else {
#         p <- chisq.test(table(y, droplevels(df[[ycol]])))$p.value
#       }
#       s[2] <- sub("<", "&lt;", format.pval(p, digits=3, eps=0.001))
#       s
#     } else {
#       render.default(x=x, name=name, ...)
      
#     }
#   }
  
#   rndr.strat <- function(label, n, ...) {
#     ifelse(n==0, label, render.strat.default(label, n, ...))
#   }
  
#   my.render.cont=c(.="Mean &plusmn; SD",.="Median [Min, Max]")
  
#   my.render.cat <- function(x) {
#     c("", sapply(stats.default(x), function(y) with(y,
#                                                     sprintf("%d (%0.0f %%)", FREQ, PCT))))
#   }
  
#   table1(as.formula(paste("~", paste(xcol, collapse = "+"), "|", ycol)),
#     data=df, droplevels=FALSE, render=rndr, render.strat=rndr.strat,
#     render.continuous=my.render.cont,
#     render.categorical=my.render.cat,
#     overall=FALSE)
# }


# # char_feat <- c(feat_group_list$CLINIC, c("Antivt", "TumorRup", "IntraoperAsc"), setdiff(feat_group_list$LAB, c("Antivt", "TumorRup", "IntraoperAsc")))
# # formula_complete <- paste(paste("~", paste(char_feat, collapse="+")), "| Dataset")
# # # 产生表格html，导出为pdf即可
# # table1(as.formula(formula_complete), data=raw_data)


# #func_table1(lalonde,"treat",names(lalonde)[-1],c("未职业培训组","职业培训组"))