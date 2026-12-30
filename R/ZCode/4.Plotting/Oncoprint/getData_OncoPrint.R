#' @TODO 转换数据到oncoprint格式
#' @param input 输入矩阵
# > head(input[,1:4])
#   Tumor_Sample_Barcode Hugo_Symbol Entrez_Gene_Id Variant_Classification
# 1    P-0024731-T01-IM6      PIK3CB           5291      Missense_Mutation
# 2    P-0024731-T01-IM6        TP53           7157      Missense_Mutation
# 3    P-0024731-T01-IM6        TP53           7157      Missense_Mutation
# 4    P-0024731-T01-IM6     PIK3C2G           5288      Missense_Mutation
# 5    P-0024731-T01-IM6       AXIN1           8312      Missense_Mutation
# 6    P-0024731-T01-IM6      RECQL4           9401           In_Frame_Del
#' @param mutType 突变类型
#' @param genes 突变基因
#' @param patients 样本ID
#' @returnType data.frame
#' @return oncoPrint需要的矩阵格式，行为基因，列为样本
#‘ 若某个基因在某个样本中有多种变异，则以;分隔
# > head(mutArr_df[,1:10])
#                           P-0024731-T01-IM6 P-0025115-T01-IM6 P-0015649-T01-IM6
# PIK3CB                    Missense_Mutation              <NA>              <NA>
# TP53                      Missense_Mutation Nonsense_Mutation Missense_Mutation
# PIK3C2G Missense_Mutation;Nonsense_Mutation              <NA>              <NA>
# AXIN1                     Missense_Mutation              <NA> Missense_Mutation
# RECQL4                         In_Frame_Del              <NA>              <NA>
# GLI1                        Frame_Shift_Del              <NA>              <NA>
#
#' @author ZGX

getData_OncoPrint <- function(input=NULL, mutType="Variant_Classification", genes="Hugo_Symbol", patients="Tumor_Sample_Barcode"){
  # 提取输入数据的突变基因和患者
  input_genes <- as.character(input[, genes])
  input_patients <- as.character(input[, patients])
  # 统计基因和患者
  genes_unique <- unique(input_genes)
  patients_unique <- unique(input_patients)
  print(paste("Totally,", length(patients_unique), "patients were input"))
  print(paste("Totally,", length(genes_unique), "genes were input"))
  # 构建返回的muitation-patients矩阵
  mutArr <- matrix(NA, nrow=length(genes_unique), ncol=length(patients_unique))
  colnames(mutArr) <- patients_unique
  rownames(mutArr) <- genes_unique
  mutArr_df <- as.data.frame(mutArr)
  # 循环填充数据
  for(i in 1:length(genes_unique)){
    # 提取具有特定基因突变的样本
    sub_idx <- which(input_genes==genes_unique[i])
    if(length(sub_idx)>0){
      # 提取突变信息并构成矩阵
      # 因为有些样本同一个基因有多个突变，因此需要整合一下
      mutArrTmp <- data.frame(patients=input_patients[sub_idx], mutType=input[sub_idx, mutType])
      # 按照样本分割
      mutArrTmpList <- split(mutArrTmp, f=mutArrTmp[, "patients"])
      # 去除重复
      mutArrTmpList <- lapply(mutArrTmpList, unique)
      # 合并多个变异的条目，不同变异使用分号分隔
      mutArrTmpList <- lapply(mutArrTmpList, function(x){
        if(dim(x)[1]>1){
          return(data.frame(patients=x[1, "patients"], mutType=paste(x[, "mutType"], collapse=";")))
        }else{
          return(x)
        }
      })
      # 整合替换矩阵
      mutArrTmp <- Reduce("rbind", mutArrTmpList)
      # 将突变类型填充到对应的矩阵元素中
      mutArr_df[i, as.character(mutArrTmp[, "patients"])] <- as.character(mutArrTmp[, "mutType"])
    }
  }
  # 删除没有一个患者突变的基因
  mutCount <- apply(mutArr_df, 1, function(x){sum(!is.na(x))})
  mutArr_df <- mutArr_df[which(mutCount>0), ]
  return(mutArr_df)
}