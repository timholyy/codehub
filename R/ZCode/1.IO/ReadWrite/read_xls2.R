#' @TODO 读取xls或xlsx文件
#' @param input 输入路径
#' @param sheet 读取文件中第几个sheet
#' @param header 是否将第一行当做列名
#' @param skip 跳过多少行
#' @param type 读入数据是"xlsx"还是"xls"
#' @param return_df 是否返回data.frame，否则返回tibble
#' @returnType
#' @return
#'
#' @author ZGX
read_xls2 <- function(input=NULL, sheet=1, header=TRUE, skip=0, return_df=TRUE, type=c("xlsx", "xls")){
  library(readxl)
  print("All sheets in this file:")
  print(excel_sheets(input))
  print(paste("Reading the", sheet, "sheet. The sheet name is", excel_sheets(input)[sheet]))
  # input <- "~/Documents/Projects/Pro_Part-XJM/Data/Cell_Factor_batch1.xlsx"
  xls_data <- NA
  if(type[1]=="xlsx")
    xls_data <- read_xlsx(path=input, sheet=sheet, col_names=header, skip=skip)
  if(type[1]=="xls")
    xls_data <- read_xls(path=input, sheet=sheet, col_names=header, skip=skip)
  if(return_df)
    xls_data <- as.data.frame(xls_data)
  return(xls_data)
}
