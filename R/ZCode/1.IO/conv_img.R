#' @TODO 
#' @param gz.files 需要解压的文件
#' @param type 需要解压的文件格式
#' @returnType
#' @return 在gz.files所在目录中输出解压后的文件
#'
#' @author ZGX
conv_img <- function(input_file, from="pdf", to="png", density=300, quality=100){
  output_file <- paste(input_file, to, sep=".")
  cmd <- paste("convert -density", density, "-quality", quality, input_file, output_file)
  print(cmd)
  return(system(command=cmd))
}

# conv_img("/home/zgx/test.pdf.forest_plot.pdf")