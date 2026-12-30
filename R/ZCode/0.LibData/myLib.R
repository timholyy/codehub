#' @TODO 获取代码库全部函数说明
#' @param  root, 代码库根目录，默认当前工作目录（在 ZGXCode/ 下运行即可）；也兼容 path/ 形式
#' @param  out_html, 输出html文件路径(调用Rmarkdown)，默认 NULL 只返回 data.frame
#' @param  out_xls, 输出xls文件路径
#' @param  bootstrap_options, 输出样式
#' @param  file_Rmd, 预设的Rmd文件路径
#' @returnType
#' @return
#'
#' @author ZGX
myLib <- function(root = getwd(), out_html = NULL, out_xls = NULL, file_Rmd = file.path(root, "0.LibData", "myLib.Rmd")){
  print("To use my code library, run the command below:")
  print('# 导入函数')
  print('libSources <- list.files("your_path/CodeLib", recursive=TRUE, full.names=TRUE, pattern="\\.R$")')
  print('for(i in 1:length(libSources))')
  print('source(libSources[i])')
  # sudo apt install pandoc
  all_files <- list.files(root, recursive=TRUE, full.names=TRUE, pattern="R$")
  file_desc_list <- lapply(all_files, readLines, n=1)

  fun_name <- gsub("\\.R$", "", basename(all_files))
  fun_path <- gsub(root, "$root", all_files)
  fun_desc <- unlist(file_desc_list)
  fun_category <- gsub("/.*", "", gsub("\\$root/", "", fun_path))

  res <- data.frame(Category=fun_category, Name=fun_name, Description=fun_desc, File_Path=fun_path)
  if(!is.null(out_xls)){
    write.table(res, out_xls, sep="\t", col.names=TRUE, row.names=FALSE, quote=FALSE)
  }
  if(!is.null(out_html)){
    print("Running for output html(Rmarkdown)...")
    require("kableExtra")
    res_kable <- kable(res, format = "html")
    res_kable_styling <- kable_styling(res_kable, bootstrap_options="striped", fixed_thead=TRUE, full_width=TRUE, position="center", font_size=12)
    library(rmarkdown)
    render(input=file_Rmd, output_file=out_html, output_format="html_document", encoding="UTF-8")
  }
  return(res)
}
