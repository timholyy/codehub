#' @TODO 获取代码库中调用的全部R package并安装
#' @param  codelib_home, 代码库根目录，默认当前工作目录（在 ZGXCode/ 下运行即可），
#' @returnType
#' @return
#'
#' @author ZGX
check_package_support <- function(codelib_home = getwd(), force=FALSE){
  # 设定Bioconductor镜像
  options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
  # 设定CRAN镜像
  options("repos" = c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
  # 提取全部代码
  libSources <- list.files(codelib_home, recursive=TRUE, full.names=TRUE, pattern="\\.R$")
  # 提取全部package names
  all_required_pkgs <- lapply(libSources, function(file_name){
    code_str <- trimws(readLines(con = file_name))
    return(code_str[grep("^library", code_str)])
  })
  all_required_pkgs <- unlist(all_required_pkgs)
  all_required_pkgs <- gsub("\\).*", "", gsub("library\\(", "", all_required_pkgs))
  all_required_pkgs <- gsub('"', "", gsub("'", "", all_required_pkgs))
  all_required_pkgs <- unique(all_required_pkgs)
  if(!requireNamespace("BiocManager", quietly = TRUE)){
    print("Package 'BiocManager' not installed, installing now ...")
    install.packages("BiocManager")
  }
  if(force){
    pkgs_not_install <- all_required_pkgs
    print(paste("Totally,", length(all_required_pkgs), "required packages"))
    print("Force installing all packages now ...")
  }else{
    pkgs_not_install <- setdiff(all_required_pkgs, installed.packages()[,"Package"])
    print("# =========================================================================")
    print(paste("Totally,", length(all_required_pkgs), "required packages"))
    print(paste("Among them,", length(pkgs_not_install), "were not installed"))
    print("# =========================================================================")
    print("Installing all required packages which were not installed ...")
  }
  BiocManager::install(pkgs_not_install, ask = FALSE)
  return(all_required_pkgs)
}
