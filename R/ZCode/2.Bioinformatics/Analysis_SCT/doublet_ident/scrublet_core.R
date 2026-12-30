doublet_threshold <- function(python_path=NULL, input_dir=NULL, counts_matrix_name=NULL, genes_name=NULL, doublet_rate=NULL, out_dir=NULL){
  library(reticulate);
  #检查您的系统是否安装过Python
  #py_available()
  #查看系统上有哪些Python版本
  #py_discover_config()

  #三种方式设置python环境
  # use_python()	Specify the path a specific Python binary.
  # use_virtualenv()	Specify the directory containing a Python virtualenv.
  # use_condaenv()	Specify the name of a Conda environment.
  # repl_python()
  
  python_path <- python_path
  use_python(python_path)
  input_dir <- input_dir
  counts_matrix_name <- counts_matrix_name
  genes_name <- genes_name
  doublet_rate <- doublet_rate
  out_dir <- out_dir
  source_python("get_threshold.py")
  out <- compute(input_dir,counts_matrix_name,genes_name,doublet_rate,out_dir)
}

doublet_scrublet <- function(python_path=NULL, input_dir=NULL, counts_matrix_name=NULL, genes_name=NULL, doublet_rate=NULL, out_dir=NULL, define_threshold=NULL){
 python_path <- python_path
 use_python(python_path)
 input_dir <- input_dir
 counts_matrix_name <- counts_matrix_name
 genes_name <- genes_name
 doublet_rate <- doublet_rate
 out_dir <- out_dir
 define_threshold <- define_threshold
 source_python("get_doublet.py")
 out <- compute(input_dir, counts_matrix_name, genes_name, doublet_rate, define_threshold, out_dir)
}


#需要安装R包reticulate
#python需要依赖的python包：scrublet，scipy.io，matplotlib.pyplot，numpy，os
#安装python包命令，例如：pip install scrublet

#分两个步骤，第一步得到合理的双细胞阈值 get_threshold()
#第二个步骤，根据双细胞的阈值进行双细胞的判断 get_doublet()

#code_path:放置doublet_function,get_threshold.py和get_doublet.py的路径
#python_path：python安装路径
#input_dir：输入10X格式数据所在位置
#counts_matrix：counts数据的名字，例如"matrix.mtx"
#genes：gene数据的名字，例如"genes.tsv"
#expected_doublet_rate:the expected fraction of transcriptomes that are doublets, typically 0.05-0.1. Results are not particularly sensitive to this parameter.默认值为0.06
#threshold:判断为双细胞的阈值，根据双峰图进行判断(存储在out-dir中的histogram.pdf)，如果软件生成的自动阈值和柱形图的阈值不符，可以用此参数重新设置阈值
#out_dir:输出结果的路径

# code_path <- "F:/lixin/single cell-哈工大/project/2_doublet";
# python_path <- "C:/Users/zlnwa/AppData/Local/Programs/Python/Python37/python.exe";
# input_dir <- "F:/lixin/single cell-哈工大/project/1_filter_cell/10X_format/D2_Nevus/";
# counts_matrix_name <- "matrix.mtx";
# genes_name <- "genes.tsv";
# doublet_rate <- 0.06;
# out_dir <- "F:/lixin/single cell-哈工大/project/2_doublet/D2_Nevus/";

# setwd(code_path)
# source("doublet_function.r")
# get_threshold(python_path=python_path,input_dir=input_dir,counts_matrix_name=counts_matrix_name,genes_name=genes_name,doublet_rate=doublet_rate,out_dir=out_dir);

# define_threshold <- 0.13;
# get_doublet(python_path=python_path,input_dir=input_dir,counts_matrix_name=counts_matrix_name,genes_name=genes_name,doublet_rate=doublet_rate,out_dir=out_dir,define_threshold=define_threshold);
