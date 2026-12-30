#' @TODO 使用plink2将bgen和sample文件转换为可分析的fam，bim，bed文件
#' @param input_bgen 输入二进制相关基因型文件路径.bgen(路径下需含有索引文件.bgen.bgi)
# "/bak/UKB/Genotypes/Imputation_bgen/chr1.bgen" "/bak/UKB/Genotypes/Imputation_bgen/chr2.bgen" "/bak/UKB/Genotypes/Imputation_bgen/chr3.bgen"
#' @param input_sample 输入样本信息文件路径.sample，要求顺序需要与input_bgen顺序对应
# "/bak/UKB/Genotypes/Imputation_bgen/chr1.sample" "/bak/UKB/Genotypes/Imputation_bgen/chr2.sample" "/bak/UKB/Genotypes/Imputation_bgen/chr3.sample"
# ID_1 ID_2 missing sex
# 0 0 0 D
# 4970377 4970377 0 1
# 3800201 3800201 0 2
# 3939017 3939017 0 2
# 2246098 2246098 0 2
# 1445791 1445791 0 2
# 2371829 2371829 0 1
# 1183073 1183073 0 2
# 5438486 5438486 0 2
#' @param not_run 是否直接运行，TRUE为不运行输出命令，FALSE为直接运行
#' @param out_dir 输出文件目录 "/bak/UKB/Genotypes/Imputation_bgen/"
#' @returnType fam，bim，bed 以及list
#' @return documents以及run_cmd_list
#' @author ZGW
#'
plink_format_change <- function(input_bgen = NULL, input_sample = NULL, not_run = TRUE, out_dir = NULL){

    # 将所有染色体写入循环
    run_cmd_list <- list()
    for (i in 1:length(input_bgen)){
        # 格式转换
        run_cmd <- paste0("plink2 --bgen ", input_bgen[i], " --sample ", input_sample[1], " --make-bed --out ", out_dir, 
            gsub("\\.bgen", "", basename(input_bgen[i])))
        if(not_run){
        # 将命令储存为list
            run_cmd_list[[i]] <- run_cmd
        }else{
        # 运行命令
            system(run_cmd)
        }  
    }
    return(run_cmd_list)
}
