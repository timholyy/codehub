#' @TODO 使用plinkv1.9对plink数据的格式进行质控（包括缺失率，性别，最小等位基因频率及哈温质控）
#' @param input_file 输入bim,bed,fam格式文件路径
# "/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype"
# 路径下有"/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype.bim" 
# "/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype.fam" 
# "/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype.bed"三个文件
#' @param mind_rate 排除位点缺失率低于该值的样本
#' @param geno_rate 排除样本缺失率低于该值的位点
#' @param sex_discrepancy 输入性别混杂样本的文件路径
# 可以在linux bash 上输入plink-1.9 --bfile /bak/UKB/Genotypes/Imputation_bgen/ukb_genotype --check-sex --out /bak/UKB/Genotypes/Imputation_bgen/sex_discrepancy获得
# 选择输出文件第五列为problem的样本，即为性别混杂样本，后续分析将其删除（上述代码基因文件必须包含性染色体），为NULL时不进行性别质控
# 3229847 3229847
# 4701332 4701332
# 4259745 4259745
# 4456017 4456017
# 3167485 3167485
# 5657433 5657433
# 3259470 3259470
#' @param maf_value 排除最小等位基因频率小于该值的位点
#' @param hwe_value 排除哈温检验p值小于该值的位点
#' @param out_dir 输出文件目录 "/bak/UKB/Genotypes/Imputation_bgen/"
#' @param not_run 是否直接运行，TRUE为不运行输出命令，FALSE为直接运行
#' @returnType fam，bim，bed 以及list
#' @return documents以及run_cmd_list
#' @author ZGW
#'
plink_filter <- function(input_file = NULL, mind_rate = 0.02, geno_rate = 0.02, sex_discrepancy = NULL, maf_value = 0.05, 
    hwe_value = 1e-6, out_dir = NULL, not_run = TRUE){

    # 将所有染色体写入循环
    run_cmd_list <- list()
    for (i in 1:length(input_file)){
        # 格式转换
        run_cmd <- paste0("plink-1.9 --bfile ", input_file[i], " --mind ", mind_rate, " --geno ", geno_rate, " --remove ", 
            sex_discrepancy, " --maf ", maf_value, " --hwe ", hwe_value, " --hwe-all --make-bed --out ", out_dir, basename(input_file[i]), "_QC")
        # 命令是否运行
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
