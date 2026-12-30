#' @TODO 使用plinkv1.9对plink数据的格式进行杂合率检验并过滤样本
#' @param input_file 输入bim,bed,fam格式文件路径
# "/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype"
# 路径下有"/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype.bim" 
# "/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype.fam" 
# "/bak/UKB/Genotypes/Imputation_bgen/ukb_genotype.bed"三个文件
#' @param High_LD_region 输入记录基因组高连锁不平衡区域位置文件（需要在文献中查找，第一列为染色体号，第二，三列为染色体物理位置，第四列为注释版本）
# 1 48000000 52000000 Inversion1
# 2 86000000 100500000 Inversion2.0
# 2 134500000 138000000 Inversion2.1
# 2 183000000 190000000 Inversion2.2
# 3 47500000 50000000 Inversion3.0
#' @param windows_size 去除高连锁不平衡时开窗的大小
#' @param move_size 去除高连锁不平衡时窗口移动的宽度
#' @param r2_value 去除高连锁不平衡时相关性的大小
#' @param out_dir 输出文件目录 "/bak/UKB/Genotypes/Imputation_bgen/"
#' @param not_run 是否直接运行，TRUE为不运行输出plink杂合率检验命令，后续需要自行用R算出需要排除的个体，再用-- remove过滤，FALSE时直接运行，并过滤个体
#' @returnType fam，bim，bed 以及list
#' @return documents以及run_cmd_list
#' @author ZGW
#'

plink_het_remove <- function(input_file = NULL, High_LD_region = NULL, windows_size = 50, move_size = 5, r2_value = 0.2, 
    out_dir = NULL, not_run = TRUE){

    # 将所有染色体写入循环
    run_cmd_list <- list()
    for (i in 1:length(input_file)){
        # 格式转换
        # 纯化SNP
        run_cmd_1 <- paste0("plink-1.9 --bfile ", input_file[i], " --exclude ", High_LD_region, " --range --indep-pairwise ", windows_size, " ",
            move_size, " ", r2_value, " --out ", out_dir, basename(input_file[i]), "_indepSNP")
        # 进行杂合率检验
        run_cmd_2 <- paste0("plink-1.9 --bfile ", input_file[i], " --extract ", out_dir, paste0(basename(input_file[i]), "_indepSNP.prune.in"), 
            " --het --out ", out_dir, basename(input_file[i]), "_het_check")
        # 命令是否运行
        if(not_run){
            # 将命令储存为list
            run_cmd_list[[i]] <- c(run_cmd_1, run_cmd_2)
        }else{
            # 运行命令
            system(run_cmd_1)
            system(run_cmd_2)
            # 将杂合率检验的文件读取进入R
            het <- read.table(paste0(out_dir, basename(input_file[i]), "_het_check.het"), head=TRUE)
            het$HET_RATE <- (het$"N.NM." - het$"O.HOM.")/het$"N.NM."
            # 3倍标准差为标准，筛选出平均值中偏离±3 SD的样本
            het_fail <- subset(het, (het$HET_RATE < mean(het$HET_RATE)-3*sd(het$HET_RATE)) | (het$HET_RATE > mean(het$HET_RATE)+3*sd(het$HET_RATE)))
            het_fail$HET_DST <- (het_fail$HET_RATE-mean(het$HET_RATE))/sd(het$HET_RATE)
            # 提取1,2列
            het_fail <- het_fail[,c(1,2)]
            # 储存为临时文件
            write.table(het_fail, paste0(out_dir, basename(input_file[i]), "_het.txt"), row.names=FALSE, quote = F)
            # 移除杂合率不合格的样本
            run_cmd_3 <- paste0("plink-1.9 --bfile ", input_file[i], " --remove ", out_dir, basename(input_file[i]), "_het.txt --make-bed --out ",
                out_dir, basename(input_file[i]), "_het_QC")
            # 运行命令
            system(run_cmd_3)
        }  
    }
    return(run_cmd_list)
}
