#' @TODO 使用stringtie量化转录组数据
#' @param input_bams 输入的bam文件路径，字符型向量，可以一次输入多个
#' @param outdir 输出目录
#' @param anno_path 下载的基因注释gtf文件路径，例如"~/Software/stringtie/anno/gencode.vM25.annotation.gtf"
# 注意，运行stringtie有可能会出现如下警告
# WARNING: no reference transcripts were found for the genomic sequences where reads were mapped! 
# Please make sure the -G annotation file uses the same naming convention for the genome sequences.
# 这是因为： 在用hisat2比对和stringtie定量时，使用的染色体名不一致。
# 解决方案：
# 1. 设定add_chr和rm_chr参数，使用hisat2重跑数据
# 2. 修改基因注释gtf文件中全部的染色体名（不推荐）
# 详见：hisat2_core函数中的add_chr和rm_chr参数说明
# CodeLib/2.Bioinformatics/Raw_Data_Processing/2.align2genome/hisat2_core.R
#'
#' @param threads 指定线程数
#' @param only_anno 是否只使用已知的annotation.gtf进行转录本定量，当我们不关注de novo转录本时，设置为only_anno=TRUE即可
#' only_anno=TRUE 只使用anno_path提供的注释信息进行转录本定量
#' only_anno=FALSE 将启动stringtie de novo转录本的识别流程
#'
#' @param stringtie_home 指定stringtie的安装目录
#' @returnType 
#' @return 
#' @author ZGX
# 
# Ref: https://ccb.jhu.edu/software/stringtie/index.shtml?t=manual
# Ref: Transcript-level expression analysis of RNA-seq experiments with HISAT, StringTie and Ballgown. Nature Protocol. 2016
# Ref: https://www.jianshu.com/p/2b4dcf941d77
quantify_stringtie <- function(input_bams=NULL, outdir=NULL, anno_path=NULL, threads=64, only_anno=TRUE,
  stringtie_home="/lustre/liuh/Software/stringtie/stringtie-2.1.4.Linux_x86_64/"){
  # 确保输出目录存在
  checkDir(outdir)
  # ============================================================================
  # Stringtie定量
  # ============================================================================
  stringtie_path <- paste0(stringtie_home, "stringtie")
  out_gtfs <- paste0(outdir, basename(input_bams), "/", paste0(basename(input_bams), ".gtf"))
  out_tab <- paste0(outdir, basename(input_bams), "/", paste0(basename(input_bams), ".tab"))
  checkDir(unique(dirname(out_tab)))
  if(only_anno){
    # 拼接运行命令
    run_cmd2 <- paste(stringtie_path, "-e -B -G", anno_path, "-p", threads)
    run_cmd2 <- paste(run_cmd2, "-o", out_gtfs, "-A", out_tab, input_bams)
    # 循环运行每一个样本
    for(i in 1:length(run_cmd2)){
            print(paste("Running only with reference annotation for", basename(input_bams)[i], "..."))
            print(run_cmd2[i])
            system(command=run_cmd2[i])
    }
  }else{
    # 拼接运行命令
    run_cmd <- paste(stringtie_path, "-G", anno_path, "-p", threads)
    run_cmd <- paste(run_cmd, "-o", out_gtfs, input_bams)
    # 循环运行每一个样本
    for(i in 1:length(run_cmd)){
            print(paste("Running first time for", basename(input_bams)[i], "..."))
            print(run_cmd[i])
            system(command=run_cmd[i])
    }
    # 合并全部样gtf文件，以获得一个非冗余的gtf文件
    print("Merging gtf files ...")
    merged_gtf <- paste0(outdir, "stringtie_merged.gtf")
    merge_list_file <- paste0(outdir, "gtf.merg.list")
    write(out_gtfs, merge_list_file)
    run_cmd_merge <- paste(stringtie_path, "--merge -p", threads)
    run_cmd_merge <- paste(run_cmd_merge, "-G", anno_path)
    run_cmd_merge <- paste(run_cmd_merge, "-o", merged_gtf, merge_list_file)
    print(run_cmd_merge)
    system(command=run_cmd_merge)
    file.remove(merge_list_file)
    # 再次运行stringtie，组装转录本并估算基因表达丰度
    run_cmd2 <- paste(stringtie_path, "-e -B -G", merged_gtf, "-p", threads)
    run_cmd2 <- paste(run_cmd2, "-o", out_gtfs, "-A", out_tab, input_bams)
    # 利用-B参数，stringTie可以直接生成Ballgown的输入文件，每个样本涉及5个文件，分别是：
    # e_data.ctab，外显子水平表达量
    # i_data.ctab，内含子水平表达量
    # t_data.ctab，转录本水平表达量
    # e2t.ctab，外显子与转录本的对应关系
    # i2t.ctab，内含子与转录本的对应关系
    
    # 循环运行每一个样本 with merged gtf
    for(i in 1:length(run_cmd2)){
            print(paste("Running second time with merged gtf for", basename(input_bams)[i], "..."))
            print(run_cmd2[i])
            system(command=run_cmd2[i])
    }
    # 利用gffcompare统计novel transcripts
    #  gffcompare –r chrX_data/genes/chrX.gtf –G –o merged stringtie_merged.gtf
    # 暂时不用；。。。。
  }
}
  # ============================================================================
  # 合并定量结果 -- count matrix
  # ============================================================================
  # These count matrices (CSV files) can then be imported into R for use by DESeq2 and
  # edgeR (using the DESeqDataSetFromMatrix and DGEList functions, respectively).
  # 建立样本路径文件
  # sample_path_list <- paste(basename(input_bams), out_gtfs)
  # sample_path_list_file <- paste0(outdir, "sample_path_list")
  # write(sample_path_list, sample_path_list_file)
  # # 设置输出文件路径
  # gene_count_file <- paste0(outdir, "gene_count_matrix.csv")
  # transcript_count_file <- paste0(outdir, "transcript_count_matrix.csv")
  # # 计算raw counts
  # run_cmd_prepDE <- paste("python2.7", paste0(stringtie_home, "prepDE.py"), "-i", sample_path_list_file)
  # run_cmd_prepDE <- paste(run_cmd_prepDE, "-g", gene_count_file, "-t", transcript_count_file)
  # system(command=run_cmd_prepDE)
  # 奇葩错误，，，需要使用python2.7
  # 因为在使用python3.7时会报如下错误
  # File "stringtie-2.1.4.Linux_x86_64/prepDE.py", line 34
  # print "Error: line should have a sample ID and a file path:\n%s" % (line.strip())
# }
# The files that Stringtie and Tablemaker produce for Ballgown to load is as follows:
    # e_data.ctab: exon-level expression measurements. One row per exon. Columns are e_id (numeric exon id), chr, strand, start, end (genomic location of the exon), and the following expression measurements for each sample:
    #     rcount: reads overlapping the exon
    #     ucount: uniquely mapped reads overlapping the exon
    #     mrcount: multi-map-corrected number of reads overlapping the exon
    #     cov average per-base read coverage
    #     cov_sd: standard deviation of per-base read coverage
    #     mcov: multi-map-corrected average per-base read coverage
    #     mcov_sd: standard deviation of multi-map-corrected per-base coverage
    # i_data.ctab: intron- (i.e., junction-) level expression measurements. One row per intron. Columns are i_id (numeric intron id), chr, strand, start, end (genomic location of the intron), and the following expression measurements for each sample:
    #     rcount: number of reads supporting the intron
    #     ucount: number of uniquely mapped reads supporting the intron
    #     mrcount: multi-map-corrected number of reads supporting the intron
    # t_data.ctab: transcript-level expression measurements. One row per transcript. Columns are:
    #     t_id: numeric transcript id
    #     chr, strand, start, end: genomic location of the transcript
    #     t_name: Cufflinks-generated transcript id
    #     num_exons: number of exons comprising the transcript
    #     length: transcript length, including both exons and introns
    #     gene_id: gene the transcript belongs to
    #     gene_name: HUGO gene name for the transcript, if known
    #     cov: per-base coverage for the transcript (available for each sample)
    #     FPKM: Cufflinks-estimated FPKM for the transcript (available for each sample)
    # e2t.ctab: table with two columns, e_id and t_id, denoting which exons belong to which transcripts. These ids match the ids in the e_data and t_data tables.
    # i2t.ctab: table with two columns, i_id and t_id, denoting which introns belong to which transcripts. These ids match the ids in the i_data and t_data tables.



# ============================================================================
# 合并定量结果 -- TPM
# ============================================================================
# data_exprs_list <- readAllTables(input_files=out_tab, sep="\t", stringsAsFactors=FALSE,
#         header=TRUE, skip=0, quote="", comment.char="#", check.names=FALSE, fill=FALSE, csv=TRUE)




# read_count <- function(){
#         #5. Convert to read count
# # cd $path5/
# # for ia in $path4/*.bam; do
# # #for i in /home/dyang/Project/Huang_RNAseq/picard/*dup.bam; do
# # for i in $path4/*.sorted.bam; do
# # nohup 
# featureCounts -T 10 -a /public/genome_reference/mm10/refdata-gex-mm10-2020-A/genes/genes.gtf -o all_countex.txt -t exon -g gene_name $i/*.bam &

# # done


# }



