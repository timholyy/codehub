#' @TODO 基于Monocle2输出轨迹推断图
#' @param monocle_ordered_obj 经过Monocle2计算之后的CDS对象
#' @param outfile_prefix 输出文件路径前缀
#' @param color_by 基于哪一列特征将图像中的点标记颜色
#' @param color_manual 设定的颜色映射，具有name的字符型向量。name为特征，value为颜色
#' @param split_by 是否基于特定特征将图像分割展示，该特征对应于meta.data中的列
#' @param nrow 如果split_by非空，那么分割之后的图像，分为几行展示
#' @param marker_genes 输出哪些基因的动态表达
#' @param nrow_marker 基因表达动态分为几行展示
#' @param ncol_marker 基因表达动态分为几列展示
#' @param width_traj 细胞轨迹的宽
#' @param height_traj 细胞轨迹的高
#
#' @returnType 
#' @return 
#
#' @author ZGX
#
run_velocyto_10X <- function(sample_dir = NULL, runcmd=FALSE, sort_cell=TRUE, repeat_gtf="/lustre/liuh/Data/Genomic_Regions/hg38_rmsk.gtf", 
  gene_gtf="/lustre/liuh/Software/cellranger_index/refdata-gex-GRCh38-2020-A/genes/genes.gtf"){
  # conda install pip
  # pip install velocyto
  runcmd_list <- NA
  if(sort_cell){
    runcmd_sortbam1 <- paste("cd", paste0(sample_dir, "outs"))
    runcmd_sortbam2 <- "samtools sort -t CB -O BAM -o cellsorted_possorted_genome_bam.bam possorted_genome_bam.bam"
    runcmd_sortbam3 <- "samtools index cellsorted_possorted_genome_bam.bam"
    runcmd_velocyto1 <- paste("cd", sample_dir)
    runcmd_velocyto2 <- paste("velocyto run10x -m", repeat_gtf, sample_dir, gene_gtf)  
    runcmd_list <- c(runcmd_sortbam1, runcmd_sortbam2, runcmd_sortbam3, runcmd_velocyto1, runcmd_velocyto2)
  }else{

  }
  if(runcmd){
    
  }
  return(runcmd_list)
}

# velocyto run -m /lustre/liuh/Data/Genomic_Regions/hg38_rmsk.gtf -e non_rep2 -o /lustre/liuh/Test/velocyto_non_rep2 /bak/liuh/Data/Psoriasis_SC_processed/P101SC18031978-01-B2/non_rep2/outs/cellsorted_possorted_genome_bam.bam /lustre/liuh/Software/cellranger_index/refdata-gex-GRCh38-2020-A/genes/genes.gtf

# /bak/liuh/Data/Psoriasis_SC_processed/P101SC18031978-01-B2/non_rep2 
# /lustre/liuh/Software/cellranger_index/refdata-gex-GRCh38-2020-A/genes/genes.gtf
# cellsorted_possorted_genome_bam.bam
# velocyto run -m /lustre/liuh/Data/Genomic_Regions/hg38_rmsk.gtf -e non_rep2 --samtools-threads 4 --samtools-memory 10000 -o /lustre/liuh/Test/velocyto_non_rep2 /bak/liuh/Data/Psoriasis_SC_processed/P101SC18031978-01-B2/non_rep2/outs/possorted_genome_bam.bam /lustre/liuh/Software/cellranger_index/refdata-gex-GRCh38-2020-A/genes/genes.gtf
#  Otherwise sort manually by samtools sort -l [compression] -m [mb_to_use]M -t [tagname] -O BAM -@ [threads_to_use] -o cellsorted_[bamfile] [bamfile]
#  Otherwise sort manually by samtools ``sort -l [compression] -m [mb_to_use]M -t [tagname] -O BAM -@ [threads_to_use] -o cellsorted_[bamfile] [bamfile]``)

# 
# Had same problem. Solved this way.
# Ran samtools first to get the cellsorted_possorted.genome_bam.bam file. And then ran velocyto.
# In the velocyto documentation, it says "If the file cellsorted_[ORIGINALBAMNAME] exists, the sorting procedure will be skipped and the file present will be used."

# (base) u0119129@gbw-d-l0099:~$ samtools sort -t CB -O BAM -o/mnt/DATA2/RAW_DATA/Re_Run_\ 2018_Data_with_updated_reference_genome/KUL-1-1000cells/outs/cellsorted_possorted_genome_bam.bam /mnt/DATA2/RAW_DATA/Re_Run_\ 2018_Data_with_updated_reference_genome/KUL-1-1000cells/outs/possorted_genome_bam.bam
# (base) u0119129@gbw-d-l0099:~$ velocyto run10x -m /mnt/DATA1/Velocyto/alltracks_mask.gtf /mnt/DATA2/RAW_DATA/Re_Run_\ 2018_Data_with_updated_reference_genome/KUL-1-1000cells /mnt/DATA1/Velocyto/refdata-cellranger-mm10-3.0.0/genes/genes.gtf
# I am just wondering what's the meaning of "-t CB" in samtools sort here?
# As I understand, CB is a tag in the bam file which contains the barcodes. If you want to sort by cell barcodes then you should set -t CB. Do not put the path to cell bacodes file here.
# Thanks. I get some information from 10X genomics website. It discibes CB as "Chromium cellular barcode sequence that is error-corrected and confirmed against a list of known-good barcode sequences". I think you are correct.
# https://github.com/velocyto-team/velocyto.py/issues/192#issuecomment-545349435
# singularity
#