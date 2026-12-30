#' @TODO 评价两个区间集合的一致性
#' @param peakFiles 两个区间集合的文件，格式为MACS输出的narrowPeak, broadPeak，或自定义的bed文件
#' @param outfile 
#' @param if.plot
#' @param inputType
#' @param soft.idr.threshold
#' @returnType
#' @return
#'
#' @author

IDR <- function(peakFiles=NULL, outfile=NULL, if.plot=TRUE, inputType=c("narrowPeak", "broadPeak", "bed"), soft.idr.threshold=0.05){
  # 设置输出文件路径
  # 以第一个文件所在目录为输出目录
  # 提取两个文件名，以"."分隔
  # 以idr.txt结尾
  if(is.null(outfile))
    outfile <- paste(dirname(peakFiles[1]), paste0(paste(basename(peakFiles), collapse="."), ".idr.txt"), sep="/")
  # idr
  # https://www.encodeproject.org/software/idr/
  runCmd <- paste("idr --samples", paste(peakFiles, collapse=" "), "--output-file", outfile)
  runCmd <- paste(runCmd, "--input-file-type", inputType[1])
  runCmd <- paste(runCmd, "--soft-idr-threshold", soft.idr.threshold)
  if(if.plot)
    runCmd <- paste(runCmd, "--plot")
  # idr.R
  # usage: idr [-h] --samples SAMPLES SAMPLES [--peak-list PEAK_LIST]
  #            [--input-file-type {narrowPeak,broadPeak,bed}] [--rank RANK]
  #            [--output-file OUTPUT_FILE] [--log-output-file LOG_OUTPUT_FILE]
  #            [--idr-threshold IDR_THRESHOLD]
  #            [--soft-idr-threshold SOFT_IDR_THRESHOLD] [--use-old-output-format]
  #            [--plot] [--use-nonoverlapping-peaks]
  #            [--peak-merge-method {sum,avg,min,max}] [--initial-mu INITIAL_MU]
  #            [--initial-sigma INITIAL_SIGMA] [--initial-rho INITIAL_RHO]
  #            [--initial-mix-param INITIAL_MIX_PARAM] [--fix-mu] [--fix-sigma]
  #            [--random-seed RANDOM_SEED] [--max-iter MAX_ITER]
  #            [--convergence-eps CONVERGENCE_EPS] [--only-merge-peaks]
  #            [--verbose] [--quiet] [--version]
  runRes <- system(runCmd)
  if(runRes==0){
    res <- read.table(outfile, sep="\t", header=FALSE)
    print("Considering globalIDR float -log10(Global IDR value) as cutoff (column 12)")
    print("Calculating: sum(res[,12]>(-log10(0.05)))/dim(res)[1]")
    print(paste0(paste(sum(res[,12]>(-log10(0.05))), dim(res)[1], sep="/"), ", ", sum(res[,12]>(-log10(0.05)))/dim(res)[1]))
    return(res)
  }else{
    return(NA)
  }
}
# We provide an example for narrow peak files, note that
# the first 6 columns are a standard bed6, the first 10 columns are a standard narrowPeak.
# Also, for columns 7-10, only the score that the IDR code used for rankign will be set, the remaining two columns will be set to -1.

# Broad peak output files are the same except that they do not include the the summit
# columns (e.g. columns 10, 18, and 22 for samples with 2 replicates)

# 4. name string
# Name given to a region (preferably unique) for common peaks. Use '.' if no name is assigned.
#
# 5. score int
# Contains the scaled IDR value, min(int(log2(-125IDR), 1000). e.g. peaks with an IDR of 0 have a score of 1000, idr 0.05 have a score of int(-125log2(0.05)) = 540, and idr 1.0 has a score of 0.
#
# 6. strand [+-.] Use '.' if no strand is assigned.
#
# 7. signalValue float
# Measurement of enrichment for the region for merged peaks. When a peak list is provided this is the value from the peak list.
#
# 8. p-value float
# Merged peak p-value. When a peak list is provided this is the value from the peak list.
#
# 9. q-value float
# Merged peak q-value. When a peak list is provided this is the value from the peak list.
#
# 10. summit int
# Merged peak summit
#
# 11. localIDR float -log10(Local IDR value)
#
# 12. globalIDR float -log10(Global IDR value)


# Plot output
# Upper Left: Replicate 1 peak ranks versus replicate 2 peak ranks
# - peaks that do not pass the specified idr threshold are colered red.
#
# Upper Right: Replicate 1 log10 peak scores versus replicate 2 log10 peak scores
# - peaks that do not pass the specified idr threshold are colered red.
#
# Bottom Row: Peaks rank versus idr scores are plotted in black.
# The overlayed boxplots display the distribution of idr values in each 5% quantile.
# The idr values are thresholded at the optimization precision - 1e-6 bny default.

# idr
# https://www.encodeproject.org/software/idr/
