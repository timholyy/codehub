#' @TODO 区间富集Giggle结果可视化函数，基于Giggle结果进行热图的绘制 (详见总结区间富集方法)
#' @param inputFiles 
#' @param outDir 
#' @param sorted 
#' @returnType 
#' @return
#'
#' @author sda
gigglePlot <- function(queryFile=NULL, indexFiles=NULL, output=NULL, giggle_home="/sda/BioSoftware/giggle"){
# Plot
# sudo apt install python python-pip python-tk
# pip install matplotlib
# $GIGGLE_ROOT/scripts/giggle_heat_map.py \
#     -s $GIGGLE_ROOT/examples/rme/states.txt \
#     -c $GIGGLE_ROOT/examples/rme/EDACC_NAME.txt \
#     -i GSM1218850_MB135DMMD.peak.q100.bed.gz.result \
#     -o GSM1218850_MB135DMMD.peak.q100.bed.gz.result.3x11.pdf \
#     -n $GIGGLE_ROOT/examples/rme/new_groups.txt \
#     --x_size 3 \
#     --y_size 11 \
#     --stat combo \
#     --ablines 15,26,31,43,52,60,72,82,87,89,93,101,103,116,120,122,127 \
#     --state_names $GIGGLE_ROOT/examples/rme/short_states.txt \
#     --group_names $GIGGLE_ROOT/examples/rme/new_groups_names.txt
}
