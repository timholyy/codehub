趋势分析
#根据聚类分析中层次聚类的结果，将差异基因按照表达模式的不同，划分到不同的Cluster（同一个Cluster中的基因表达趋势相近），从而获得基因的聚类结果
# 程序输入

python 5.5_trend_analysis.py  5.5_trend_analysis.conf  5.5_trend_analysis.R 
# 参数
```
DE_dir <- "input/"
outdir <- "output/"
fpkm <- "input/fpkm.xls"
map <- "input/map.tsv"
```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入文件  |   fpkm   |       input/fpkm.xls      | 表达量矩阵结果
| 输入文件  |   DE_dir   |       input/            | 5.2输出的差异结果
| 输入文件  |   map     |       input/map.tsv      | 样品分组
| 输出路径  |   outdir  |         output/          | 输出data.json结果路径

# 输出
data.json

