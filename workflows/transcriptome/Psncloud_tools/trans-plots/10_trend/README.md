趋势分析
#根据聚类分析中层次聚类的结果，将差异基因按照表达模式的不同，划分到不同的Cluster（同一个Cluster中的基因表达趋势相近），从而获得基因的聚类结果
# 程序输入

Rscript trend_analysis.R trend_analysis.conf
# 参数
```
list <- "input/list.txt"
outdir <- "output/"
fpkm <- "input/fpkm.tsv"
map <- "input/map.tsv"
```
参数中文名     |参数英文名         |默认值        |取值范围                           |描述
:--------------|:------------------|:-------------|:----------------------------------|:---------------------------------------
输入文件1      |fpkm               |input/fpkm.tsv|-                                  |fpkm表达量结果
输入文件2      |list               |input/list.txt|-                                  |gene list
输入文件3      |map                |input/map.tsv |-                                  |样品分组
输出路径       |output             |output/       |-                                  |PNG、PDF、SVG 图片结果输出路径
subcluster数   |subcluster         |9             |2~20之间的整数                     |Cluster数目
数据处理       |data_processing    |F             |c("T","F")                         |数据按组进行预处理
聚类算法       |clustering_method  |complete      |c("complete", "average", "single",)|聚类算法
距离算法       |clustering_distance|euclidean     |c("euclidean",  "manhattan")       |距离算法
标准化         |scale              |row           |c("none", "log10", "row")          |标准化方法

# 输出
cluster.tsv cluster_plots.pdf cluster_plots.png cluster_plots.svg

