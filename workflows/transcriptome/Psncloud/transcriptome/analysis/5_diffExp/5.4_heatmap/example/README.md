 聚类分析
# 动态图
## 根据差异基因表达量的结果，得到差异基因的聚类热图
## 程序输入

```
python 5.4_heatmap_analysis.py input/5.4_heatmap_analysis.conf 5.4_heatmap_analysis.R output/data.json
# 参数
input = 'input/fpkm.xls';
input = 'input/map.tsv';
output= 'output';
```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入文件  |   fIn     |       input/fpkm.xls     | fpkm表达量结果
| 输出路径  |   dOut    |         output/          | 输出json结果路径

# 输出
cor_pearson.json

# 静态图
## 程序输入
```
Rscript 5.4_heatmap_plot.R input/5.4_heatmap_plot.conf
# 参数
# input and output
dOut <- "output/"
map <- "/home/R07/psn-cloud/5.4_heatmap/example/input/map.tsv"
exp <- "/home/R07/psn-cloud/5.4_heatmap/example/input/fpkm.xls"
dIn <- "/home/R01/psn-cloud/transcriptome/analysis/5_diffExp/5.2_diffStats/example/output"
# params
## scale  均一化方法
### c("none", "log10", "row")
scale <- "row"
## Group  是否按组取均值
### T | F
group <- F

# 以下为绘图参数

## clustering_distance  聚类距离计算方法
### c("euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski")
clustering_distance <- "euclidean"
## clustering_method_rows  聚类方法
### c("ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "none")
clustering_method <- "complete"

##是否对行或列聚类
cluster_rows = TRUE
cluster_cols = TRUE

## analysis  控制是否重新绘图的参数
analysis = TRUE

## 全局字号 [1,20] 
fontsize = 10

## 热图填充颜色
heatmap_fil="bl2rd" 

## 显示分组
show_annotation = TRUE

## 显示样品名
show_colnames= TRUE

## 样品名字号 [1,20]
fontsize_col = 10

## 样品名旋转角度 ("270", "0", "45", "90", "315")
angle_col = 270

## 显示基因名
show_rownames = TRUE
## 基因名字号 [1,20]
fontsize_row = 5

## 显示数值
display_numbers = TRUE
## 数值字号 [1,20]
fontsize_number = 3

## 是否显示图例
legend = TRUE

## 是否显示分组图例
annotation_legend = TRUE

## 样品聚类树高度 [0,50]
treeheight_col = 50

## 基因聚类树高度 [0,50]
treeheight_row = 50

## 主标题
main = 'heatmap'

## 输出文件宽度和高度 [1,50] 
file_width=10
file_height=10

```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入文件  |   dIn     |       input            | 差异分析结果，对应5.2
| 输入文件  |   map     |       "fpkm"            | 表达量，项目的input/fpkm/fpkm.xls
| 输入文件  |   exp     |       "map.tsv"            | 分组表
| 输出路径  |   dOut    |         output/          | 输出结果的路径

## 结果文件
heatmap.pdf
heatmap.png
