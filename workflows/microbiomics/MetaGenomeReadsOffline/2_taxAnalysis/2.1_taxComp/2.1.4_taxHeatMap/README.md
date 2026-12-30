# 物种丰度热图  

2.1.4_heatmap_analysis.R 用于生成热图json文件

## 程序输入
```
Rscript 2.1.4_heatmap_analysis.R 2.1.4_heatmap_analysis.conf
```
## 参数
```
indir <- "input" 
mapdir <- ""
map <- "map.tsv"
level <- "species" # phylum, class, order, family, genus, species
abundance <- "RC" #RC, RPKM, PPM, TPM
delUnanno <- T # T, F
scale <- "row" # none, log10, row, col
topN <- 20 # 1..50
group <- F # T, F
# rowClusterMethod
## c("ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "none")
rowClusterMethod <- "average"
# colClusterMethod
## c("ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "none")
colClusterMethod <- "average"
outdir <- "output"

```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入目录  | indir     | input           | 文件夹全路径 #taxa_table_${level}_${abundance}.tsv位置  |
| 分组路径  | mapdir    | ""              | 适应线下脚本的参数，默认为空字符串                      |
| 分组方案  | map       | map.tsv         | 文件全路径 #选择样品                                    |
| 分类水平  | level     | species         | phylum, class, order, family, genus, species #门、纲、目、科、属、种    | 
| 丰度单位  | abundance | RC              | RC, RPKM, PPM, TPM                                      |
| 去除未注释| delUnanno | T               | T, F #去除未注释, 不去除未注释                          |
| 标准化    | scale     | row             | none, log10, row, col #无处理, 对数标准化，按行标准化, 按列标准化       |
| 分组处理  | group     | F               | T, F #按组内样本求均值, 无处理                          |
| 丰度取值  | topN      | 10              | [1,50] #整数                                            |
| 物种聚类算法     | rowClusterMethod   | average   | ward.D, ward.D2, single, complete, average, mcquitty, median, centroid, none |
| 样本聚类算法     | colClusterMethod   | average   | ward.D, ward.D2, single, complete, average, mcquitty, median, centroid, none |
| 输出目录  | outdir    | output          | 全路径 #输出目录                                        |

## 输入
```
taxa_table_${level}_${abundance}.tsv #门、纲、目、科、属、种水平绝对丰度表,文件来源：1.2.2_TaxonAbdByReads章节
map.tsv  
根据map.tsv选择样品，制表符分隔，第一列样品ID，第二列显示名, 第三列分组

RawSampleID     NewSampleName   Treat1
A01	A01	A
A02	A02	A
A03	A03	A
A04	A04	A
B01	B01	B
B02	B02	B
B03	B03	B
B04	B04	B
C01	C01	C
C02	C02	C
C03	C03	C
C04	C04	C

```
## 输出
heatmap.json

