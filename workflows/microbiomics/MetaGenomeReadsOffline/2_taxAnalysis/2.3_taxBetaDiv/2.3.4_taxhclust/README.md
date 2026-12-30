# hclust 层次聚类分析
###线下分析
```
Rscript 2.3.4_taxhclust_analysis.R 2.3.4_taxhclust_analysis.conf
```
##输入文件为taxa_table_${level}_RC.tsv+taxa_table_${level}_${abundance}.tsv，来自1.5.2_TaxonAbdByGenes/input
## 分析步骤

### 线上分析

#### 客户修改了"分析设置"或"图表调整"并点击运行；
#### 此时 前端应传输1个修改后的*.conf文件
#### 进行完整绘图流程
```
Rscript 2.3.4_taxhclust_analysis.R 2.3.4_taxhclust_analysis.conf
```
**R3.6的conda环境**

#### 输入的分组文件：

```
RawSampleID	NewSampleName	Treat1
11	11	A
13	13	A
19	19	A
20	20	B
21	21	B
59	59	B
```

**需要注意的是第一列和第三列，分别代表样本名和对应的组名，第二列为图片中展示名称**


#### 配置文件：
##### 详见各文件内注释


#### 输出文件：

```
output/
├── hclust.tre
├── hclust_tre.png
├── hclust_tre.pdf
└── hclust_tre.svg
```
