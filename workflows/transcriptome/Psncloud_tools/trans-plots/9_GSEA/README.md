# GSEA
#基因集富集分析（GSEA）不需要指定明确的差异基因阈值，把所有基因按照在两组样本中的差异表达程度进行排序，然后采用统计学方法检验预先设定的基因集合是否在排序表的顶端或低段富集。使用clusterprofiler对基因集进行GSEA分析。

# 程序输入

```
Rscript GSEA.R GSEA.conf
```

# 参数

```
# input and output
fc <- "input/fc.tsv"
outdir <- "output/"

# params
## gmt
### c("c1.all.v7.5.1","c2.all.v7.5.1","c2.cgp.v7.5.1","c2.cp.biocarta.v7.5.1","c2.cp.kegg.v7.5.1","c2.cp.pid.v7.5.1","c2.cp.reactome.v7.5.1","c2.cp.v7.5.1","c2.cp.wikipathways.v7.5.1","c3.all.v7.5.1","c3.mir.mir_legacy.v7.5.1","c3.mir.mirdb.v7.5.1","c3.mir.v7.5.1","c3.tft.gtrd.v7.5.1","c3.tft.tft_legacy.v7.5.1","c3.tft.v7.5.1","c4.all.v7.5.1","c4.cgn.v7.5.1","c4.cm.v7.5.1","c5.all.v7.5.1","c5.go.bp.v7.5.1","c5.go.cc.v7.5.1","c5.go.mf.v7.5.1","c5.go.v7.5.1","c5.hpo.v7.5.1","c6.all.v7.5.1","c7.all.v7.5.1","c7.immunesigdb.v7.5.1","c7.vax.v7.5.1","c8.all.v7.5.1","h.all.v7.5.1","msigdb.v7.5.1","使用自定义数据集")
gmt <- "msigdb.v7.5.1"

## id_type
### c("Symbol","ENTREZID")
id_type <- "Symbol"

## custom_gmt
### c("input/gene.gmt")
custom_gmt<-"input/gene.gmt"

## nPerm
### ~[100, 10000] & integer
nPerm <- 1000

## pvalueCutoff
### ~(0,1]
pvalueCutoff <- 1


## pAdjustMethod
### c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY","fdr", "none")
pAdjustMethod <- "BH"

## minGSSize
### integer
minGSSize=100

## maxGSSize
### integer
maxGSSize=500


## plot_num
### integer
plot_num=10
```

参数中文名                    |参数英文名     |默认值        |取值范围                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |描述
:-----------------------------|:--------------|:-------------|:------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:------------------------------------------------------------------------------------------------------------------
输入文件1                     |fc             |input/fc.tsv  |-                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |比较组每个gene的log2FC结果
输入文件2                     |gmt            |gene_set.tsv  |c("c1.all.v7.5.1","c2.all.v7.5.1","c2.cgp.v7.5.1","c2.cp.biocarta.v7.5.1","c2.cp.kegg.v7.5.1","c2.cp.pid.v7.5.1","c2.cp.reactome.v7.5.1","c2.cp.v7.5.1","c2.cp.wikipathways.v7.5.1","c3.all.v7.5.1","c3.mir.mir_legacy.v7.5.1","c3.mir.mirdb.v7.5.1","c3.mir.v7.5.1","c3.tft.gtrd.v7.5.1","c3.tft.tft_legacy.v7.5.1","c3.tft.v7.5.1","c4.all.v7.5.1","c4.cgn.v7.5.1","c4.cm.v7.5.1","c5.all.v7.5.1","c5.go.bp.v7.5.1","c5.go.cc.v7.5.1","c5.go.mf.v7.5.1","c5.go.v7.5.1","c5.hpo.v7.5.1","c6.all.v7.5.1","c7.all.v7.5.1","c7.immunesigdb.v7.5.1","c7.vax.v7.5.1","c8.all.v7.5.1","h.all.v7.5.1","msigdb.v7.5.1","使用自定义数据集")        |默认可以选择MSigDB数据库基因集，如果不使用MSigDB数据基因集，则提供自定义基因集
输出路径                      |output         |output/       |-                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |结果输出路径
输出图片数量                  |plot_num       |10            |整数                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |输出富集的图片数量
输出图片格式                  |plot_layout    |png           |c("png","pdf","svg")                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |输出富集的图片格式
自定义数据集输入文件          |custom_gmt     |input/gene.tsv|-                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |自定义数据集输入文件，当输入文件2的取值为使用自定义数据集，下拉导入数据集文件
置换次数                      |nPerm          |1000          |100-100000之间整数                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |置换次数
geneID类型                    |id_type        |Symbol        |c("Symbol","ENTREZID")                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     |输入数据geneID的类型
pvalue 阈值                   |pvalueCutoff   |1             |（0,1]                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     |pvalue 阈值
p值矫正算法                   |pAdjustMethod  |BH            |c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY","fdr", "none")                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    |p值矫正算法
最小基因集                    |minGSSize      |10            |整数                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |最小基因集
最大基因集                    |maxGSSize      |500           |整数                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |最大基因集

# 输出
GSEA.tsv
example.png
picture.zip
