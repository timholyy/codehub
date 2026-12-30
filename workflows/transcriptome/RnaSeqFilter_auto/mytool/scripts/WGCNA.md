### WGCNA

****

##### Usage

```
Rscript WGCNA.r -h|--help

#扬子路径
/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/software/R/R-3.4.2/bin/Rscript
/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/WGCNA/WGCNA.r

#240路径
```

##### 参数

- topGene：5000
- rsquaredCut：0.85
- power：R<sup>2</sup>大于0.85的第一个值，可自定义
- sampleCluster：单独执行第一步样品聚类

##### 输入

- group

```
#mRNA_group.txt
group/tab/sample
```

- fpkm

```
#fpkm
```

- trait

```
#格式和fpkm相似。可选，不给则使用group信息作为性状信息
第一行：tab/trait1/tab/trait2
第二行：sample/tab/value/tab/value
```

##### 输出

- moduleTraitCor

```
增加最相关模块和性状的散点图
```

