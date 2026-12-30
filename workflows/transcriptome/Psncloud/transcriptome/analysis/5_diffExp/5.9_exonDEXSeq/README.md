外显子差异分析

# 程序输入
```
Rscript 5.9_exonDEXSeq_analysis.R 5.9_exonDEXSeq_analysis.conf
```
# 参数
```
map <- "example/input/map.tsv"
contrast <- "example/input/compare.tsv"
gff <- "example/input/DEXSeq.gff"
padj <- 0.05
indir <- "example/input"
outdir <- "example/output"


```

| 字段	            | 字段       | 默认值                       | 描述                                                   
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ 
| 输入路径          | indir      | example/input                | {sample}.counts文件所在目录
| 输入文件1         | map        | example/input/map.tsv        | 样品分组
| 输入文件2         | contrast   | example/input/compare.tsv    | 差异比较组合（各比较分组中的样本必须有生物学重复）
| 输入文件3         | gff        | example/input/DEXSeq.gff     | 外显子注释信息文件
| 显著性水平        | padj       | 0.05                         | 取值范围[0-1]
| 输出路径          | outdir     | example/output               | 结果输出路径

# 输出
all.exonDEXSeq.tar.gz
