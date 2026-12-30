## 输入文件

```
input/
├── {database}_{level}_{abundance}.tsv
├── group.tsv

```
输入文件来源：1.5.4_FuncAbdByGenes

## 运行命令

```R
# 有参数配置文件3.3.2_funcDiffStat.conf:

Rscript 3.3.2_funcDiffStat.R ./3.3.2_funcDiffStat.conf

# 变量已加载到R环境:

Rscript 3.3.2_funcDiffStat.R

```


## 结果文件

```R

output/
├── DiffStat.png
├── DiffStat.pdf
└── DiffStat.svg
└── P.value.xls
└── bartlett_P.value.xls
└── Normality_P.value.xls
└── posthoc_test-P.value.xls
└── Abundance.tsv

```

## 安装包版本
```R

Rscript (R) version 4.2.0
Package grid version 4.2.0
Package ggplot2 version 3.3.6
Package ggpubr version 0.4.0
Package cowplot version 1.1.1
Package PMCMRplus version 1.9.6
Package ggsignif version 0.6.3
Package RColorBrewer version 1.1-3
Package reshape2 version 1.4.4
Package patchwork version 1.1.1
Package rstatix version 0.7.0

```
