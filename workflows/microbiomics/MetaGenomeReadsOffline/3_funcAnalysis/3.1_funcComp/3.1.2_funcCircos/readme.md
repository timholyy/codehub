## 输入文件

```
input/
├── {database}_{level}_{abundance}.tsv
├── group.tsv

```
输入文件来源： 1.5.4_FuncAbdByGenes

## 运行命令

```R
# 有参数配置文件3.1.2_funcCircos.conf:

Rscript 3.1.2_funcCircos.R 3.1.2_funcCircos.conf

# 变量已加载到R环境:

Rscript 3.1.2_funcCircos.R

```


## 结果文件

```R

output/
├── Circos.png
├── Circos.pdf
└── Circos.svg

```

## 安装包版本
```R

Rscript (R) version 4.2.0
Package circlize version 0.4.15
Package rsvg version 2.3.1
Package rjson version 0.2.21
Package stringr version 1.4.0
Package RColorBrewer version 1.1-3
Package phyloseq version 1.40.0

```
