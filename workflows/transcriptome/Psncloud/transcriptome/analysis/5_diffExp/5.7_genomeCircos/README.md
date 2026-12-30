基因组圈图

# 程序输入
```
Rscript 5.7_genomeCircos_plot.R 5.7_genomeCircos_plot.conf
```
# 参数
```
cytoBand <- "example/input/cytoband.txt"
indir <- "example/input"
outdir <- "example/output"


```

| 字段	            | 字段       | 默认值                       | 描述                                                   
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ 
| 输入文件1         | cytoBand   | example/input/cytoband.txt   | 染色体信息文件
| 输入路径          | indir      | example/input                | 差异表达结果统计的输出目录，即5.2的输出目录
| 输出路径          | outdir     | example/output               | 结果输出路径

# 输出
genomeCircos.pdf
genomeCircos.png
