差异表达分析
# 根据样品分组，比较组合和选择的差异分析软件进行差异表达分析以及差异基因数目统计
# 程序输入
```
python diffExp_analysis.py diffExp_analysis.conf
```
# 参数
```
    "input":"example/input/read_count.tsv",
    "map":"example/input/map.tsv",
    "contrast":"example/input/compare.tsv",
    "outdir":"example/output",
    "method":"DESeq",
    "FC":2,
    "sigMethod":"pvalue",
    "sigLevel":0.05
    
    

```
| 字段	            | 字段       | 默认值                       | 描述                                                   |
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ |
| 输入文件          | input      | example/input/read_count.tsv | 所有样本read count
| 分组方案          | map        | example/input/map.tsv        | 样本分组方案
| 比较组合          | contrast   | example/input/compare.tsv    | 差异比较分组
| 差异表达分析方法  | method     | DESeq                        | 三种方法可选：DESeq, DESeq2, edgeR
| 差异倍数          | FC         | 2                            | 处理组/对照组的倍数
| 显著性检验方法    | sigMethod  | pvalue                       | pvalue或padjust
| 显著性水平        | sigLevel   | 0.05                         | 取值范围[0,1]
| 输出路径          | outdir     | example/output/              | 结果输出路径

# 输出
```
read_count.{contrast}.{method}.DE_results.xls
DEG_stat.txt
data.json
results.zip

```

