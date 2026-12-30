差异表达分析
# 根据样品分组，比较组合和选择的差异分析软件进行差异表达分析
# 程序输入
```
python 5.1_diffExp_analysis.py 5.1_diffExp_analysis_default.conf
```
# 参数
```
    "input":"example/input/read_count.xls",
    "map":"example/input/map.tsv",
    "contrast":"example/input/compare.tsv",
    "outdir":"example/output",
    "method":"DESeq"

```
| 字段	            | 字段       | 默认值                       | 描述                                                   |
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ |
| 输入文件          | input      | example/input/read_count.xls | 所有样本read count
| 分组方案          | map        | example/input/map.tsv        | 样本分组方案
| 比较组合          | contrast   | example/input/compare.tsv    | 差异比较分组
| 差异表达分析方法  | method     | DESeq                        | 三种方法可选：DESeq, DESeq2, edgeR
| 输出路径          | outdir     | example/output/              | 结果输出路径

# 输出
read_count.{contrast}.{method}.DE_results.xls
