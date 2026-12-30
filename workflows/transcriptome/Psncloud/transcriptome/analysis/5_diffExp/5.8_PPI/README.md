蛋白网络互作分析
# 对差异基因结果进行蛋白互作网络分析
# 程序输入
```
python 5.8_PPI_analysis.py 5.8_PPI_analysis_default.conf
```
# 参数
```
    "indir":"example/input",
    "ppi":"example/input/ppi.tsv",
    "score":"0.95",
    "outdir":"example/output"

```
| 字段	            | 字段       | 默认值                       | 描述                                                   |
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ |
| 输入文件          | indir      | example/input		| 差异分析结果目录
| 蛋白互作文件      | ppi        | example/input/ppi.tsv        | 蛋白互作文件
| 互作分值	    | score      | 0.95                         | 0-1之间的数值
| 输出路径          | outdir     | example/output/              | 结果输出路径

# 输出
{contrast}.attributes.txt
{contrast}.network.txt
