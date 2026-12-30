表达量分析
#根据表达量的计算结果,得到每个样本鉴定得到的基因 Upset图
# 程序输入

python 4.1_expression_plot.py 4.1_expression_plot.conf
# 参数
```
    "input" : "input/matrix.txt",
    "map"   : "input/map.tsv",
    "output" : "output/"
```
| 字段       | 字段          | 默认值                   | 描述                                                   |
| --------   | --------      | ------------------------ | ------------------------------------------------------ |
| 输入文件  |   input        |       input/matrix.txt   | 表达量矩阵结果
| 分组方案  |   map          |       input/map.tsv      | 样品分组情况
| 输出路径  |   output       |        output/           | 输出filter_matrix.xls和data.json

# 输出

filter_matrix.xls
data.json
