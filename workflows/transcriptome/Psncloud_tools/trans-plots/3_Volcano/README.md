火山图

# 程序输入
```
python volcano_analysis.py volcano_analysis.conf
```
# 参数
```
    "input":"example/input/input.txt",
    "FC":2,
    "sigLevel":0.05,
    "ylimit":"None",
    "outdir":"example/output"
```

| 字段	            | 字段       | 默认值                       | 描述                                                   |
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ |
| 输入文件          | input      | example/input/input.txt      | 差异表达分析结果中特定列组成的文件
| 差异倍数          | FC         | 2                            | 处理组/对照组的倍数
| y轴限度           | ylimit     | None                         | None或数值
| 显著性水平        | sigLevel   | 0.05                         | 取值范围[0,1]
| 输出路径          | outdir     | example/output               | 结果输出路径

# 输出
data.json
