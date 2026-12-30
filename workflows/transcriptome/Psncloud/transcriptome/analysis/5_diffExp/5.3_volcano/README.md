火山图和MA图

# 程序输入
```
python 5.3_volcano_analysis.py 5.3_volcano_analysis.conf
```
# 参数
```
    "input":"example/input/Col_0AB_vs_wrky33AB.DESeq.xls,example/input/Col_0Mock_vs_Col_0AB.DESeq.xls,example/input/Col_0Mock_vs_wrky33Mock.DESeq.xls,example/input/wrky33Mock_vs_wrky33AB.DESeq.xls",
    "FC":2,
    "sigMethod":"pvalue",
    "outdir":"example/output",
    "sigLevel":0.05


```

| 字段	            | 字段       | 默认值                       | 描述                                                   |
| ----------------  | --------   | ------------------------     | ------------------------------------------------------ |
| 输入文件          | input      | example/input/*xls           | 各比较组差异表达结果统计文件，文件数大于2时用逗号隔开
| 差异倍数          | FC         | 2                            | 处理组/对照组的倍数
| 显著性检验方法    | sigMethod  | pvalue                       | pvalue或padjust
| 显著性水平        | sigLevel   | 0.05                         | 取值范围[0,1]
| 输出路径          | outdir     | example/output               | 结果输出路径

# 输出
Col_0AB_vs_wrky33AB.json
Col_0Mock_vs_Col_0AB.json
Col_0Mock_vs_wrky33Mock.json
wrky33Mock_vs_wrky33AB.json
