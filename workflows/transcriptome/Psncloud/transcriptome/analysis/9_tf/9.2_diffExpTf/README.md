差异表达转录因子统计
# 程序输入
```
python 9.2_diffExpTF_analysis.py example/input/9.2_diffExpTF_analysis.conf example/output/data.json 
```
# 参数
```
    "dIn":"example/input",
    "dOut":"example/output",
    "allTF":"example/input/all.TF.xls"
```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入路径  |    dIn    |       example/input    | 5.2差异分析结果路径
| 输出路径  |   dOut    |         example/output                   | 输出结果路径 
| TF注释文件  |   allTF    |        example/input/all.TF.xls                   | TF注释的文件

# 输出
{diffgroup}.TF.deg.stat.xls
{diffgroup}.TF.deg.xls
