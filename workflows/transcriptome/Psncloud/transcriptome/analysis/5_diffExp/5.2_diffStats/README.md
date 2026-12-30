差异表达结果统计
#对差异表达分析结果，添加基因上下调信息和基因注释，并统计各比较组中差异基因的数目
# 程序输入
```
perl  5.2_diffStats_analysis.pl 5.2_diffStats_analysis.conf
```
# 参数
```
$method = 'DESeq';
$DE_results = 'example/input/read_count.Col_0AB_vs_wrky33AB.DESeq.DE_results.xls,example/input/read_count.Col_0Mock_vs_Col_0AB.DESeq.DE_results.xls,example/input/read_count.Col_0Mock_vs_wrky33Mock.DESeq.DE_results.xls,example/input/read_count.wrky33Mock_vs_wrky33AB.DESeq.DE_results.xls';
$FC = 2;
$sigMethod = 'pvalue';
$sigLevel = 0.05;
$outdir = 'example/output/';
$Annotation = 'example/input/Annotation.xls';
```

| 字段	            | 字段       | 默认值                           | 描述                                                   |
| ----------------  | --------   | ------------------------         | ------------------------------------------------------ |
| 差异表达分析方法  | method     | DESeq                            | 三种方法可选：DESeq, DESeq2, edgeR
| 输入文件1         | DE_results | example/input/*.DE_results.xls   | 差异表达分析结果文件，文件数大于2时用逗号隔开
| 输入文件2         | Annotation | example/input/Annotation.xls     | 基因注释文件
| 差异倍数          | FC         | 2                                | 处理组/对照组的倍数
| 显著性检验方法    | sigMethod  | pvalue                           | pvalue或padjust
| 显著性水平        | sigLevel   | 0.05                             | 取值范围[0,1]
| 输出路径          | outdir     | example/output/                  | 结果输出路径

# 输出
Col_0AB_vs_wrky33AB.DESeq.xls
Col_0Mock_vs_Col_0AB.DESeq.xls
Col_0Mock_vs_wrky33Mock.DESeq.xls
wrky33Mock_vs_wrky33AB.DESeq.xls
data.json
