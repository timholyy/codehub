GO富集分析
#根据差异分析的结果，使用topGO分析差异基因的GO富集
# 程序输入

python 7_goEnrichment_analysis.py input/7_goEnrichment.conf 6.7_goEnrichment_analysis.R output/data.json
# 参数
```
gene2GO <- "/home/R01/psn-cloud/tools/7_goEnrichment/input/gene2GO"
dOut <- "/home/R01/psn-cloud/tools/7_goEnrichment/output"
genelist <- "/home/R01/psn-cloud/tools/7_goEnrichment/input/genelist"
padjustMethod <- "BH"
topN <- 20
```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入目录  |   gene2GO  |       "gene2GO"      |  GO注释 ，上传文件
| 输出路径  |   dOut    |        output/          | 输出xls和json结果路径
|基因列表   |genelist   |        "genelist"  	   | 用于富集的基因列表 ，线上输入或上传文件
|校验方法   |padjustMethod |       BH              |BH,Bonferroni,Holm
|GO term数   |topN        |        20               |10~30之间的整数 #选择前N个结果展示在图上					
# 输出
data.json
GO_enrichment.xls
topGO_{}_top10.xls


