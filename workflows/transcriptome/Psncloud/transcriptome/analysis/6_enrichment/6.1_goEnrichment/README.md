GO富集分析
#根据差异分析的结果，使用topGO分析差异基因的GO富集
# 程序输入

python 6.1_goEnrichment_analysis.py example/input/6.1_goEnrichment.conf 6.1_goEnrichment_analysis.R example/output/data.json
# 参数
```
Annotation <- "/home/R01/psn-cloud/transcriptome/analysis/example/Annotation.xls"
dIn <- "/home/R01/psn-cloud/transcriptome/analysis/5_diffExp/5.2_diffStats/example/output"
dOut <- "/home/R01/psn-cloud/transcriptome/analysis/6_enrichment/6.1_goEnrichment/example/output"
eneSet <- "DEG"
padjustMethod <- "BH"
topN <- 20
```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入目录  |   fIn     |       input/             | 差异统计结果目录
| 输出路径  |   dOut    |        output/          | 输出xls、pdf和json结果路径
|注释信息   |Annotation	|        annotation.tsv	   |文件全路径 # 线下提供，非分析结果
|校验方法   |padjustMethod |       BH              |BH,Bonferroni,Holm
|基因集     |geneSet     |         DEG             |DEG,up,down	
|GOTerm数   |topN        |        20               |10~30之间的整数 #选择前N个结果展示在图上					
# 输出
data.json
{comparegroup}.GO_enrichment.xls
{comparegroup}.topGO_{}_top10.xls


