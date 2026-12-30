聚类分析
#根据差异分析的结果，使用clusterprofiler的enricher分析差异基因的GO富集
# 程序输入

python 8_keggEnrichment_analysis.py input/8_keggEnrichment.conf 8_keggEnrichment_analysis.R output/data.json
# 参数
```
gene2KEGG <- "/home/R01/psn-cloud/tools/8_keggEnrichment/input/gene2KEGG"
dOut <- "/home/R01/psn-cloud/tools/8_keggEnrichment/output"
genelist <- "/home/R01/psn-cloud/tools/8_keggEnrichment/input/genelist"
pathway <- "ath"
keggDB <- "/home/R01/psn-cloud/tools/8_keggEnrichment/input/"
padjustMethod <- "BH"

topN <- 20
```
| 字段      | 字段      | 默认值                   | 描述                                                   |
| --------  | --------  | ------------------------ | ------------------------------------------------------ |
| 输入目录  |   gene2KEGG  |       "gene2KEGG"      |  KEGG注释 ，上传文件
| 输出路径  |   dOut    |        output/          | 输出xls和json结果路径
|物种pathway  |pathway    |        ath	          |  kegg中物种拉丁名的缩写
|基因列表   |genelist   |        "genelist"  	   | 用于富集的基因列表 ，线上输入或上传文件
|基因集     |keggDB     |         KEGGDB             |  kegg数据库位置
|校验方法   |padjustMethod |       BH              |BH,Bonferroni,Holm
|pathway数   |topN        |        20               |10~30之间的整数 #选择前N个结果展示在图上					
# 输出
data.json
{comparegroup}.KEGG_enrichment.xls


