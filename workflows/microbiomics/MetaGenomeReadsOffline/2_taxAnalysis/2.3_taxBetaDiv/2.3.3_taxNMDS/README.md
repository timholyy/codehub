## NMDS
## 运行代码
python 2.3.3_taxNMDS.py 2.3.3_taxNMDS_analysis.conf 2.3.3_taxNMDS_analysis.R output/taxNMDS_data.json

##输入文件为“taxa_table_species_RC.tsv”，来自1.5.2_TaxonAbdByGenes/input/

#### 输入距离矩阵文件：

```
input/
├── bray_curtis_distance.txt
├── jaccard_distance.txt
├── unweighted_unifrac_distance.txt
└── weighted_unifrac_distance.txt
```

#### 输入的分组文件：map.tsv

```
SampleID	Treat1
11	A
13	A
19	A
20	B
21	B
59	B
```

**需要注意的是第一列和第四列，分别代表样本名和对应的组名，其他的列的暂无意义**


#### 输出文件：
taxNMDS_data.json
