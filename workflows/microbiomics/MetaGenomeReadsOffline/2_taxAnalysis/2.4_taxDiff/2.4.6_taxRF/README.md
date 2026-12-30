## taxRF
```
python 2.4.6_taxRF.py 2.4.6_taxRF.conf
```
## 输入文件
```
输入文件为taxa_table_${level}_${abundance}.tsv;来源于1.5.2_TaxonAbdByGenes/input
```

## level
### c("phylum", "class", "order", "family", "genus", "species")


## type
### c("reads_count", "PPM", "RPKM", "TPM")


## annotation 去除注释
### 是 -> "annotation" : true

## 输出文件
```
data.json
```
