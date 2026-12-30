# network construction

## 程序输入
```
python 2.5.1_createNet.py 2.5.1_createNet.conf 2.5.1_createNet.R 
```

## 输入文件
```
输入文件为：taxa_table_species_RC.tsv；来源于1.5.2_TaxonAbdByGenes/input
```
## 参数
```
input <- 'input/table_filtered_w_tax.xls'
map <- 'input/map.tsv'

## method 
### c("spearman","sparcc","pearson")
method <- "spearman"

otu_size <- 10
otu_freq <- NULL

auto_r <- TRUE
pos_r <- 0.6
neg_r <- 0.6

```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入文件  | input     | table_filtered_w_tax.xls | 文件全路径                                              |
| 分组方案  | map       | map.tsv         | 文件全路径                                              |
| 丰度低于  | otu_size  | 10              | ~[3, 30] & integer                                      |
| 频数低于  | otu_freq  | NULL            | ~[5, 20] & integer 或者 NULL #NULL根据输入样本数量判断  |
| 关联关系算法 | method | spearman        | c("spearman","sparcc","pearson")                        |
| 自动选择阈值| auto_r     | TRUE             | TRUE, FALSE #是否自动选择相关性阈值                 |
| 正相关阈值| pos_r     | 0.6             | ~[0.6, 1]               |
| 负相关阈值| neg_r     | 0.6             | ~[0.6, 1]               |

##输出文件
```
data.json
data.txt
```
