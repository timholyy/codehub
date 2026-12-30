# 物种组成

2.1.2_krona_analysis.R 用于krona网页图

## 程序输入
```
Rscript 2.1.2_krona_analysis.R 2.1.2_krona_analysis.conf

```
## 参数
```
indir <- "input";
mapdir <- ""
map <- "map.tsv";
abundance <- "RC" #RC,RPKM,PPM,TPM
normal <- T; # T, F
delUnanno <- T; # T, F
outdir <- "output";
```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入目录  | indir     | input           | 文件夹全路径 #taxa_table_species_${abundance}.tsv位置   |
| 分组路径  | mapdir    | ""              | 适应线下脚本的参数，默认为空字符串                      |
| 分组方案  | map       | map.tsv         | 文件全路径 #选择样品                                    |
| 丰度单位  | abundance | RC              | RC,RPKM,PPM,TPM                                         |
| 归一化    | normal    | T               | T, F #归一化, 不归一化                                  |
| 去除未注释| delUnanno | T               | T, F #去除未注释, 不去除未注释                          |
| 输出目录  | outdir    | output          | 全路径 #输出目录                                        |

## 输入
```
taxa_table_species_${abundance}.tsv #种水平绝对丰度表，文件来源：1.2.2_TaxonAbdByReads章节
map.tsv  
根据map.tsv选择样品，制表符分隔，第一列样品ID，第二列显示名, 第三列分组

RawSampleID     NewSampleName   Treat1
01	A01	A
A02	A02	A
A03	A03	A
A04	A04	A
B01	B01	B
B02	B02	B
B03	B03	B
B04	B04	B
C01	C01	C
C02	C02	C
C03	C03	C
C04	C04	C

```
## 输出
krona.html

