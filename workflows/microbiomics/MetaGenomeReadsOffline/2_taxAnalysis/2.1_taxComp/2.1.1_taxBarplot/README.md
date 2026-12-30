# 物种组成

2.1.1_taxa_composition_analysis.R 用于交互柱状图

## 程序输入
```
Rscript 2.1.1_taxa_composition_analysis.R 2.1.1_taxa_composition_analysis.conf
```
## 参数
```
indir <- "input"; 
mapdir <- ""
outdir <- "output";
map <- "map.tsv";
level <- "species"; # phylum, class, order, family, genus, species
type <- "r"; # r: read counts, g: gene
normal <- T; # T, F
delUnanno <- T; # T, F
process <- "None"; # None, Sepr_Avg, Oa_Avg
topN <- 10; # 1..50

```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入目录  | indir     | input           | 文件夹全路径 #taxa_table_${level}_${abundance}.tsv位置  |
| 分组路径  | mapdir    | ""              | 适应线下脚本的参数，默认为空字符串                      |                
| 分组方案  | map       | map.tsv         | 文件全路径 #选择样品                                    |
| 分类水平  | level     | species         | phylum, class, order, family, genus, species #门、纲、目、科、属、种    | 
| 丰度单位  | abundance | RC              | RC, RPKM, PPM, TPM                                      |
| 归一化    | normal    | T               | T, F #归一化, 不归一化                                  |
| 去除未注释| delUnanno | T               | T, F #去除未注释, 不去除未注释                          |
| 数据处理  | process   | None            | None, Sepr_Avg, Oa_Avg #无处理, 组内均值, 按组总体均值  |
| 丰度取值  | topN      | 10              | [1,50] #整数                                            |
| 输出目录  | outdir    | output          | 全路径 #输出目录                                        |

## 输入
```
taxa_table_${level}_${abundance}.tsv #门、纲、目、科、属、种水平绝对丰度表,文件来源：1.2.2_TaxonAbdByReads章节
map.tsv  
根据map.tsv选择样品，制表符分隔，第一列样品ID，第二列显示名, 第三列分组

RawSampleID     NewSampleName   Treat1
A01	A01	A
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
taxa_summary.tsv
```
Taxon   A01     A02     A03     A04     B01     B02     ...
s_Entotheonella factor  0.005747        0.064235        0.029857        0.025453        0.000429        0.000121...
s_Synechococcus C sp000230675   0       0       0       0       0.023695        0.039001       ...
s_Nitrosopumilus catalinensis   0       0       0       0       0.024554        0.015238       ...
s_Halarcobacter bivalviorum     0.002189        0.061591        0.018246        0.1077  0       0       ...
s_PSRF01 sp013817595    0       0       0       0       0.027988        0.020801        ...
s_Sulfurimicrobium sp003104895  0.052545        0.072694        0.051006        0.083837        8.6e-05 6e-05   ...
s_Nitrosopumilus sp905616385    0       0       0       0       0.05194 0.036824        ...
s_Brocadia sapporoensis 0.325807        0.002115        0.101389        0.0035  0.000258        6e-05   ...
s_WTGL01 sp009845425    0       0       0       0       0.036229        0.031926        ...
s_Ketobacter sp002708905        0       0.00185 0       0.000159        0.071257        0.05702 ...
Others  0.363036        0.491137        0.367804        0.395004        0.22735 0.239315        ...

```



