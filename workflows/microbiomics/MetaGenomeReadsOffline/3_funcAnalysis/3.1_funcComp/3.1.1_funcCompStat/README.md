# 功能组成

3.1.1_func_composition_stat.R 用于交互柱状图

## 程序输入
```
Rscript 3.1.1_func_composition_stat.R 3.1.1_func_composition_stat.conf

```
## 参数
```
indir <- "input" 
mapdir <- ""
outdir <- "output"
map <- "map.tsv"
database <- "KEGG" 
level <- "KO" 
abundance <- "RC" #RC, RPKM, TPM
normal <- T # T, F
process <- "None" # None, Sepr_Avg, Oa_Avg
topN <- 10 # 1..50

```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入目录  | indir     | input/          | 文件夹全路径 #${database}_${level}_${abundance}.tsv位置 |
| 分组路径  | mapdir    | ""              | 适应线下脚本的参数，默认为空字符串                      |
| 分组方案  | map       | map.tsv         | 文件全路径 #选择样品                                    |
| 数据库    | database  | KEGG            | eggNOG, GO, KEGG, ... #更多数据库名称见1.5.4章节        |
| 水平      | level     | KO              | KO, Family, ... #更多水平见1.5.4章节                    |
| 丰度单位  | abundance | RC              | RC, RPKM, TPM                                           |
| 归一化    | normal    | T               | T, F #归一化, 不归一化                                  |
| 数据处理  | process   | None            | None, Sepr_Avg, Oa_Avg #无处理, 组内均值, 按组总体均值  |
| 丰度取值  | topN      | 10              | [1,50] #整数                                            |
| 输出目录  | outdir    | output/         | 全路径 #输出目录                                        |

## 输入
```
${database}_${level}_${abundance}.tsv #功能丰度表,文件来源：1.5.4_FuncAbdByGenes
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
function_summary.tsv
```
Term    A01     A02     A03     A04     B01     B02     ...
K02703  0       0       0       0       0.034143        0.038084        ...
K13993  0.003642        0.136574        0.024139        0.133985        0.000164        0.000359        ...
K01601  0.006764        0.005787        0.003576        0.003489        0.036277        0.050419        ...
K02874  0.004683        0       0       0       0.054662        0.043114        ...
K02864  0.054631        0.060185        0.033974        0.066992        0.014938        0.013653        ...
K07237  0.377732        0.015046        0.092535        0.002094        0       0       ...
K02909  0.001041        0.005787        0.001788        0.002791        0.092745        0.074012        ...
K02863  0.080645        0.109954        0.535986        0.01605 0.009192        0.009341        ...
K04077  0.049948        0.038194        0.018328        0.042568        0.12541 0.090778        ...
K02860  0       0       0       0       0.069764        0.06503 ...
Others  0.420915        0.628469        0.289665        0.732032        0.596842        0.653299        ...

```

