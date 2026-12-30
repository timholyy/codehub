# 物种贡献图

4.2.1_taxContribution_analysis.R

## 程序输入
```
Rscript 4.2.1_taxContribution_analysis.R 4.2.1_taxContribution_analysis.conf
```
## 参数
```
indir <- "input"
mapdir <- ""
map <- "map.tsv"
fst <- "/PERSONALBIO/Work/Mb/Mb07/work/Metadenovo_test/mgcloud/pubs/geneMetaTable.fst"
KO2PWY_path <- "/PERSONALBIO/Work/Rd/Rd03/Git_local/KEGG_Pathway_Modules/output/KEGG_pathways_to_KO.tsv"
database <- "KEGG"
level2 <- "L3"
pathway <- "ko00010"
level <- "species"
normal <- F #T, F
topN <- 20
outdir <- "output"
abundance <- "TPM"

```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入目录  | indir     | input           | 文件夹全路径 # 输入文件                                 |
| 分组路径  | mapdir    | ""              | 适应线下脚本的参数，默认为空字符串                      |
| 分组方案  | map       | map.tsv         | 文件全路径 #选择样品                                    |
| 信息表    | fst       | geneMetaTable.fst全路径| geneMetaTable.fst全路径                                 | 
| KO通路映射表| KO2PWY_path | KEGG_pathways_to_KO.tsv全路径| KEGG_pathways_to_KO.tsv全路径          |
| 数据库    | database  | KEGG            | 数据库名称，参考1.5.4章节中的数据库名称                 |
| 功能水平  | level2    | L3              | 参考1.5.4章节中的数据库名称                             |
| 信号通路  | pathway   | ko00010         | 信号通路名称                                            |
| 物种水平  | level     | species         | 生物学分类水平                                          |
| 归一化    | normal    | T               | T, F #归一化, 不归一化                                  |
| 丰度取值  | topN      | 20              | [1,50] #整数                                            |
| 输出目录  | outdir    | output          | 全路径 #输出目录                                        |
| 丰度单位  | abundance | TPM             | c("RC","RPKM","TPM"，“PPM”)                             |
## 输入
```
${fst} #丰度和通路信息表文件
${KO2PWY_path} #koID与KOID映射文件，仅当database为KOs时会用到
KEGG_L3_RC.tsv #但选择的数据库和level2分别为KEGG和L3时会用到,参考1.5.4章节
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
data.tsv
```
species A01     A02     A03     A04     B01     B02     B03     B04     C01     C02     C03     C04
s_FACHB-1406 sp014698145        0       0       0       0       20      37      41      75      6       0       2
s_Microbacterium arborescens    1       0       0       0       16      23      15      9       54      32      30
s_Desertifilum sp001746915      0       0       0       0       13      14      11      26      47      64      7
s_SCRL01 sp004298065    0       0       0       0       9       8       19      20      21      5       2       115
s_Spirulina A subsalsa  0       0       0       0       18      23      9       30      8       4       5       128
s_UBA2653 sp003489505   0       0       0       0       15      21      67      82      13      12      19      2
s_Uliginosibacterium sp016718265        0       0       0       0       32      63      47      73      1       10
s_Unclassified_g_Alteromonas    0       0       0       0       21      37      41      45      14      6       14
s_Nitrosomonas sp000219585      0       0       0       0       12      10      60      56      43      76      11
s_Synechococcus C sp000230675   0       0       0       0       36      96      32      25      120     75      102
s_Gloeomargarita lithophora     0       0       0       0       51      138     55      70      71      47      86
s_Nitrotoga fabula      0       0       0       0       34      29      95      99      60      54      33      141
s_Palsa-189 sp003140295 0       0       0       0       40      80      125     259     60      41      15      4
s_Ketobacter sp002708905        0       0       0       0       49      75      58      81      26      127     87
s_Nitrosopumilus sp905616385    0       0       0       0       162     139     107     199     42      268     92
s_Unclassified_c_Bacteroidia    0       0       0       0       88      119     253     428     254     107     20
s_Unclassified_g_Pseudoalteromonas      0       0       0       0       78      180     99      178     321     85
s_Unclassified_d_Bacteria       0       210     0       65      551     505     361     332     386     217     577
s_PSRF01 sp013817595    0       0       0       0       326     344     753     896     395     527     272     349
Unclassified    179     138     1226    121     887     1358    1039    1601    1589    1395    855     1532

```

