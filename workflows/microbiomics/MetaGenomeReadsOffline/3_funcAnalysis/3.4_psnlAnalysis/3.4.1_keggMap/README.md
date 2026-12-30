# keggMap

3.4.1_keggMap_analysis.R 

## 程序输入
```
Rscript 3.4.1_keggMap_analysis.R 3.4.1_keggMap_analysis.conf

```
## 参数
```
indir <- "input"
mapdir <- ""
map <- "map.tsv"
abundance <- "RC"
koID <- "ko00010"
kegg_path <- "/PERSONALBIO/Work/Mb/Mb07/Git_local/metadenovo_enrichment/pathview_files" #存放${koID}.xml and ${koID}.png的路径
group <- T # T, F
outdir <- "output"

```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入目录  | indir     | input           | 文件夹全路径 #KEGG_KO_${abundance}.tsv位置              |
| 分组路径  | mapdir    | ""              | 适应线下脚本的参数，默认为空字符串                      |
| 分组方案  | map       | map.tsv         | 文件全路径 #选择样品                                    |
| 丰度单位  | abundance | RC              | 丰度单位 # RC, RPKM, TPM                                |
| 信号通路  | koID      | ko00010         | 信号通路ID号，格式ko+5digits,依据input/KEGG_L3_RC.tsv中的第一列来选取    |
| 通路目录  | kegg_path | /PERSONALBIO/Work/Mb/Mb07/Git_local/metadenovo_enrichment/pathview_files | 存放信号通路图的路径 |
| 数据处理  | group     | T               | T, F #布尔值，是否分组                                  |
| 输出目录  | outdir    | output         | 全路径 #输出目录                                        |

## 输入
```
KEGG_KO_${abundance}.tsv #功能丰度表,文件来源：1.5.4_FuncAbdByGenes
KEGG_L3_RC.tsv #帮助选取koID，文件来源：1.5.4_FuncAbdByGenes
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
${koID}.pathview.png 或 ${koID}.pathview.multi.png

