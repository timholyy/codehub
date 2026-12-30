# 火山图

****

# 程序输入
```
Rscript Volcano.R Volcano.conf
```
# 参数
```
infile <- "example/input/input.txt"
FontPath <- "example/input/myFonts"
up_color <- "red"
down_color <- "blue"
nodiff_color <- "grey"
dotsize <- 0.5
FC <- 2
sigLevel <- 0.05
ylimit <- "None"
genelist <- "Gene05059,Gene08744,Gene12949,Gene00671,Gene02306,Gene00167,Gene10217,Gene07494,Gene05951,Gene03331"
listfont <- "Arial"
listsize <- 2
listcolor <- "default"
title <- "None"
titlefont <- "Arial"
titlesize <- 16
titlecolor <- "black"
xtitle <- "log2FoldChange"
xtitlefont <- "Arial"
xtitlesize <- 15
xtitlecolor <- "black"
xtextfont <- "Arial"
xtextsize <- 13
xtextcolor <- "black"
ytitle <- "-log10(Pvalue)"
ytitlefont <- "Arial"
ytitlesize <- 15
ytitlecolor <- "black"
ytextfont <- "Arial"
ytextsize <- 13
ytextcolor <- "black"
legendtextfont <- "Arial"
legendtextsize <- 12
legendtextcolor <- "black"
width <- 7
height <- 6
outdir <- "example/output"

```

| 参数中文名	            | 参数英文名	            | 默认值                           | 描述                                                   |
| ----------------  | ----------------  | ------------------------         | ------------------------------------------------------   |
| 输入文件             | infile          | example/input/input.txt      | 三列: 第一列为基因ID, 第二列为log2FoldChange, 第三列为pvalue或adjustPvalue
| 字体路径             | FontPath        | example/input/myFonts        | Arial, Times New Roman, Calibri, verdana, 宋体, 仿宋, 楷体, 黑体, 这八种字体所在路径
| 上调基因颜色         | up_color        | red                          | RGB值
| 下调基因颜色         | down_color      | blue                         | RGB值
| 非差异表达基因颜色   | nodiff_color    | grey                         | RGB值
| 圆点大小             | dotsize         | 0.5                          | 取值范围[0.4,3.2]
| 差异倍数             | FC              | 2                            | 处理组/对照组的倍数
| 显著性水平           | sigLevel        | 0.05                         | 取值范围[0,1]
| Y轴限度              | ylimit          | None                         | None或整数值; 默认不填
| 标记基因列表         | genelist        | None                         | 需要在图中标注出的基因的ID, 标记多个ID需用逗号隔开, 如: gene1,gene2,gene3,gene4; 默认不标记
| 标记基因字体         | listfont        | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体] 
| 标记基因字体大小     | listsize        | 2                            | 取值范围[0.5,3]
| 标记基因字体颜色     | listcolor       | default                      | "default"或RGB值
| 主标题               | title           | None                         |
| 主标题字体           | titlefont       | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体]
| 主标题字体大小       | titlesize       | 16                           | 取值范围[5,20]
| 主标题字体颜色       | titlecolor      | black                        | RGB值
| X轴标题              | xtitle          | log2FoldChange               |
| X轴标题字体          | xtitlefont      | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体] 
| X轴标题字体大小      | xtitlesize      | 15                           | 取值范围[5,20]
| X轴标题字体颜色      | xtitlecolor     | black                        | RGB值
| X轴刻度标签字体      | xtextfont       | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体]
| X轴刻度标签字体大小  | xtextsize       | 13                           | 取值范围[5,20]
| X轴刻度标签字体颜色  | xtextcolor      | black                        | RGB值
| Y轴标题              | ytitle          | -log10(Pvalue)               |
| Y轴标题字体          | ytitlefont      | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体]
| Y轴标题字体大小      | ytitlesize      | 15                           | 取值范围[5,20]
| Y轴标题字体颜色      | ytitlecolor     | black                        | RGB值
| Y轴刻度标签字体      | ytextfont       | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体]
| Y轴刻度标签字体大小  | ytextsize       | 13                           | 取值范围[5,20]
| Y轴刻度标签字体颜色  | ytextcolor      | black                        | RGB值
| 图例字体             | legendtextfont  | Arial                        | 取值范围[Arial,Times New Roman,Calibri,verdana,宋体,仿宋,楷体,黑体]
| 图例字体大小         | legendtextsize  | 12                           | 取值范围[5,20]
| 图例字体颜色         | legendtextcolor | black                        | RGB值
| 图片宽度             | width           | 7                            | 取值范围[5,12]
| 图片高度             | height          | 6                            | 取值范围[5,12]
| 输出路径             | outdir          | example/output               | 结果输出路径




# 输出
Volcano.pdf

Volcano.png
