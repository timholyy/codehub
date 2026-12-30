# network plot

## 程序输入
```
Rscript 2.5.2_visualizeNet.R 2.5.2_visualizeNet.conf
```
## 输入文件
```
输入文件来源于2.5.1_createNet/output/data.bin
```


## 参数
```
indir <- "indir"
input <- "data.txt"
outdir <- "output"
topn <- NULL
anno_col <- "module"
top_mod <- 10
level <- "phylum"
top_tax <- 10
node_col <- "NPG"
edge_col <- "BrBG"
m_title_text <- "Network Plot"
m_title_family <- "serif"
m_title_size <- 14
m_title_col <- "#000000"
l_title_text <- NULL
l_title_family <- "serif"
l_title_size <- 12
l_title_col <- "#000000"
l_label_family <- "serif"
l_label_size <- 12
l_label_col <- "#000000"
edge_col_alpha <- 1.0
edge_width_exp <- 1.0
```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入文件  |  input  |  data.txt  |  6.1输出文件 |
| 输出目录  |  outdir |  ./  | 文件夹全路径 |
| 丰度数目  |  topn  |  min(100, node_count)  |  [10, node_count] & integer # node_count < 10 无法作图|
| 注释方式  |  anno_col  |  "module"  |  "module", "taxon", "group" #模块注释，物种注释, 分组注释 |
| 模块节点数目  |  top_mod  |  10  |  [1, 20] & integer |
| 分类单元水平  |  level  |  "phylum"  |  "phylum", "class", "order", "family", "genus", "species" |
| 分类单元数目  |  top_tax  |  10  |  [1, 20] & integer |
| 图表颜色  |  node_col  |  "NPG"  | 'NPG', 'NEJM', 'JAMA', 'Lancet', 'AAAS', 'report', 'DEF' |
| 线条颜色  |  edge_col  |  "BrBG"  | 'BrBG', 'PiYG', 'RdBu', 'bl2rd', 'gnbu', 'matlablike', 'Gwr', 'Bwr' |
| 主标题内容  |  m_title_text  |  "Network Plot"  |  字符串 |
| 主标题字体  |  m_title_family  |  "serif"  |  "serif", "mono", "sans" |
| 主标题字号  |  m_title_size  |  14  |  [10, 16] & integer |
| 主标题颜色  |  m_title_col  |  "#000000"  |  十六进制颜色码 |
| 图例标题内容  |  l_title_text  |  NULL  |  字符串 # NULL 自动判断 |
| 图例标题字体  |  l_title_family  |  "serif"  |  "serif", "mono", "sans" |
| 图例标题字号  |  l_title_size  |  12  |  [10, 16] & integer |
| 图例标题颜色  |  l_title_col  |  "#000000"  |  十六进制颜色码 |
| 图例标签字体  |  l_label_family  |  "serif"  |  "serif", "mono", "sans" |
| 图例标签字号  |  l_label_size  |  12  |  [10, 16] & integer |
| 图例标签颜色  |  l_label_col  |  "#000000"  |  十六进制颜色码 |
| 线条透明度    |  edge_col_alpha  |  1.0  |  [0, 1] |
| 线条宽度      |  edge_width_exp  |  1.0  |  [0, 10] |
## 输出
network.png  
network.pdf  
network.gml  
