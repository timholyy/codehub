### PPI网络图

# 程序输入
```
Rscript PPI.r net.conf
```

# 参数

|参数中文名 | |参数英文名 | |默认值 | |取值范围 | |描述|
| ----------------  | ----------------  | ------------------------         | ------------------------------------------------------   |------------|
|输入文件1 | netfile | example/input/network.txt | 必须要的文件 | 两列：每行为一个关系对，用制表符分割
|输入文件2 | attfile | example/input/attributes.txt | 选择性上传，若无返回默认值“.” | 三列：第一列为netfile中的节点名称，第二例为节点上下调信息（up，down，nodiff，-），第三列为节点类型（miRNA,mRNA,lncRNA,circRNA）
|标注基因字体大小 | label_size | 10 |  | 根据节点度的不同，字大小不同，此参数为整体调大调小，但不影响相互节点标签之间的比例
|标签颜色 | label_color | black |  | 
|连线颜色 | edge_color | #F0E1E1FF |  | 
|作图类型 | type | DESeq | c("DESeq","all") | 如要设置此参数，输入文件2不可为默认值
|网络图布局 | layout | graphopt | c("graphopt","star","tree","circle","nicely","grid","sphere","randomly","dh","fr","gem","kk","lgl","mds","sugiyama") | 
|上调基因颜色 | Upcol | red |  | 
|下调基因颜色 | Downcol | green |  | 
|无差异基因颜色 | Nodiffcol | yellow |  | 
|mRNA形状 | mRNAshape | circle | c("circle", "square", "rectangle", "crectangle", "vrectangle", "pie", "raster", "sphere " ) | 
|miRNA形状 | miRNAshape | rectangle | c("circle", "square", "rectangle", "crectangle", "vrectangle", "pie", "raster", "sphere " ) | 
|LncRNA形状 | LncRNAshape | square | c("circle", "square", "rectangle", "crectangle", "vrectangle", "pie", "raster", "sphere " ) | 
|CirRNA形状 | CircRNAshape | crectangle | c("circle", "square", "rectangle", "crectangle", "vrectangle", "pie", "raster", "sphere " ) | 
|节点大小 | nodesize | 10 |  | 
|图例 | lengend | no | c("yes","no") | 在有attfile的情况下可以选择yes
|输出路径 | outdir | example/output/ |  | 结果输出路径
|节点标签 |nodes_label | yes| c("yes","no") | 

# 输出
network.pdf
network.png
