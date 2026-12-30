## run
```
python 3.3.5_funcPLSDA.py 3.3.5_funcPLSDA.conf 3.3.5_funcPLSDA.R output
```

## PLS-DA

#### 输入文件：

```
输入文件为${database}_${level}_${abundance}.tsv；来源于1.5.4_FuncAbdByGenes/input
```

#### 输入的分组文件：

```
RawSampleID	NewSampleName	Treat1
KXY1	KXY1	KXY
KXY2	KXY2	KXY
KXY3	KXY3	KXY
KXY4	KXY4	KXY
KXY5	KXY5	KXY
KXY6	KXY6	KXY
KXY7	KXY7	KXY
KXY8	KXY8	KXY
KXY9	KXY9	KXY
```

**需要注意的是第一列和第三列，分别代表样本名和对应的组名，其他的列的暂无意义**

#### 配置文件：

```R
indir <- "input";
map_file <- "map.tsv";
outdir <- "output";


## database
### c("KEGG","eggNOG","CAZyme")
database <- "KEGG"


level <- "L1"
## abund_type
### c("RC","PPM","RPKM","TPM")
abund_type <- "RC";

# ellipse参数 (一组内大于3个点才能做出ellipse)
## The type of ellipse. 
## The default "t" assumes a multivariate t-distribution, 
## and "norm" assumes a multivariate normal distribution. 
## "euclid" draws a circle with the radius equal to level, 
## representing the euclidean distance from the center.
### c("t", "norm", "euclid")
## type <- "t";

## The confidence level at which to draw an ellipse
### ~(0, 1)
c_level <- 0.95;

## The number of segments to be used in drawing the ellipse
### ~(3, inf)
## segments = 101;
