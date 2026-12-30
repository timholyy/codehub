## PCoA

#### 输入距离矩阵文件：

```
2.4.1_bdiv/
├── bray_curtis_distance.txt
├── jaccard_distance.txt
├── unweighted_unifrac_distance.txt
└── weighted_unifrac_distance.txt
```

#### 输入的分组文件：

```
RawSampleID	NewSampleName	Treat1
11	11  A
13	13  A
19	19  A
20	20  B
21	21  B
59	59  B
```

**需要注意的是第一列和第四列，分别代表样本名和对应的组名，其他的列的暂无意义**

#### 配置文件：

```R
# 输入输出
inputdir <- "input/"
bray_curtis <- "2.4.1_bdiv/bray_curtis_distance.txt"
jaccard <- "2.4.1_bdiv/jaccard_distance.txt"
unweighted_unifrac <- "2.4.1_bdiv/unweighted_unifrac_distance.txt"
weighted_unifrac <- "2.4.1_bdiv/weighted_unifrac_distance.txt";
map_file <- "map.tsv";
outputdir <- "output/";
prefix <- "pcoa";

# distance method
method <- "weighted_unifrac"

# ellipse参数 (一组内大于3个点才能做出ellipse)
## The type of ellipse. 
## The default "t" assumes a multivariate t-distribution, 
## and "norm" assumes a multivariate normal distribution. 
## "euclid" draws a circle with the radius equal to level, 
## representing the euclidean distance from the center.
### c("t", "norm", "euclid")
type <- "t";

## The confidence level at which to draw an ellipse
### ~(0, 1)
level <- 0.95;

## The number of segments to be used in drawing the ellipse
### ~(3, inf)
segments = 101;

```

#### 输出文件：

```
output/
├── pcoa_centroids.xls
├── pcoa_data.xls
├── pcoa_ellipse.xls
└── pcoa_var.xls
```

##### pcoa_centroid.xls

```
1	A	0.0599241809642482	0.00573616481114902
2	B	-0.0599241809642482	-0.00573616481114903
```

**第一列表示组的序号，第二列为组名，第三列为中心点的横坐标，第四列为中心点的纵坐标**



##### pcoa_data.xls

```
11	0.0688989995137124	0.0992557744734681	A
13	0.0328615011466547	-0.0292029450783384	A
19	0.0780120422323774	-0.0528443349616826	A
20	-0.0999015789178258	0.00235276520952712	B
21	-0.0898716459669117	0.0132750040378461	B
59	0.010000681991993	-0.0328362636808203	B
```

**第一列表示样本名，第二列为对应样本名的横坐标，第三列为对应样本名的纵坐标，第四列为组名**



##### pcoa_ellipse.xls

```
1	A	0.223831015046762	-0.0617139068978648
2	A	0.223385187403845	-0.0547634799293801
3	A	0.222049429295633	-0.0476563939511897
4	A	0.219828908510754	-0.0404201448982694
5	A	0.216732215812749	-0.0330827284124393
6	A	0.212771331704083	-0.0256725315326638
7	A	0.2079615800759	-0.0182182228711127
8	A	0.202321568922874	-0.0107486416998699
9	A	0.195873118352487	-0.00329268637739232
10	A	0.188641176167273	0.00412079745362475
11	A	0.180653721346618	0.0114631284644358
12	A	0.171941655801522	0.018705900602734
13	A	0.16253868482111	0.0258210929901493
14	A	0.152481186673419	0.0327811783295831
...
97	B	0.212771331704083	-0.0932019704231223
98	B	0.216732215812749	-0.0874224839307807
99	B	0.219828908510754	-0.0813599870868247
100	B	0.222049429295633	-0.0750379345137994
101	B	0.223385187403845	-0.0684807850049425
102	B	0.223831015046762	-0.0617139068978648
```

**第一列表示点的序号，第二列为对应的组名，第三列为圆圈点的横坐标，第四列为圆圈点的纵坐标**



##### pcoa_var.xls

```
1	47.3
2	23.2
```

**第一列表示序号，第二列表示解析度**

