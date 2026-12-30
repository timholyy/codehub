# 10x单细胞ATAC-Seq分析报告

## 项目整体流程概况

### 项目信息

&[项目信息](./table/project.txt)

### 分析项目及基本要求

&[分析项目](./table/content.txt)

### 实验建库流程

#### 概述

从细胞悬液的制备到建库上机，需要严谨、可靠的样本检测、质控流程，在每一环节都对样本质量严格控制，才能确保测序数据的真实可信。

![实验建库流程图](./static/icon/liabary.png) 

#### 细胞质检

根据目标细胞核回收率，将细胞核重新悬浮在稀释的细胞核缓冲液中以获得相应的细胞核库存浓度。
具体的计算方式如下：
<center>

![细胞核计算示例](./static/icon/cell_cal.png) 

</center>

#### 测序文库制备

10xGenomics单细胞ATAC产品中，单细胞核悬液经Tn5酶处理，使得测序接头被插入到开放染色质区域。然后，含有Barcode序列的Gel beads、转座酶Tn5处理的细胞核以及酶的混合物，分别进入到Chip中，利用微流控原理在油相中形成GEMs（Gel Bead-InEmulsion，意为含有Gel bead、单细胞核和酶混合物的油包液滴）。收集GEMs 后，进行线性扩增，来⾃同⼀个细胞的DNA⽚段被标记上同⼀个barcode。随后，去除油滴并纯化产物，把液滴中含有Barcode 信息的产物混合，最后构建标准测序文库

<center>

![](./static/icon/library_pre1.png) 
![单细胞制备流程](./static/icon/library_pre2.png) 

</center>

### 分析流程

测序得到的原始数据我们称之为raw reads，之后我们会根据10x SingleCell ATAC独特的文库结构，对reads的Barcode，插入片段部分进行拆分，之后插入片段部分将比对到参考基因组，然后统计比对到各个区域的比例，并进行peak分析；基于peak的结果，进行细胞聚类分析，以及差异peak的筛选鉴定等。

<center>

![分析流程图](./static/icon/analysis1.png)

</center>

## 项目分析结果

### 测序概述

#### 文库基本情况

测序得到的reads根据序列组成可以分为：用于识别细胞的 Barcode 序列，用于去除Duplication的 UMI 序列，和样品插入片段序列。使用10x Genomics官方分析软件cellranger-atac对下机数据进行识别，获得原始数据的统计结果，详细结果见[Cellranger 网页报告](./table/web_summary.html)。

&[表1 下机数据基本统计结果](./table/table1.txt)

注:Sample：		样品名				

Number of Reads：	Reads总数	

Q30 Bases in Barcode：	Barcode中的Q30碱基占比

Q30 Bases in read 1:	Pair-end read 1中测序质量大于30的碱基比例

Q30 Bases in read 2：	Pair-end read 2中测序质量大于30的碱基比例

Q30 bases in sample index i1:	sample index i1序列中测序质量大于30的碱基比例

Sequencing Saturation：	测序饱和度

Valid Barcodes：有效Barcodes,代表识别到的细胞数	

**结果目录：02_Cellranger**

#### 细胞识别信息统计结果
基于Cell Ranger的结果报告，我们整理了每个样本的细胞检测的统计信息。
&[表2 细胞识别信息统计结果](./table/table2.txt)

注：Sample  ：样品名称

Estimated Number of Cells   ：每个样本检测到的细胞数

Mean raw read pairs per cell ：每个细胞检测到的reads数的平均数

Fraction of high-quality fragments in cells ：细胞中高质量片段的比例

Fraction of transposition events in peaks in cells   ：peak中transposition events的比例

Median high-quality fragments per cell    ：细胞中高质量片段的中位数



#### 有效细胞识别示意图
自Cell Ranger 3.0以后，对于细胞的判定,UMI不再是一个固定的阈值。基于Cell Ranger 生成的knee-plot可以直观的看出Cellranger对于是否为细胞判定标准。

<center>

![图1：KneePlot 有效细胞识别示意图](./pictures/cellranger/knee_plot.png)

</center>

注：<font color=red>此图为示意图，具体图片请参考Cellranger报告</font> 横坐标为barcode序列数，纵坐标为fragment 数目。黄线对应的barcode为有效细胞，蓝线为背景噪音。

### 比对分析

#### 比对定量统计

比对之前，先用 cutadapt 去除 3’端的 反向互补的 primer sequence，然后采用 BWA-MEM 默认参数进行比对。只保留 read1 和 read2 的 MAPQ 均大于 30，并且不是线粒体的片段（因为线粒体 DNA 本身就是裸露的，容易被 Tn5 转座酶识别），并标记出 duplication。
经过以上处理后的比对序列，片段两端即为酶切位点（cut sites），接下来对基因组上的 cut sites 进行计数，并以 401bp 的滑动窗口进行平滑处理， sites 数目大于设定的阈值（peak/non-peak 的 odds-ratio 为 1/5）的判定为peak ， 500bp 内的 peak 合并为一个 peak。计算每个 barcode 落在 peak 的 fragments 数目，当此数目大于设定的阈值（cells/non-cells 的 odds-ratio 为 100000）时即判定为 cell，否则判定为 none-cell，获得peak-cells 矩阵。


&[表3 比对信息统计](./table/table3.txt)

注：Sample:   样品名

Mapped Confidently to Genome:   正确比对到基因组的比例	

Unmapped read pairs:   未比对到基因间区的比例

Non-nuclear read pairs: 比对到细胞器DNA的比例

Fragments in nucleosome-free regions: 位于非核小体绑定区域的片段的比例

Fragments flanking a single nucleosome:位于一个核小体绑定区域的片段的比例

**结果目录：02_Cellranger**


### Signac 细胞分群
我们使用单细胞ATAC分析中常用的R包Signac进行后续的数据分析。
#### 数据处理
数据预处理会影响后面整体细胞分类的结果。不同情况的数据需要有不同的过滤方法，否则异常细胞会导致细胞分类的不准。细胞过滤的指标主要有：
1.	nucleosome signal：核小体绑定模式，核小体所在位置的DNA序列不能被转座酶结合，只能切割绑定区域两侧的序列，根据插入片段包含的核小体数目，其长度分布在正常情况下会呈现出大约200bp的周期性变化。Signac量化了单核小体和无核小体片段的比例作为NS（nucleosome singal），保留NS小于4的细胞。
2.	TSS enrichment score：转录起始位点富集分数，ENCODE项目定义的TSS中心区域和两侧区域的片段比例。低值表示ATAC-seq实验的质量较差。保留值大于2的细胞。
3.	Fragments in peaks：位于peak中的片段总数，用来衡量测序深度。较低的测序深度表示细胞质量较差，高深度可能为doublets或其他伪信号。保留大于1000，小于20000的细胞。
4.	Fraction of fragments in peaks：位于peak的片段占细胞总片段的比例。低值表示低质量细胞或技术偏差。保留值大于15%的细胞。
5.	Ratio reads in genomic blacklist regions：ENCODE项目提供的基因组blacklist regions，落在这些区域的片段通常与人工信号有关，较高比例代表技术偏差。保留值小于5%的细胞。


过滤的情况如下：

&[表4 细胞过滤统计](./table/table4.txt)

注：	
Sample：		样品名

Cell_num_raw：	原始的细胞数

Cell_num_filter：过滤后的细胞数

Percent：		过滤后剩余的比率

**结果目录：04_Cluster**

![图2 细胞过滤前后各个样本细胞基本信息的分布](./pictures/signac/cells_qc_filter.png)
注:
第一行：过滤前各个样本细胞基本信息的分布；第二行：过滤后各个样本细胞基本信息的分布。
每组图片的从左至右分别表示：1：在peaks上的reads所占比例；2 peaks上的片段数量；3：转录起始位点富集分数，ENCODE项目定义的TSS中心区域和两侧区域的片段比例；4：位于blacklist区域的片段比例；5：核小体信号

![图3 不同TSS富集分数的peak分布](./pictures/signac/peaks_enrich_score.png)
注：
左图为保留下来的peak的TSS富集分数分布图，右图为过滤掉的peak的TSS富集分数分布

![图4 不同nucleosome signal的片段长度分布特征](./pictures/signac/nucl_signal.png)


**结果目录：04_Cluster**

#### 多样品数据整合
对于多个样品一起分析的数据，每个样品是单独进行cellranger分析的，因此每个样品的peaks不太可能完全相同。因此需要在所有样品peaks上创建一组公共peaks，并在每个样品中对公共peaks进行量化。

#### 细胞聚类分群
Signac聚类分群流程包括如下步骤：
(1) 使⽤TF-IDF（term frequency-inverse document frequency）⽅法对数据进⾏标准化。
(2) 进⾏特征选择和SVD（singular value decomposition，类似于转录组PCA分析），得到低维矩阵。
(3) 进⾏graph-based聚类和tSNE/UMAP进行降维可视化。

各个细胞群cluster中细胞数量如下图，详细信息见表格：
![图5 cluster细胞数目统计](./pictures/signac/cluster_number.png)

基于UMAP对分群结果进行展示：

![图6 UMAP分群结果展示](./pictures/signac/umap.png)
注:每个点代表一个细胞。左图：不同颜色表示不同样本的细胞；右图：不同颜色表示不同亚群的细胞。

基于TSNE对分群结果进行展示：
![图7 TSNE分群结果展示](./pictures/signac/tsne.png)
注:每个点代表一个细胞。左图：不同颜色表示不同样本的细胞；右图：不同颜色表示不同亚群的细胞。

#### 特异性peak分析
针对每个cluster，基于logistic regression算法，分析cluster内的细胞和其他cluster中细胞的差异可及性（differential accessibility），挑选在cluster内上调的作为特异性peak，筛选的标准：
1．	peak在细胞群中的分布比例，min.pct> 0.05；
2．	peak倍数avg_log2FC >0.25；
3．	P值<0.01。

Marker基因分析结果见04_Cluster/，每个cluster单独的结果见04_Cluster/cluster_X。

![图8 特异性peak summary](./pictures/signac/marker_number.png)

每个细胞群体特异性peak结果见下表，所有的特异性peak总结见04_Cluster/cluster_special_peaks.xls：

&[表5 特异性peak表](./table/table5.txt)

注：GeneName：marker基因名
p_val：显著性值Pvalue 
avg_logFC：记录两组之间平均表达值倍数的自然对数，正值表示该特征在第一组中表达得更高
pct.1：在当前cluster中检测到基因的细胞的百分比
pct.2：在其他剩余cluster中检测到基因的细胞的百分比
p_val_adj：校正后的p值，越小越显著
Peak：peak名

![图9 亚群中top peak小提琴图](./pictures/signac/top4_peaks.png)

注：纵坐标表示peak峰值水平，横坐标表示不同的细胞群，图中的点表示细胞，小提琴图表示不同峰值水平的细胞在细胞群中的分布。

![图10 亚群中top peak UMAP映射图](./pictures/signac/top4_peaks_umap.png)

注:前4个peaks的映射图,每一个小图表示对应peak的各个细胞中的峰值情况，颜色越深表示在对应细胞中的峰值越高。

![图11 peak 临近区域的分布情况的可视化](./pictures/signac/top4_peaks_region.png)
注:前4个peaks的基因位置富集的基因及peaks峰值分布情况

#### 特异性peak相关基因分析
针对峰坐标进行功能分析比较困难。我们使用ClosestFeature()函数找到最接近这些峰的基因。
&[表6 特异性peak相关基因表格](./table/table6.txt)

注：
tx_id：peak相关的基因组特征名称

gene_name：相关基因名 

gene_id：相关基因ID

gene_biotype：相关基因的类型

type：peak所在的位置

closest_region：相关特征的坐标

query_region：peak的坐标

distance：两者的距离

#### Marker 基因GO富集分析
使用ClusterProfiler进行GO富集分析，分析时利用GO term 注释的marker基因对每个term 的基因列表和基因数目进行计算，然后通过超几何分布方法计算P-value（显著富集的标准为P-value < 0.05），找出与整个基因组背景相比，marker基因显著富集的GO term ，从而确定marker基因行使的主要生物学功能。

&[表7 GO富集分析](./table/table7.txt)

注：Catergory: 富集到的GO Term所处的分类

GO.ID: 富集到的GO Term的ID

Term: 富集到的GO Term

List: 富集到GO Term的Marker基因数目

Total: 基因组中注释到该GO Term的基因的数目

P-value: 富集显著性P值

FDR: 错误发现率，是对P值的进一步矫正

对marker基因的GO富集分析结果，按照分子功能MF、生物过程BP 和细胞组分CC 进行GO 分类，挑选每个GO 分类中挑选p-value最小即富集最显著的前10 个GO term条目进行展示，结果见下图：

![图 12 GO富集分析柱状图 ](./pictures/signac/top_gene_goenrich.png)

注：横坐标为Go level2等级的term，纵坐标为每个term富集的-log10(p-value)。

根据GO富集结果，通过Rich factor、FDR值和富集到此GO Term 上的基因个数来衡量富集的程度。其中，Rich factor 指该GO Term 中富集到的marker基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。FDR一般取值范围为0-1，越接近于零，表示富集越显著。挑选FDR值最小的即富集最显著的前20 个GO Term 条目进行展示，结果见下图：

![图13 GO富集分析气泡图](./pictures/signac/top_gene_goenrich_dot.png)

注：纵坐标为具体的GO term；横坐标为Rich factor，图中圆点的大小表示富集到该term的差异基因的个数，颜色表示该通路的Pvalue值。图中展示的是结果里最显著的20个GO term。

富集分析结果会分别给出GO三个Ontology（细胞组分、分子功能和生物过程）的有向无环图。图中，越接近根结点的 GO term越概括，往下分支的 GO term为注释到更细层级的term。程序默认把显著性最高前10个GO term设置为方形，其他的GO term为圆形。颜色越深，代表该GO term越显著，颜色由浅到深为无色-浅黄-深黄-红色，见下图：

<center>

![图14 Gene Ontology DAG富集图](./pictures/signac/top_gene_goenrich_net.png)

</center>

#### 特异性peak相关基因KEGG富集分析
我们统计各个KEGG Pathway不同层级上包含的marker基因数目，进而确定marker基因主要参与的代谢途径和信号通路。以整个基因组为背景，采用超几何分布计算marker基因显著富集的通路。

&[表8 KEGG富集分析部分](./table/table8.txt)

注：PathwayID	：通路ID

Pathway	：通路名称

List		：富集到该条通路下的差异基因总数

Total		：该条通路下的基因总数

P-value	：富集显著性P值

根据marker表达的基因的KEGG富集分析结果，挑选p-value最小即富集最显著的前30 个Pathway进行展示，结果见下图。

<center>

![图15 KEGG Pathway富集结果柱状图](./pictures/signac/top_gene_keggenrich.png)

</center>

注：横坐标为Pathway名称，纵坐标为每个Pathway富集的-log10（p-value）。

根据KEGG富集结果，通过Rich factor、Pvalue值和富集到此Pathway上的基因个数来衡量富集的程度。其中，Rich factor 指该Pathway中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。Pvalue一般取值范围为0-1，越接近于零，表示富集越显著。挑选Pvalue值最小的即富集最显著的前20 条KEGG Pathway进行展示，结果见下图。

![图16 KEGG 富集分析气泡图](./pictures/signac/top_gene_keggenrich_dot.png)

注：纵坐标为KEGG Pathway条目；横坐标为Rich factor，图中圆点的大小表示富集到该通路的差异基因的数目，颜色表示该通路的Pvalue值。图中展示的是结果里最显著的20个通路。

#### Marker基因Reactome富集分析
Reactome数据库汇集了常见模式物种各项反应及⽣物学通路，我们统计各个Reactome Pathway包含的marker基因数目，进而确定marker基因主要参与的代谢途径和信号通路。以整个基因组为背景，采用超几何分布计算marker基因显著富集的通路。

&[表9 Reactome富集分析](./table/table9.txt)

注：PathwayID	：通路ID

Pathway	：通路名称

List		：富集到该条通路下的差异基因总数

Total		：该条通路下的基因总数

P-value	：富集显著性P值

根据marker基因的Reactome富集分析结果，挑选Pvalue最小即富集最显著的20 个Pathway进行展示，结果见下图。

![图17 Reactome Pathway富集结果柱状图](./pictures/signac/top_gene_reactome.png)
注：横坐标为Reactome Pathway名称，横坐标为每个Pathway富集的-log10（adjust pvalue）。

#### 特异性peak的motif富集分析
针对不同cluster特有的⾼开放peak区域， Signac通过超⼏何检验鉴定这些区域富集的DNA motif，以探索细胞类型特异的调控保守。
&[表10 motif富集分析部分 ](./table/table10.txt)
注：motif	：				motif在JASPAR中的ID

observed	：       		特异性peak中包含该motif的peak数
background：			所有peak中包含该motif的peak数 

percent.observed：		特异性peak中包含该motif的peak占比

percent.background : 	所有peak中包含该motif的peak占比

fold.enrichment:		富集倍数

pvalue	：				富集显著性P

motif.name：			motif名称

针对不同cluster特有peak区域富集到的motif，挑选富集最显著的进⾏图形展⽰：
![图18 motif的序列特征图](./pictures/signac/peaks_motif.png)


### 样本间比较分析
#### 细胞群内差异分析
对同一个cluster内属于不同样品的细胞进行两两比较差异分析。以|avg_log2FC|>0.26, 同时pct.1或pct.2>0.25为筛选条件，结果如下表，详细结果见05_DiffAnalysis_perCluster/sample1_vs_sample2/clusterX：

&[表11 DE peaks summary](./table/table11.txt)

注：Gene：	marker基因名

p_val：		显著性值Pvalue

avg_logFC：	两组之间平均表达值倍数的自然对数，正值表示上调，负值表示下调

pct.1：		在Case组中检测到基因的细胞的百分比

pct.2：		在Control中检测到基因的细胞的百分比

p_val_adj：		校正后的p值，越小越显著

![图19  top3 差异peaks在细胞群内的表达量分布对比图](./pictures/signac/diff_peaks_vilion.png)

注：每一个小图表示对应peaks的各个细胞群中的表达分布情况，越宽的位置表示相应表达值的细胞越多

![图20 top3 差异基因在UMAP图中的分布](./pictures/signac/diff_peaks_umap.png)
注:差异基因在每个样品中的分布情况，颜色越深表示在对应细胞中表达越高

#### 特异性peak相关基因分析
针对峰坐标进行功能分析比较困难。我们使用ClosestFeature()函数找到最接近这些峰的基因。
&[表12 特异性peak相关基因表格](./table/table12.txt)
注：tx_id：peak相关的基因组特征名称

gene_name：相关基因名 

gene_id：相关基因ID

gene_biotype：相关基因的类型

type：peak所在的位置

closest_region：相关特征的坐标

query_region：peak的坐标

distance：两者的距离

#### 差异基因GO富集分析
使用clusterProfiler进行GO富集分析，分析时利用GO term 注释的差异基因对每个term 的基因列表和基因数目进行计算，然后通过超几何分布方法计算P-value（显著富集的标准为P-value < 0.05），找出与整个基因组背景相比，差异基因显著富集的GO term ，从而确定差异基因行使的主要生物学功能。
&[表13 GO富集分析](./table/table13.txt)

注：Catergory:		 富集到的GO Term所处的分类
GO.ID: 		 富集到的GO Term的ID
Term: 		 富集到的GO Term
DEG: 		 富集到GO Term的差异基因数目
Total: 		 基因组中注释到该GO Term的基因的数目
P-value:		 富集显著性P值
FDR:			 错误发现率，是对P值的进一步矫正

对差异表达的基因的GO富集分析结果，按照分子功能MF、生物过程BP 和细胞组分CC 进行GO 分类，挑选每个GO 分类中挑选p-value最小即富集最显著的前10 个GO term条目进行展示，结果见下图。
![图 21 GO富集分析柱状图](./pictures/signac/diff_gene_gobarplot.png)

注：横坐标为Go level2等级的term，纵坐标为每个term富集的-log10(p-value)。

根据GO富集结果，通过Rich factor、Pvalue值和富集到此GO Term 上的基因个数来衡量富集的程度。其中，Rich factor 指该GO Term 中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。Pvalue一般取值范围为0-1，越接近于零，表示富集越显著。挑选Pvalue值最小的即富集最显著的前20 个GO Term 条目进行展示，结果见下图。

![图22 GO富集分析气泡图](./pictures/signac/diff_gene_godotplot.png)

注：纵坐标为具体的GO term；横坐标为Rich factor，图中圆点的大小表示富集到该term的差异基因的个数，颜色表示该通路的Pvalue值。图中展示的是结果里最显著的20个GO term。

富集分析结果会分别给出GO三个Ontology（细胞组分、分子功能和生物过程）的有向无环图。图中，越接近根结点的 GO term越概括，往下分支的 GO term为注释到更细层级的term。程序默认把显著性最高前10个GO term设置为方形，其他的GO term为圆形。颜色越深，代表该GO term越显著，颜色由浅到深为无色-浅黄-深黄-红色，见下图。

<center>

![图23 Gene Ontology DAG富集图](./pictures/signac/diff_gene_gonet.png)

</center>

注：每个节点代表一个 GO 术语，分支代表包含关系，从上至下所定义的功能范围越来越小，方框代表富集程度 top10 的 GO 术语，颜色越深代表富集程度越高。

#### 差异基因KEGG富集分析
我们统计各个KEGG Pathway不同层级上包含的差异表达基因数目，进而确定差异表达基因主要参与的代谢途径和信号通路。以整个基因组为背景，采用超几何分布计算差基因显著富集的通路。
&[表14 KEGG富集分析](./table/table14.txt)

注：PathwayID		：通路ID

Pathway		：通路名称

Level1		：Pathway对应的一级大类

Level2		：Pathway对应的二级大类

DEG			：富集到该条通路下的差异基因总数

Total			：该条通路下的基因总数

P-value		：富集显著性P值

根据差异表达的基因的KEGG富集分析结果，挑选Pvalue最小即富集最显著的前30 个Pathway进行展示，结果见下图。
![图24 KEGG Pathway富集结果柱状图](./pictures/signac/diff_gene_keggbarplot.png)

注：横坐标为Pathway名称，纵坐标为每个Pathway富集的-log10（p-value）

根据KEGG富集结果，通过Rich factor、Pvalue值和富集到此Pathway上的基因个数来衡量富集的程度。其中，Rich factor 指该Pathway中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。Pvalue一般取值范围为0-1，越接近于零，表示富集越显著。挑选Pvalue值最小的即富集最显著的前20 条KEGG Pathway进行展示，结果见下图。

![图25 KEGG 富集分析气泡图](./pictures/signac/diff_gene_keggdotplot.png)

注：纵坐标为KEGG Pathway条目；横坐标为Rich factor，图中圆点的大小表示富集到该通路的差异基因的数目，颜色表示该通路的Pvalue值。图中展示的是结果里最显著的20个通路。

#### 差异基因Reactome富集分析
Reactome数据库汇集了常见模式物种的各项反应及⽣物学通路，我们统计各个Reactome Pathway包含的差异基因数目，进而确定差异基因主要参与的代谢途径和信号通路。以整个基因组为背景，采用超几何分布计算差异基因显著富集的通路。
&[表15 Reactome富集分析](./table/table15.txt)

注：PathwayID	：通路ID

Pathway	：通路名称

List		：富集到该条通路下的差异基因总数

Total		：该条通路下的基因总数

P-value	：富集显著性P值

根据差异基因的Reactome富集分析结果，挑选Pvalue最小即富集最显著的20 个Pathway进行展示，结果见下图。

![图26 Reactome Pathway富集结果柱状图](./pictures/signac/diff_gene_reactome.png)

注：横坐标为Reactome Pathway名称，横坐标为每个Pathway富集的-log10（pvalue）。

#### 特异性peak的motif富集分析
针对不同cluster特有的⾼开放peak区域， Signac通过超⼏何检验鉴定这些区域富集的DNA motif，以探索细胞类型特异的调控保守
&[表16 motif富集分析部分](./table/table16.txt)

注：motif	：				motif在JASPAR中的ID

observed	：       		特异性peak中包含该motif的peak数
background：			所有peak中包含该motif的peak数 

percent.observed：		特异性peak中包含该motif的peak占比

percent.background : 	所有peak中包含该motif的peak占比

fold.enrichment:		富集倍数

pvalue	：				富集显著性P

motif.name：			motif名称

针对不同cluster特有peak区域富集到的motif，挑选富集最显著的进⾏图形展⽰：

![图27 motif的序列特征图](./pictures/signac/diff_peaks_motif.png)


## 软件及参考文献信息
### 软件信息
&[软件列表](./static/icon/software.txt)
### 参考文献
[1]CellRanger：[http://support.10xgenomics.com/single-cell/software/overview/welcome](http://support.10xgenomics.com/single-cell/software/overview/welcome).
Dobin A, Davis C A, Schlesinger F, et al. STAR: ultrafast universal RNA-seq aligner[J]. Bioinformatics, 2013, 29(1): 15-21.
[2]Seurat：Butler A , Hoffman P , Smibert P , et al. Integrating single-cell transcriptomic data across different conditions, technologies, and species[J]. Nature Biotechnology, 2018.
[3]bimod：Mcdavid A , Finak G , Chattopadyay P K , et al. Data Exploration, Quality Control and Testing in Single-Cell qPCR-Based Gene Expression Experiments[J]. Bioinformatics, 2013, 29(4):461-467.
[4]t-SNE：Maaten L V D, Hinton G. Visualizing Data using t-SNE[J]. Journal of Machine Learning Research, 2008, 9(2605):2579-2605.
Kanehisa, M., M. Araki, et al. (2008). KEGG for linking genomes to life and the environment. Nucleic acids research.(KEGG)
[5]Zheng G X, Terry J M, Belgrader P, et al. Massively parallel digital transcriptional profiling of single cells[J]. Nature Communications, 2017, 8:14049.
[6]Cannoodt R, Saelens W, Saeys Y. Computational methods for trajectory inference from single‐cell transcriptomics[J]. European Journal of Immunology, 2016, 46(11):2496-2506.
[7]Stuart T , Srivastava A , Madad S , et al. Single-cell chromatin state analysis with Signac[J]. Nature Methods, 2021, 18(11):1-9.