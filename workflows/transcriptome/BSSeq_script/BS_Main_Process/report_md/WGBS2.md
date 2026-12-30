# 全基因组甲基化报告

## 项目概况

### 项目概况
&[项目概括](./table/project.txt)

### 实验分析流程

#### 实验流程
**1. 片段化DNA**

利用高压氮气将起始量为5ug的gDNA打断，制备合适长度的DNA插入片段。

**2. DNA末端修复(2~7steps：TruSeq Nano DNA LT Sample Prep Kit,Illumina)**

通过3'--5'核酸外切酶及聚合酶的共同作用，修复带有突出末端的DNA片段。

**3. 3' 端引入"A"碱基**

在修复平整的DNA片段3'端引入单碱基"A"，接头的3'末端含有单碱基"T"，从而保证DNA片断和接头能够通过"A""T"互补配对连接，并防止接头连接DNA片段的过程中，DNA插入片断彼此相连。

**4. 连接接头**

在连接酶的作用下，孵育含有标签的甲基化接头与DNA片段，使其相连。

**5. 纯化连接产物**

凝胶纯化连接产物，去除游离的及发生自连的接头序列，同时选择大小合适的DNA片段进行纯化，用于后续的簇生成反应。

**6. Bisulfite处理**

用Bisulfite处理纯化后的DNA片段，将基因组中未发生甲基化的C碱基转换成U碱基。

**7.富集DNA片段**

利用PCR选择性地富集两端连有接头的DNA片段，同时扩增DNA文库。PCR应尽量使用较少的循环数，避免PCR扩增中文库出现错误。

**8.验证文库**

8.1）定量文库

利用Picogreen和荧光分光光度计方法定量文库。(Quantifluor-ST fluorometer,Promega, E6090; Quant-iT PicoGreen dsDNA Assay Kit, Invitrogen, P7589)

8.2）文库质量检测

使用Agilent 2100对PCR富集片段进行质量控制，验证DNA文库的片段大小及分布。(Agilen 2100 Bioanalyzer, Agilent, 2100; Agilent High Sensitivity DNA Kit,Agilent, 5067-4626)

**9.均一化并混合文库**

多样品DNA文库（multiplexed DNA libraries）均一化至10nM后等体积混合。如果不是多样品DNA，则只需将每样品稀释至10nM后，无需进一步混合。

**10．上机测序**

将混合好的文库（10nM）逐步稀释定量到合适浓度后进行上机测序。

#### 分析流程
![数据分析流程](.//picture/image3.png)


## 基本分析

### 测序数据

#### 测序策略

本项目采用全基因组鸟枪法（Whole Genome Shotgun，WGS）策略，构建文库，利用重亚硫酸盐将基因组 DNA 中所有未经过甲基化修饰的胞嘧啶（C）转变为尿嘧啶（U），采用 PCR 富集扩增得到最终的DNA 文库。利用第二代测序技术（Next-Generation Sequencing，NGS），基于Illumina测序平台，对 DNA 文库进行双末端（Paired-end，PE）测序。每一个文库及测序的基本情况见**表1**。 文库进行双末端（Paired-end，PE）测序。每一个文库及测序的基本情况见**表1**。

&[表1 样本文库信息](./table/library_info.txt)

Sample： 样品名称；
Lib. Name： 文库名；
Lib. Insert Size： 文库插入片段长度；
Sequencing platform： 测序平台；
Sequencing Mode： 测序模式。

#### 数据过滤、整理及质量评估

样品经过 DNA 抽提、纯化、建库和测序，得到原始图像数据文件，经碱基识别（Base Calling）获得下机数据。下机数据以双端（Paired-end） FASTQ 格式保存。FASTQ 格式是一种文本格式，常用于存储生物学序列及其对应的质量分值。FASTQ 格式文件可以采用文本工具（如写字板、UltraEdit等工具）打开，其中第一行为序列名称（以 @ 开头）；第二行为原始序列；第三行为"+"号；不代表任何意义；第四行为第二行序列所对应的碱基质量信息。在FASTQ格式中，每个Read由四行信息表示：

第一行为序列名称，以 @ 开头，其后是序列描述；
第二行为原始序列；
第三行为 "+" 号，不代表任何意义；
第四行为第二行序列所对应的碱基质量信息。


     @M00200:111:000000000-A6VNV:1:1101:15594:1337 1:N:0:6
     ACGCGGGTATCTAATCCTGTTTGCTCCCCACGCTTTCGCGCCTCAGTGTCAGTTAC
     +
     ABABADBBDFFFGGGFGGGFGGHGBGHGGHGGGGGGHGGGGGGGHHGGFBGEGGEG

                      **FASTQ 格式示例**

碱基质测序得到的原始数据（Raw data）需要通过质量值评估测序质量。质量值，简称 Q 值，是碱基读取错误率 *p* 的取整映射结果。Q 值与*p*值的对应关系的计算方式为标准 Sanger 变体计算方式。Q值被称为Phred quality score，它与*p*值之间的对应关系用以下公式计算得到：

![公式1 Phred quality score计算公式](.//picture/image4.png)


测序错误率与 Q 值的简明对应方式如**表2**：

&[表2 错误率与Q值对应关系](./table/err_Q.txt)


不同测序平台得到的 FASTQ 文件中碱基的质量编码采用不同的方案，Q 值与碱基质量信息中的对应关系为：Q 值加上一个偏移数值，得到的结果按照 ASCII 码表转换成对应的字符，参考信息如下所示（http://en.wikipedia.org/wiki/FASTQ_format）。

![](.//picture/image5.png)

以本次分析结果为例，FASTQ文件采用 Illumina 1.8+ 版本编码，将所有字符的 ASCII 值减去偏移值 33，即可得到碱基的 Q 值。如字符 I 在ASCII码表中对应的值为73，减去33 后得到 40，则该字符对应位置的碱基的 Q 值为 40，换算为测序错误率为0.01%。

ASCII码表中，字符与值的对应关系如下：

&[](./table/ASCII.txt)

#### 数据整理

分别对每个样品的下机数据（Raw data）进行统计，包括样品名、Reads（每读取一条序列称为一个Reads）、碱基总数、Q30、所占百分比、以及Q20(%)和Q30(%)值。


&[表3 测序数据统计](./table/raw_data.txt)

Sample： 样品名；
Reads Num.： Reads总数；
Total Bases (bp)： 碱基总数；
GC (%)： GC含量；
Q20 (%)： 碱基识别准确率在99%以上的碱基所占百分比；
Q30 (%)： 碱基识别准确率在99.9%以上的碱基所占百分比。

**结果目录：01_RawData**

#### 碱基质量分布

下机后的数据需要通过质量控制检测下机数据的质量，采用的软件为 FastQC ([[http://www.bioinformatics.babraham.ac.uk/projects/fastqc]](http://www.bioinformatics.babraham.ac.uk/projects/fastqc))。该软件为常用的Reads质量检测工具。数据质量将从测序数据单碱基质量、Base content分布、GC content 分布、Sequence base quality四个指标来评定。

具体结果分别见**图2**，**图3**，**图4**，**图5**。

测序数据单碱基质量分布图用于评价单个位置碱基的质量。

![图2 测序数据单碱基质量分布图](.//picture/per_base_quality.png)

横坐标是 Reads 中碱基位置（5'->3'），纵坐标是该位点碱基 Q 值统计。红线代表中位数，蓝线代表平均数，黄色区域代表 25%-75% 区间（按照四分位数划分），触须表示 10%-90% 区间。一般而言，Reads 的 5'端和 3'端的碱基质量较低，中间部分的碱基质量较高。大部分序列的碱基质量在20以上，代表测序质量较好。

四分位数是指把所有数值由小到大排列并分成四等份，处于三个分割点位置的数值就是四分位数。前面所提到的黄色区域代表 25%-75% 区间是指第一个分割点到第三个分割点之间的数据。

四分位数示例：

![四分位数示例](.//picture/image7.png)

#### Base content分布

Base content分布主要用于检测测序数据是否存在 AT、GC 分离现象。因为建库时会将非甲基化的C转换成U，所以甲基化项目的Base content出现AT、GC分离是正常的，。Base content分布结果见**图3**。结果显示，建库和测序表现出较好的均一度，可以进行后续信息分析。

![图3 Base content分布图](.//picture/per_base_sequence_content.png)


横坐标是Reads中碱基位置(5'->3')，纵坐标是该位点某碱基所占的比例统计。

#### GC content分布

GC content 分布主要用来检测测序数据的 GC 分布是否正常。曲线形状的偏差往往提示存在不均一的序列组分，这通常是由于文库的内源和外源污染，通过不同的峰值，大致能够判断污染性质和来源。GC content 分布结果见**图4**。

![图4 GC content分布图](.//picture/per_sequence_gc_content.png)

横坐标是 GC 比，纵坐标为对应 reads 数。红色表示的是实际分布曲线，蓝色的是理论分布曲线（峰值与物种特性有关）。

####  Sequence base quality

Sequence base quality 主要用来检测测序数据的平均质量分布情况。峰尖代表测序质量，峰宽表示测序整体质量分布，较大峰宽或者前拖尾峰表示测序数据的部分数据质量偏低，峰尖对应值较低表明整体测序结果较差。Sequence base quality 结果见**图5**。

![图5 Sequence base quality分布图](.//picture/per_sequence_quality.png)

碱基质量分布图，横坐标表示 Reads 的平均质量，纵坐标为对应平均质量值的 Reads 数目。从本图得知，大部分碱基序列Q值分布在35-39之间，代表碱基质量较好。

#### 高质量数据获取

测序下机数据包含一些带接头、低质量的 Reads，这些序列会对后续的信息分析造成很大的干扰，为了保证后续信息分析质量，需要对下机数据进行进一步过滤，即将原始下机数据（Raw data）过滤生成高质量序列（Clean data）。数据过滤使用的软件为Trimmomatic，过滤的标准主要包括：
1）去除 3' 端接头; 

2）从reads的5’端开始，以5bp的滑动窗口，截去窗口平均质量分数低于 Q20 的序列；

3）去除前两步过滤后长度小于100bp的reads。

&[表4 数据过滤统计](./table/clean_data.txt)

Sample： 样品名；
HQ Reads： 高质量 Reads 数量；
HQ Data (bp)： 高质量 Reads 碱基数；
HQ Reads%： 高质量 Reads 占下机 Reads 的百分比；
HQ Data %： 高质量序列碱基占下机碱基的百分比。

####  Bisulfite转化效率

甲基化文库在构建时，会用Bisulphite将未发生甲基化的C转变成U，Bisulphite转换效率的好坏也会直接影响甲基化水平检测的准确性。通常认为Lambda噬菌体的DNA是不发生甲基化的，所以我们在文库构建时，加入Lambda噬菌体。分析时，与Lambda基因组进行比对，来评估Bisulphite转换效率。


&[表5 Bisulfite转换效率](./table/bs_conversion_rate.xls)

Sample： 样品名；
BS conversion rate(%)： Bisulfite将C转换成T的比率。

### 基因组注释数据库整理

基因组注释信息整理：列出每个基因的编号、在染色体上的特性（染色体编号、起始位点、终止位点、长度、转录方向）、基因的名称、基因分类、基因注释等，本表中基因组注释是否完善，依赖于对应物种数据库中注释信息的详细程度，大部分非模式生物注释条目会有或缺，见Gene_Annotation.xlsx。

通过基因组注释，可以获取每一个基因的位置注释、分类注释、描述性注释的信息。

### 比对到基因组(Mapping)

Bismark通过Bowtie2将Reads比对到基因组，并识别碱基颠换事件，最后分类、统计，原理如下图所示：

![比对原理](.//picture/image11.png)

样本比对到基因组上的情况：

&[表6 基因组 Map 统计](./table/bismark.stat.xls)

该表中，按照比对上的成对reads来统计，比对上的非成对序列将会被忽略。在表格中，unique best hit alignment是指比对到基因组上的最佳匹配位点的序列数目；duplication rate是指重复reads（通常是PCR引入的）占total reads的比例。

为了完全检测一个基因组的甲基化情况，推荐覆盖度至少在30x以上。我们对基因组的覆盖度分别进行统计，结果如下所示：

&[表7 基因组覆盖度](./table/coverage.statistic.txt)


在该表中，基因组覆盖碱基数是指，本次测序中，基因组有多少碱基被测序Reads所覆盖，平均测序深度指总测序量除于覆盖区域得到的覆盖倍数。

![图6 碱基覆盖深度分布](.//picture/Sequencing_Depth_distribution.png)

碱基覆盖深度分布图，横轴为测序深度，纵轴为在该测序深度下的碱基数量。

![图7 累计覆盖深度分布](.//picture/Sequencing_Depth_Cumulative.png)

累计覆盖深度分布，横轴为测序深度，纵轴为达到该测序深度的累计碱基百分比。

### 甲基化事件检测及测序深度及覆盖度统计

得到比对结果之后，采用Bismark（Krueger, 2011）进行甲基化位点检测。首先将由于PCR引起的重复的Reads去掉，去掉双端序列中重复的部分；然后，根据参考基因组上C位点比对上的碱基类型来检测甲基化位点。若比对上的碱基是C，则发生了甲基化；反之，比对上的碱基是T，则没有发生甲基化。Bismark甲基化检测的基本思路如下所示：

![](.//picture/image14.png)

统计基因组上各contex甲基化程度，绘制测序覆盖深度分布图如下(各数据结果见：02_Mapping\Coverage\Cytosine\Methylated_Cytosine_Coverage.pdf)。

![图8 甲基化总覆盖深度分布图](.//picture/Methylated_Cytosine_Coverage.png)

甲基化总覆盖深度分布图，横轴为测序深度，纵轴为在该测序深度下的C碱基数量。

## 甲基化水平分析

### 甲基化统计

#### CG甲基化统计

通过统计bismark结果，获得所有比对到基因组上的Reads中甲基化context(CpG, CHH, CHG)信息：


&[表8 context统计](./table/meth_stat.txt)

Sample： 样品名称；
Total Cytosine： C碱基总数；
Type： C碱基类型，分为甲基化和未甲基化两种，percentage表示甲基化所占比例。
CpG，CHG，CHH，Unknown context：根据C后两位碱基不同，所定的context：CpG表示C后为G；CHG表示CG之间有一个非G碱基；CHH表示C后两位都为非G碱基；Unknown context表示上述三种之外的情况，通常是由于基因组中N导致的。
对每一个context的覆盖深度和累计覆盖深度进行作图(各数据结果见：02_Map/Cytosine/*.Cytosine.pdf和*.CumulativeCytosine.pdf)。

![图9 Cytosine覆盖深度分布](.//picture/Cytosine_Coverage.png)

**Cytosine**覆盖深度分布图，横轴为测序深度，纵轴为在该测序深度下的碱基数量。

![图10 C context累计覆盖深度分布](.//picture/Cytosine_cumulate_Coverage.png)

C context累计覆盖深度分布图，横轴为测序深度，纵轴为在该测序深度下的累计碱基数量。

#### C位点甲基化水平计算

对于鉴定出的甲基化位点，计算各位点mC的个数及非mC的个数及其甲基化程度，结果如下表所示（结果见03_Methylation\Meth_extractor\*CX_report.txt）:

&[表9测序数据统计（示例）](./table/CX_report.txt)

Chromosome： 染色体编号；
Position： 该位点在基因组上的位置；
Strand： 该位点在基因组上的链信息；
Count methylated： 甲基化的C的个数；
Count unmethylated： 非甲基化的C的个数；
C-context： C位点类型；
trinucleotide context： C-content具体序列信息。

#### Reads测序位点偏向性统计

统计每种甲基化胞嘧啶context分类下的胞嘧啶位点在Reads相对位置中出现的频率。按照Reads从5'端到3'端绘制频率分布图(M-bias plot，原图在03_Methylation\Sample_Plot目录下)。

![图11 Read 1碱基覆盖分布图](.//picture/bismark_bt2_pe.deduplicated.M-bias_R1.png)

Read 1碱基覆盖分布图，横轴为Read碱基位点，纵轴为在该位点下的甲基化程度。不同的颜色代表不同的context（理论上随机打断没有偏好的情况下，Reads各个位置的甲基化C应该是呈均匀分布的一条直线）。

![Read 2碱基覆盖分布图](.//picture/bismark_bt2_pe.deduplicated.M-bias_R2.png)

Read 2碱基覆盖分布图，横轴为Read碱基位点，纵轴为在该位点下的甲基化程度。不同的颜色代表不同的context（理论上随机打断没有偏好的情况下，Reads各个位置的甲基化C应该是呈均匀分布的一条直线）。

#### 染色体水平甲基化密度分布图

每条染色体上被Reads覆盖的C位点中，发生甲基化的位点的比例如图13所示，甲基化位点中平均甲基化水平如图14所示(各数据结果见：03_Methylation\Sample_Plot)：

![图13甲基化 C 位点比例染色体分布](.//picture/CX_proportion_per_chrom.png)

横坐标为染色体，纵坐标表示该染色体上发生甲基化的C所占比例，不同的颜色表示不同的context。

![图14甲基化C位点平均甲基化水平染色体分布](.//picture/CX_methlevel_per_chrom.png)

横坐标表示不同的染色体，纵坐标表示该染色体上的平均甲基化水平。

![图15单染色体水平甲基化比例分布](.//picture/image22.png)

单染色体10kb区间内甲基化比例分布，红色为正链，绿色为负链，下图为不同C content在10kb区间的甲基化位点比例分布。

#### 基因区域甲基化分布统计

对每种C content中C位点在各个基因功能区域（Promoter区为TSS位点上游2kb的区域，EXON和INTRON根据基因组的结构注释信息得到） 的平均甲基化位点比例进行统计，画图如下（见03_Methylation\Sample_Plot）：

![图16 C位点在各基因功能区域的甲基化水平分布图](.//picture/gene_region_methylation.png)

横坐标表示不同的基因区域，纵坐标为甲基化水平

### 全基因组甲基化圈图

通过Circos[7]软件分别对基因组、CG甲基化分布状况进行作图，如下所示（可缩放矢量图在05_Circos目录下）：

![图17甲基化圈图](.//picture/circos.png)

左图从外圈到内圈分别是：

1.  基因组；
2.  基因组基因分布，外侧红色圈为正链基因，绿色为负链基因；
3.  基因组GC含量分布；
4.  数据在双链上的甲基化程度橙色为正链上的覆盖，紫色为负链上的覆盖。（并非正链比负链覆盖度高，只是因为为了显示变化趋势，两者缩放比例并不一致，从外向内依次为（CK2,CK3,Cd2,Cd3,CdSe1,CdSe2）。

**原图在03_Methylation\Circos目录下**

### 样品间甲基化相关性分析

样品间甲基化水平的相关性是检验实验可靠性和样本选择是否合理的重要指标。相关系数越接近1，表明样品之间甲基化模式的相似度越高。

使用methylKit统计各样品的CpG位点的甲基化情况，然后做pearson相关性分析。

![图18 样品甲基化水平相关性](.//picture/correlation.png)

样品间相关性分布图，颜色越深表示两个样品相关性越高。

![图19 样品甲基化聚类图](.//picture/correlation_tree.png)

样品甲基化水平聚类图，树枝的长度表示两个样品间的聚类，离的越近的样品相关性越高。

### 差异甲基化区域（DMR）分析

#### DMR分析

使用DSS分析软件进行DMR（differentially methylated regions）分析，对于差异甲基化区域分析考虑因素：

(1) 甲基化位点的距离相关性（ spatial correlation）：适当的使用临近的甲基化位点的信息可以提高每个位点甲基化水平的评估，提高DMR的鉴定；使用smoothing的方式能够鉴定相对较长的DMRs ;
(2) 位点测序深度（Read depth of the sites）： 位点的测序深度可以提高精确的信息，提高DMR鉴定统计值 ；
(3) 生物学重复异质性（the variance among biological replicates）：忽略生物学重复的差异会导致假阳性， DSS软件基于beta-binomial distribution ，考虑到生物学重复间的异质性；对于无生物学重复样本分析时，DSS使用smoothing后临近的位点作为生物学重复位点进行分析 。

结果见下表(详细结果见04_DMRs\DMR_result。

&[表11 DMR表格（示例,真实数据请看分析表格）](./table/DMR_result.txt)

chr： 染色体ID；
start： DMR起始位点；
end： DMR终止位点；
length： DMR长度；
C_number： DMR区域位点数目；
case： case组平均甲基化水平；
control： control组平均甲基化水平；
diff.Methy： 差异甲基化水平；
areaStat： 统计显著值。

#### DMR区域注释

注释差异甲基化区域所在的染色体区段，以获得在基因上下游，以及基因结构上的信息。并进一步对可能受其影响的基因（分别显示gene区域和启动子区域受到影响的基因，启动子区域为TSS位点上游2000bp）进行分类、富集分析(详细结果见04_DMRs\DMR_anno_gene)。

&[表12 DMR区域注释（示例,真实数据请看分析表格）](./table/DMR_gene_anno.txt)

chr： DMR所在的染色体；
start： DMR起始位点；
end： DMR终止位点；
gene_id： DMR所在的基因；
description： DMR所在基因的描述。

#### DMR区域长度分布

对于DMR长度分布进行作图展示。

![图20 DMR长度分布图](.//picture/image27.png)

DMR长度分布图，横坐标代表DMR长度，纵坐标代表在各个长度的DMR数目。

### GO富集分析

#### DMR区域基因GO富集分析
-------------------------

基于DMR在基因组上的分布，对 gene body 区域 ( 从TSS到TES ) 与DMR有重叠的基因进行功能富集分析。

使用topGO进行GO富集分析，分析时利用GO term 注释的差异基因对每个term 的基因列表和基因数目进行计算，然后通过超几何分布方法计算p value（显著富集的标准为p-value < 0.05），找出与整个基因组背景相比，差异基因显著富集的GO term ，从而确定差异基因行使的主要生物学功能。富集分析的结果见05_Enrichment\xx_vs_xx\GO_enrichment.xls，xx表示不同的分组。

&[表13 GO富集分析（示例）](./table/GO_enrichment.xls)

Catergory： 富集到的GO Term所处的分类；
GO.ID： 富集到的GO Term；
Term： 富集到的GO Term的描述；
list： 差异甲基化相关基因中富集到该Term的基因数目；
Total： 所有基因中富集到该Term的基因数目；
Pvalue： 富集显著性P值；
FDR： 对Pvalue做多重矫正后得到的矫正后P值。

对差异表达的基因的GO富集分析结果，按照分子功能MF、生物过程BP 和细胞组分CC 进行GO 分类，挑选每个GO 分类中挑选p-value最小即富集最显著的前10 个GO term条目进行展示，结果见下图。

![图 21 GO富集分析柱状图（示例）](.//picture/image28.png)

横坐标为Go term，纵坐标为每个term富集的-log10（p-value）。

根据GO富集结果，通过Rich factor、FDR值和富集到此GO Term 上的基因个数来衡量富集的程度。其中，Rich factor 指该GO Term 中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。FDR取值范围为0-1，越接近于零，表示富集越显著。挑选FDR值最小的即富集最显著的前20 个GO Term 条目进行展示，结果见下图。

![图22 GO富集分析气泡图（示例）](.//picture/image29.png)

富集分析结果会分别给出GO三个 ontology（细胞组分、子功能生物过程）的有向无环图，在这个图中，越接近根结点的 GO term越概括，往下分支的 GO term为注释到更细层级的 term。 程序默认把显著性最高前10个GO term设置为方形，其他的GO term为圆形。颜色越深，代表该GO term越显著，颜色由浅到深为无色-浅黄-深黄-红色，见下图。

![图23 Gene Ontology DAG富集图（示例）](.//picture/image30.png)

每个节点代表一个 GO 术语，分支代表包含关系，从上至下所定义的功能范围越来越小，方框代表富集程度 top10 的 GO 术语，颜色越深代表富集程度越高。

#### DMR区域Promoter相关基因GO富集分析

基于DMR在基因组上的分布，和基因promoter区域（转录起始位点上游2K） 与DMR有重叠的基因进行功能富集分析。

使用topGO进行GO富集分析，分析时利用GO term 注释的差异基因对每个term 的基因列表和基因数目进行计算，然后通过超几何分布方法计算p value（显著富集的标准为p-value < 0.05），找出与整个基因组背景相比，差异基因显著富集的GO term ，从而确定差异基因行使的主要生物学功能。富集分析的结果见06_Enrichment_promoter\xx_vs_xx\GO_enrichment.xls，xx表示不同的分组。

&[表14 GO富集分析（示例）](./table/GO_enrichment.xls)

Catergory： 富集到的GO Term所处的分类；
GO.ID： 富集到的GO Term；
Term： 富集到的GO Term的描述；
list： 差异甲基化相关基因中富集到该Term的基因数目；
Total： 所有基因中富集到该Term的基因数目；
Pvalue： 富集显著性P值；
FDR： 对Pvalue做多重矫正后得到的矫正后P值。
对差异表达的基因的GO富集分析结果，按照分子功能MF、生物过程BP 和细胞组分CC 进行GO 分类，挑选每个GO 分类中挑选p-value最小即富集最显著的前10 个GO term条目进行展示，结果见下图。

![图 24 GO富集分析柱状图（示例）](.//picture/image28.png)

横坐标为Go term，纵坐标为每个term富集的-log10（p-value）。

根据GO富集结果，通过Rich factor、FDR值和富集到此GO Term 上的基因个数来衡量富集的程度。其中，Rich factor 指该GO Term 中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。FDR一般取值范围为0-1，越接近于零，表示富集越显著。挑选FDR值最小的即富集最显著的前20 个GO Term 条目进行展示，结果见下图。

![图25 GO富集分析气泡图（示例）](.//picture/image32.png)

富集分析结果会分别给出GO三个 ontology（细胞组分、子功能生物过程）的有向无环图，在这个图中，越接近根结点的 GO term越概括，往下分支的 GO term为注释到更细层级的 term。 程序默认把显著性最高前10个GO term设置为方形，其他的GO term为圆形。颜色越深，代表该GO term越显著，颜色由浅到深为无色-浅黄-深黄-红色，见下图。

![图26 Gene Ontology DAG富集图（示例）](.//picture/image33.png)

每个节点代表一个 GO 术语，分支代表包含关系，从上至下所定义的功能范围越来越小，方框代表富集程度 top10 的 GO 术语，颜色越深代表富集程度越高。

### KEGG富集分析

#### DMR区域基因KEGG富集分析

基于DMR在基因组上的分布，对 gene body 区域 ( 从TSS到TES ) 与DMR有重叠的基因进行功能富集分析。

我们统计各个KEGG Pathway 不同层级上包含的差异表达基因数目，进而确定差异表达基因主要参与的代谢途径和信号通路。以整个基因组为背景，采用超几何分布计算差异基因显著富集的通路。详见05_Enrichment\xx_vs_xx\KEGG_enrichment.xls，xx表示不同的分组。

&[表15 KEGG富集分析部分（示例）](./table/KEGG_enrichment.xls)

PathwayID： 通路ID；
Pathway： 通路名称；
Up/Down_number： 富集到该条通路下的上/下调基因数量；
DEG_number： 富集到该条通路下的差异基因总数；
total_number： 该条通路下的基因总数；
Up/Down_gene： 富集到该条通路下的上/下调基因ID（名称）。

根据差异表达的基因的KEGG富集分析结果，挑选p-value最小即富集最显著的前20 个Pathway进行展示，结果见下图。

![图27 KEGG Pathway 富集结果柱状图（示例）](.//picture/image34.png)

横坐标为pathway名称，纵坐标为每个pathway富集的-log10（p-value）。

根据KEGG富集结果，通过Rich factor、FDR值和富集到此pathway上的基因个数来衡量富集的程度。其中，Rich factor 指该pathway中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。FDR一般取值范围为0-1，越接近于零，表示富集越显著。挑选FDR值最小的即富集最显著的前20 条KEGG pathway进行展示，结果见下图。

![图28 KEGG 富集分析（示例）](.//picture/image35.png)

纵坐标为KEGG Pathway条目；横坐标为Rich factor，图中圆点的大小表示注释到该通路的差异基因的多少，颜色表示该通路的FDR值。图中展示的是结果里最显著的20个通路。

#### DMR区域Promoter相关基因KEGG富集分析

基于DMR在基因组上的分布，和基因promoter区域（转录起始位点上游2K）与DMR有重叠的基因进行功能富集分析。

我们统计各个KEGG Pathway 不同层级上包含的差异表达基因数目，进而确定差异表达基因主要参与的代谢途径和信号通路。以整个基因组为背景，采用超几何分布计算差异基因显著富集的通路，详见06_Enrichment_promoter\xx_vs_xx/KEGG_enrichment.xls，xx表示不同的分组。

&[表16 KEGG富集分析部分（示例）](./table/KEGG_enrichment.xls)

PathwayID： 通路ID；
Pathway： 通路名称；
Up/Down_number： 富集到该条通路下的上/下调基因数量；
DEG_number： 富集到该条通路下的差异基因总数；
total_number： 该条通路下的基因总数；
Up/Down_gene： 富集到该条通路下的上/下调基因ID（名称）。

根据差异表达的基因的KEGG富集分析结果，挑选p-value最小即富集最显著的前20 个Pathway进行展示，结果见下图。

![图29 KEGG Pathway 富集结果柱状图（示例）](.//picture/image36.png)

横坐标为pathway名称，纵坐标为每个pathway富集的-log10（p-value）。

根据KEGG富集结果，通过Rich factor、FDR值和富集到此pathway上的基因个数来衡量富集的程度。其中，Rich factor 指该pathway中富集到的差异基因个数与注释到的基因个数的比值。Rich factor越大，表示富集的程度越大。FDR一般取值范围为0-1，越接近于零，表示富集越显著。挑选FDR值最小的即富集最显著的前20 条KEGG pathway进行展示，结果见下图。

![图30 KEGG 富集分析（示例）](.//picture/image37.png)

纵坐标为KEGG Pathway条目；横坐标为Rich factor，图中圆点的大小表示注释到该通路的差异基因的多少，颜色表示该通路的FDR值。图中展示的是结果里最显著的20个通路。

## Reference

### Reference

[1] Langmead B, Trapnell C, Pop M, Salzberg SL. Ultrafast and memory-efficient alignment of short DNA sequences to the human genome.  Genome Biology 10:R25.

[2] Langmead B, Salzberg S. Fast gapped-read alignment with Bowtie 2.  Nature Methods. 2012, 9:357-359.

[3] Krueger F, Andrews SR. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. Bioinformatics. 2011 Jun 1;27(11):1571-2.

[4] Wang L, Wang S, Li W. RSeQC: quality control of RNA-seq experiments. Bioinformatics. 2012 Aug 15;28(16):2184-5.

[5] Helga Thorvaldsdóttir, James T. Robinson, Jill P. Mesirov.  Integrative Genomics Viewer (IGV): high-performance genomics data visualization and exploration. Briefings in Bioinformatics 2012.

[6] James T. Robinson, Helga Thorvaldsdóttir, Wendy Winckler, Mitchell Guttman, Eric S. Lander, Gad Getz, Jill P. Mesirov. Integrative Genomics Viewer. Nature Biotechnology. 2011. 29, 24--26 ()

[7] Krzywinski, M. et al. Circos: an Information Aesthetic for Comparative Genomics. Genome Res. 2009. 19:1639-1645

