# 真菌基因组框架图

## 项目整体流程概况

### 项目信息

&[项目信息](./table/project.txt)

### 分析项目及基本要求

&[分析项目](./table/content_asm.txt)

### 实验建库流程

#### 概述

样品经过 DNA 抽提、纯化、建库和测序，得到下机数据。各环节简要过程如下所述。

![实验建库流程图](./static/icon/library.png) 

#### 样品质检

1) 使用荧光染料（Quant-iT PicoGreen dsDNA Assay Kit）检测 DNA 总量;

2) 通过 1% 琼脂糖凝胶电泳检测 DNA 的完整性;

3) DNA 稀释的工作液保存于 4℃，储存液保存于 -20℃。

#### 二代文库制备

采用标准的 Illumina TruSeq Nano DNA LT 文库制备实验流程（Illumina TruSeq DNA Sample Preparation Guide）构建所需的基因组上机文库。实验主要流程如下（试剂盒：TruSeqTM DNA Sample Prep Kit ）:

1) DNA 片段化：利用 Covaris 打断 DNA，使其片段化，并通过磁珠纯化分选目标片段;

2) DNA 双末端修复：利用 End Repair Mix中 3’-5’ 核酸外切酶和聚合酶的共同作用，修复带有突出末端的 DNA 片段;

3) 3’ 端引入“A”碱基：在修复平整的 DNA 片段 3’ 端引入单碱基“A”；而在接头的 3’ 末端含有单碱基“T”，从而保证 DNA片断和接头能够通过“A”“T”互补配对连接，并防止接头连接 DNA 片段的过程中，DNA 插入片断彼此相连;

4) 接头连接：在连接酶的作用下，孵育含有标签的接头与 DNA 片段，使其相连;

5) 纯化连接产物：磁珠纯化连接产物，去除游离的及发生自连的接头序列;

6) 富集 DNA 片段：利用 PCR 选择性地富集两端连有接头的 DNA 片段，同时扩增 DNA 文库;

7) 验证文库：利用 Pico green 定量文库；并使用 Agilent Bioanalyzer 2100 对 PCR 富集片段进行质量控制，验证 DNA文库的片段大小及分布;

8) 均一化并混合文库：多样品 DNA 文库（multiplexed DNA libraries）均一化至 10nM 后等体积混合;

9) 上机测序：将混合好的文库（10 nM）逐步稀释定量至 4-5 pM 后进行上机测序。

![文库结构示例图](./static/icon/libstructure.png)

#### 二代上机测序

1) 上机测序前，需要先对文库在Agilent Bioanalyzer上进行质检，采用Agilent High Sensitivity DNA Kit。合格的文库有且只有单一的峰，且无接头二聚体;

2) 之后，采用Quant-iT PicoGreen dsDNA Assay Kit在Promega QuantiFluor荧光定量系统上对文库进行定量，合格的文库浓度应在2nM以上;

3) 将合格的各上机测序文库（Index序列不可重复）梯度稀释后，根据所需测序量按相应比例混合，并经NaOH变性为单链进行上机测序;

4) 使用测序仪进行双端测序。

#### 二代测序碱基读取原理

1) 加入改造过的 DNA 聚合酶和带有 4 种荧光标记的 dNTP，每次循环只掺入单种碱基;

2) 用激光扫描反应板表面，读取每条模板序列第一轮反应所聚合上去的核苷酸种类;

3) 将"荧光基团"和"终止基团"化学切割，恢复 3'端粘性，继续聚合第二个核苷酸;

4) 统计每轮收集到的荧光信号结果，得到模板 DNA 片段的碱基序列。


### 分析流程

![分析流程图](./static/icon/analysis.png)

## 项目分析结果

### 测序概述

本项目采用全基因组鸟枪法（Whole Genome Shotgun，WGS）策略，构建不同插入片段的文库，利用第二代测序技术（Next-Generation Sequencing，NGS），基于Illumina NovSeq测序平台进行测序。本次测序总共构建了1个文库，文库的具体信息请参见下表。

&[测序概述](./table/table1.txt)

注:

Sample：		样本名

Insert Size：		文库插入片段长度

Sequencing Platform：	测序平台

Sequencing Mode：	测序模式

### 二代测序数据统计

分别对每个样品的下机数据进行统计，结果见下表。

&[测序数据统计](./table/table2.txt)

注:

Sample：		样品名

Reads Num.：		Reads总数

Total Bases(bp)：	碱基总数

N(%)：			模糊碱基所占百分比	

GC(%)：			GC含量

Q20(%)：		碱基识别准确率在99%以上的碱基所占百分比

Q30(%)：		碱基识别准确率在99.9%以上的碱基所占百分比

 
**结果目录：1_RawData/**

###  数据质控

#### 碱基质量分布

采用FastQC（[http://www.bioinformatics.babraham.ac.uk/projects/fastqc]）对数据进行质量控制。以(http://www.bioinformatics.babraham.ac.uk/projects/fastqc）对数据进行质量控制。以样品R)其中一个样品R1为例，具体结果分别见下图。

![单碱基质量分布图](./pictures/qc1.png) 

横坐标是reads碱基位置（5’->3’），纵坐标是所有reads在该位点碱基Q值统计。红线代表中位数，蓝线代表平均数，黄线代表25%-75%区间，触须是10%-90%区间。一般而言，reads的5’端和3’端的碱基质量较低，中间部分的碱基质量较高。从图中可知，本次测序过滤后的数据平均质量很高。

#### Base content分布

Base content分布主要用于检测测序数据是否存在AT、GC分离现象。通常，这种现象由建库或测序引入，并影响后续的生物信息分析结果。Base content分布结果见图2。结果显示，建库和测序表现出较好的均一度，可以进行后续信息分析。

![base content分布图](./pictures/qc2.png)  

横坐标是reads中碱基位置（5’->3’），纵坐标是该位点某碱基所占的比例统计。对基于Illumina测序平台的基因组测序中，基因组片段化过程中前几个位置的核苷酸组成表现出一定的偏好性，而这种偏好性与测序的物种和实验室环境无关，但会影响基因组测序的均一化程度。除此之外，其余位置四种碱基的出现频率应该是接近的。因此，好的建库和测序样品的四条线应该平行且接近，当部分位置的碱基出现Bias时，则四条线在某些位置纷乱交织，往往提示有overrepresented sequence的污染，当所有位置的碱基比例一致地表现出Bias时，即四条线平行但分开，往往代表文库有Bias（建库过程或本身特点、或者是测序中的系统误差）。

#### GC分布

GC content分布主要用来检测测序数据的GC分布是否正常。曲线形状的偏差往往提示存在不均一的序列组分，这通常是由于文库的内源或外源污染，通过不同的峰值，大致能够判断污染性质和来源。GC content分布结果见图3。GC content分布结果显示理论分布与实际分布一致，可以进行后续分析。

![GC content分布图](./pictures/qc3.png) 

横坐标是GC比，纵坐标为对应的 reads 数量。红色表示的是实际分布曲线，蓝色的是理论分布曲线（峰值与物种特性有关）。

####  Sequence base quality

Sequence base quality 主要用来检测测序数据的平均质量分布情况。峰尖代表测序质量，峰宽表示测序整体质量分布，较大峰宽或者前拖尾峰表示测序数据的部分数据质量偏低，峰尖对应的值较低表明整体测序结果较差。本次测序的峰值在Q36左右，表示测序质量较高。Sequence base quality结果见图4。

![Sequence base quality分布图](./pictures/qc4.png) 

碱基质量分布图，横坐标表示reads平均质量，纵坐标为对应平均质量值的reads数目。

**结果目录**：**1_RawData/fastQC**

### 二代测序高质量数据获取

测序数据包含一些带接头、低质量的 reads，这些序列会对后续的信息分析造成很大的干扰，为了保证后续信息分析质量，需要对下机数据进行进一步过滤，，即将原始下机数据（rawdata）过滤生成高质量序列（high quality data）。数据过滤的标准主要包括以下几点:

(1) 接头污染去除，采用AdapterRemoval（version 2）（Schubert M等，2016）去除 3' 端的接头污染;

(2) 质量校正，采用SOAPec（v2.0）（Luo等，2012）软件基于Kmer 频率对所有reads 进行质量校正，校正所采用的Kmer 设置为 17。

数据过滤的基本情况见下表。

&[高质量数据统计](./table/table3.txt)

注:

Sample：		样品名

HQ Reads：		高质量 reads数

HQ Reads%：		高质量reads 占下机reads 的百分比

HQ Data(bp)：		高质量 reads 碱基数

HQ Data %：		高质量序列碱基占下机碱基的百分比

**结果目录：2_HQData**


### Survey 分析

在进行正式的基因组组装前，可利用测序得到短插入片段文库（文库插入片段小于 1,500 bp）reads信息估算基因组的基本特征（如基因组大小）。即从一段连续序列中迭代地选取长度为K个碱基的序列，若read的长度为L，K-mer长度为K，则对于每一个reads，可以得到L-K+1个K-mer，选取K=19进行后续分析。K-mer深度分布曲线属于标准的泊松分布曲线，该曲线的形态受到以下几个因素的影响：测序错误率、基因组的杂合度和重复序列。以一个杂合度较高的物种的K-mer分布图为例，见图7，最左边的峰为测序错误峰，第二个峰为杂合峰，如果基因组杂合度比较低，则不会出现该峰；第三个峰为纯合峰，杂合峰的峰值所在位置一般为纯合峰所在位置的一半，基因组的杂合度越高，则杂合峰与纯合峰的比值越大；第四个峰为重复序列峰，在纯合峰值所在位置的两倍以上，重复序列越高，重复峰所占面积越大。

![图 6 K-mer 分布曲线示意图](./static/icon/survey-demo.png)   

采用JELLYFISH（version 2.0.0）计算得到每一个K-mer的深度分布图（Marcais G 和 Kingsford C，2011），如图7所示：

![图 7 19-mer深度分布图](./pictures/fig7_Survey.png)

横坐标代表K-mer 深度，纵坐标为该深度下的K-mer种类的数量。

利用G=(N×(L-K+1)-B)/D来估算被测物种的基因组大小，其中G代表基因组大小，N代表总reads数量，L代表平均reads长度，K代表K-mer，B代表低频率的K-mer，一般认为，低频率的K-mer可能为测序错误造成的，因此在进行基因组大小估算时，需要将此部分去除，D代表K-mer分布图中的峰值。

根据文献报道，杂合峰和纯合峰之间的比值能反映个体的杂合率，将本次分析得到的杂合峰与纯合峰的比值与文献报道的结果进行拟合，可以得到测序物种的杂合率（Kajitani R等，2014），见下表。

&[部分物种杂合率示例](./table/table_survey_demo.txt)

注：
Species:		物种
Heterozygosity(%)：	杂合率
Hetero-peak Height：	杂合峰高度
Homo-peak Height：	纯合峰高度

根据对测序数据的19-mer分析，可以预估得到具体统计结果见下表。

&[19-mer分析结果统计](./table/table6.txt)

注：
Method						kmer分析方法
K-mer						K个碱基的序列
K-mer individual number				K-mer数量
Depth						K-mer分布图峰值对应的横坐标数值
Genome size (M)					预估的基因组大小
Revised genome size (M)				修正后基因组大小
Heterozygous rate				杂合率
Repeat						重复序列比例
Probability having the same kmer		拥有相同K-mer数量的比例
Accuracy rate					计算准确度
Used bases (G)					所用reads的碱基数
X						平均测序深度

**结果目录：3_Survey**

### 基因组序列拼装与分析

#### 基因组拼装

采用 A5-MiSeq（Coil D等，2014）和 SPAdes（BankevichA等，2012）对去除接头序列的测序数据进行从头拼装，构建 contig 和 scaffold。使用pilon v1.18（Walker BJ等，2014）软件对结果进行校正，最终的contig文件见“*.contigs.fna”，scaffold文件见“*.scaffolds.fna”（*代表文件名）。

**结果目录：4_Assembly/1_AssemblyResult**

#### 基因组拼装效果评价

对拼装得到的contig和scaffold文件进行拼装效果评价，具体的拼装效果评估结果见下表。

&[基因组拼装结果统计](./table/table7.txt)

注：
Total sequence number		总序列数量
Total sequence length(bp)	基因组长度
Shortest (bp)			最短序列长度
Longest (bp)			最长序列长度
GC content			GC含量
N number			不确定碱基数量
N rate			不确定碱基数量占拼接序列长度的比例
Sequences greater than 1kb：	序列长度大于1 kb以上的序列数量
N20 (bp)			将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 20% 时，最后一条序列的长度
N50 (bp)			将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 50% 时，最后一条序列的长度
N90 (bp)			将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 90% 时，最后一条序列的长度

**结果目录：4_Assembly/1_AssemblyResult**

#### 基因组拼装完整性与连续性评估


**结果目录：4_Assembly/2_BUSCO**

真核生物中存在一类蛋白，该类蛋白的氨基酸序列在大部分真核生物中高度保守，将基因组拼装后的序列与这些蛋白进行比较，检测这类蛋白序列的完整度，从而达到间接评估基因组拼装完整性目的。采用BUSCO（Benchmarking Universal Single-Copy Orthologs，http://busco.ezlab.org，v3.0.2）来评估基因组拼装的完整性（Robert M等，2017）；该软件通过真菌界内物种均存在的单拷贝直系同源基因的进化信息来预测基因组拼装的完整性。最终通过基因组序列当中完整比对到的单拷贝基因的数量占总单拷贝基因数量的百分比来评定基因组拼装完整性的优劣，统计结果见下表。

&[基因组拼装完整性评估](./table/table8.txt)

注：
Sample：					样品名称
Property：					分析类型
number：					基因数量
percent(%)：					比对到的基因数量与总单拷贝基因数量的百分比
Complete BUSCOs：				完整比对到BUSCO单拷贝基因的数量
Complete and single-copy BUSCOs：		完整比对，且比对结果为一个拷贝基因的数量
Complete and duplicated BUSCOs：		完整比对，且比对结果多于一个拷贝基因的数量
Fragmented BUSCOs：				部分比对到BUSCO单拷贝基因的数量
Missing BUSCOs：				未比对到BUSCO单拷贝基因的数量
Total BUSCO groups searched：			BUSCO收录的总单拷贝基因数量


## 参考文献

### 参考文献

[1]	Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ: Basic local alignment search tool. Journal of molecular biology 1990, 215(3):403-410.
[2]	Marcais G, Kingsford C: A fast, lock-free approach for efficient parallel counting of occurrences of k-mers. Bioinformatics 2011, 27(6):764-770.
[3]	Schubert M, Lindgreen S, Orlando L: AdapterRemoval v2: rapid adapter trimming, identification, and read merging. 1C research notes 2016, 9:88.
[4]	Walker BJ, Abeel T, Shea T, Priest M, Abouelliel A, Sakthikumar S, Cuomo CA, Zeng Q, Wortman J, Young SK, Earl AM: Pilon: an integrated tool for comprehensive microbial variant detection and genome assembly improvement. PLoS One 2014, 9(11): e112963.


## 附录

### 名词解释

#### 质量值（Q值）

质量值，简称 Q 值，是碱基读取错误率 p 的取整映射结果。目前，Q 值与 p 值的对应关系有两种计算方式：标准 Sanger 变体计算方式以及早期 Solexa管道（如Illumina Genome Analyzer 软件）计算方式。以标准 Sanger 变体方式为例，Q 值被称为 Phred quality score，它与 p 值之间的对应关系用以下公式计算得到：

Qphred = -10 log10**p**

测序错误率与 Q 值的简明对应方式如下：

&[碱基错误率与质量值对应表](./static/icon/Q.txt)

不同测序平台得到的 FASTQ 文件中碱基的质量编码采用不同的方案，Q 值与碱基质量的对应关系为：Q 值加上一个偏移数值，得到的结果按照 ASCII 码表转换成对应的字符，参考信息如下所示（http://en.wikipedia.org/wiki/FASTQ_format）。![img](./static/icon/phred_range.png)

如果FASTQ 文件采用 Illumina 1.8+ 版本编码，将所有字符的 ASCII值减去偏移值 33，即可得到碱基的 Q 值。如字符 I 在 ASCII 码表中对应的值为73，减去 33 后得到40，则该字符对应位置的碱基的 Q 值为 40，换算为测序错误率为 0.01%。

### 文件格式介绍

#### Fastq格式

样品经过 DNA 抽提、纯化、建库和测序，得到下机数据。下机数据以双端（Paired-end） FASTQ 格式保存，见图 1。FASTQ 格式是一种文本格式，常用于存储生物学序列及其对应的质量分值。FASTQ 格式文件可以采用文本工具（如写字板、UltraEdit等工具）打开，其中第一行为序列名称（以 @ 开头）；第二行为原始序列；第三行为“+”号；不代表任何意义；第四行为第二行序列所对应的碱基质量信息。

@M00200:111:000000000-A6VNV:1:1101:15594:1337 1:N:0:6

ACGCGGGTATCTAATCCTGTTTGCTCCCCACGCTTTCGCGCCTCAGTGTCAGTTAC

+

ABABADBBDFFFGGGFGGGFGGHGBGHGGHGGGGGGHGGGGGGGHHGGFBGEG

### 软件列表

&[软件列表](./static/icon/software_asm.txt)
