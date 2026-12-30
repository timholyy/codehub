# 重测序变异检测报告

## 项目整体流程概况

### 项目信息

&[项目信息](./table/project.txt)

### 分析项目及基本要求

&[分析项目](./table/content.txt)

### 实验建库流程

#### 概述

从DNA提取到上机测序，需要严谨、可靠的样本检测、质控流程，在每一环节都对样本质量严格控制，才能确保测序数据的真实可信。

![实验建库流程图](./static/icon/liabary.png) 

#### 基因组总DNA提取

对于各种不同来源的基因组样本，根据过往项目经验，选用最合适的基因组总DNA提取方法，并通过0.8%琼脂糖凝胶电泳检测DNA提取质量，同时采用紫外分光光度计对DNA进行定量。

#### 测序文库制备

以Illumina HiSeq测序为例，采用Illumina公司的TruSeq DNA PCR-free prep kit试剂的标准建库流程制备测序文库。

1) 首先对提取的DNA采用超声随机打断，进行序列末端修复，通过试剂盒中的End Repair Mix2切除DNA序列5’端的突出碱基，同时添加一个磷酸基团、补齐3’端的缺失碱基；

2) 在DNA序列的3’端添加A碱基以防止DNA片段自连，同时保证目标序列能与测序接头相连（测序接头3’端有一个突出的T碱基）；

3) 在序列5’端添加含有文库特异性标签（即Index序列）的测序接头，使DNA分子能被固定在Flow Cell上；

4) 采用BECKMAN AMPure XP Beads，通过磁珠筛选去除接头自连片段，纯化添加接头后的文库体系；

5) 对上述连上接头的DNA片段进行PCR扩增，从而富集测序文库模板，并采用BECKMAN AMPure XP Beads再次纯化文库富集产物；

6) 通过2%琼脂糖凝胶电泳，对文库做最终的片段选择与纯化。文库插入片段在~450bp。

#### 上机进行高通量测序

1) 上机测序前，需要先对文库在Agilent Bioanalyzer上进行质检，采用Agilent High Sensitivity DNA Kit。合格的文库有且只有单一的峰，且无接头二聚体。

2) 之后，采用Quant-iT PicoGreen dsDNA Assay Kit在Promega QuantiFluor荧光定量系统上对文库进行定量，合格的文库浓度应在2nM以上。

3) 将合格的各上机测序文库（Index序列不可重复）梯度稀释后，根据所需测序量按相应比例混合，并经NaOH变性为单链进行上机测序；

4) 使用测序仪进行双端测序。

### 分析流程

首先对高通量测序的原始下机数据根据序列质量进行初步评估与过滤，获得高质量数据。将高质量数据比对到参考基因组，统计比对信息。鉴定变异位点，统计变异的信息，绘制具备论文发表水准的变异位点分布图，全方位、客观地呈现以上分析结果。最后，对变异的信息做注释，并以图表的形式展示相应的注释结果。

![分析流程图](./static/icon/analysis.png)

## 项目分析结果

### 测序概述

本项目构建插入片段为400的文库，利用第二代测序技术（Next-Generation Sequencing，NGS），基于Illumina NovaSeq测序平台，对这些文库进行双末端（Paired-end，PE）测序。每个样本构建1个文库，文库的基本情况见表1。

&[表 1 测序概述](./table/table1.txt)

注:

Sample：			样本名			

Insert Size：		文库插入片段长度

Sequencing Platform：测序平台		

Sequencing Mode：	测序模式

### 下机数据统计

分别对每个样品的下机数据进行统计，结果见表2。

&[表 2 测序数据统计](./table/table2.txt)

注:

Sample：		样品名				

Reads Num.：	Reads总数			

Total Bases(bp)：碱基总数		

N(%)：		模糊碱基所占百分比	

GC(%)：		GC含量

Q20(%)：		碱基识别准确率在99%以上的碱基所占百分比

Q30(%)：		碱基识别准确率在99.9%以上的碱基所占百分比

 

**结果目录：1_RawData**

###  数据质控

#### 碱基质量分布
采用fastp（https://github.com/OpenGene/fastp）对数据进行质量控制。
测序错误率受测序仪本身、测序试剂、样品等多个因素共同影响。Reads不同位置的碱基平均质量值分布如下图所示。

![【图】 单碱基质量分布图](./pictures/qc1.png)
横坐标表示碱基所在的Reads的位置，纵坐标表示单碱基的平均质量值。虚线左边为双端测序序列的R1端测序 Reads的碱基质量值分布 情况，虚线右边为R2端测序reads 的碱基质量分布情况。

#### Reads 平均错误率分布
测序错误率是由每个碱基的测序 Phred 值（Phred score, Qphred）转化得到的。主要用来评价测序数据的预期出现测序错误的概率。Reads 平均预估错误率分布结果见下图。

![【图】 Reads 平均错误率分布图](./pictures/qc2.png)
横坐标表示碱基所在的Reads的位置，纵坐标 为reads该位置上的平均错误率百分比。虚线左边为双端测序序列的R1端测序 Reads的错 误率分布情况，虚线右边为R2端测序reads 的错误率分布情况。

#### Reads 测序碱基含量分布
测序碱基类型（Base content）分布主要用于检测测序数据是否存在AT、GC分离现象。通常根据碱基互补配对原则AT、GC的数目应该是一致的，如果存在分离现象一般可能由于建库过程中的扩增或测序引入，这种现象会影响后续的生物信息分析结果。但是每条Reads起始的位置由于测序本身的局限性可能前几个碱基的A/T和C/G含量会有波动性，但并不会影响整体的数据质量。本次测序的Base content分布结果见下图。

![【图】 Reads 测序碱基含量分布图](./pictures/qc3.png)
横坐标表示碱基所在的Reads的位置，纵坐标 为reads该位置上的平均碱基含量百分比。不同颜色的线代表不同类型的碱基。虚线左边为双端测序序列的R1端测序碱基含量分布情况，虚线右边为R2端测序reads的碱基含量分布情况。

**结果目录：1_RawData\QC**

### 高质量数据获取

测序数据包含一些带接头、低质量的 reads，这些序列会对后续的信息分析造成很大的干扰，为了保证后续信息分析质量，需要对下机数据进行进一步过滤，，即将原始下机数据（rawdata）过滤生成高质量序列（high quality data）。数据过滤的标准主要包括以下几点：

(1) 接头污染去除，去除 3' 端的接头污染；

(2) 质量过滤，采用滑动窗口法进行质量过滤，窗口大小设置为 5 bp 。从 3' 端向 5' 端滑动窗口，计算窗口内碱基的平均 Q 值，若 Q 值 < 20，删除窗口内的碱基；若 Q 值 ≥ 20，则停止滑动；

(3) 长度过滤，若双末端中任意一条 reads 的长度 ≤ 50 bp，则去除该双末端 reads。

(4) 模糊碱基N过滤，若双末端中 N碱基 的个数 ≥ 5，则去除该双末端 reads。

数据过滤的基本情况见表3。

&[表 3 高质量数据统计](./table/table3.txt)

注:

Sample：		     样品名

HQ Reads：	    高质量 reads数

HQ Reads(%)：	 高质量reads 占下机reads 的百分比

HQ Data(bp)：	高质量 reads 碱基数

HQ Data(%)：	   高质量序列碱基占下机碱基的百分比

**结果目录：2_HQData**

### 比对分析

#### 参考基因组整理

根据项目提供参考基因组序列信息对其进行统计，具体的统计结果如表4。

&[表 4 参考基因组基本信息统计](./table/table4.txt)

**结果目录：0_Refenrence**

####  序列比对

采用bwa（0.7.12-r1039）(Li,H.,and R. Durbin等，2009)mem程序将经过过滤后得到的高质量数据比对到参考基因组上，比对的参数均按照bwamem的默认参数。采用picard 1.107软件http://www.psc.edu/index.php/user-resources/software/picard对sam文件进行排序并转换为bam文件，采用 “FixMateInformation” 命令确保所有的Paired-end reads信息之间的一致性。测序数据的生成过程涉及到文库的扩增和簇的形成，这两个步骤容易产生一些 Duplicates（即PCR Duplicates和Optical Duplicates），这些Duplicates 不能作为变异检测的证据。采用Picard软件包中的 “MarkDuplicates” 去除Duplicates，即如果多个Paired Reads比对后具有相同的染色体坐标，则仅保留分值最高的Paired Reads。InDel附近的 reads 最容易出现 Mapping 错误，为了尽量减少由于 Mapping 错误导致的 SNP，需要对InDel附近的 reads 重新进行比对，以提高 SNP Calling 的准确性，采用GATK程序中的IndelRealigner命令对所有InDel附近的 reads 进行重新比对，以提高 SNP 预测的准确率。

#### 序列比对结果概述

序列比对结果统计见表5。

&[表 5 序列比对结果统计](./table/table5.txt)

注：

Sample：		样本名

Total reads：	总 reads 数量

Mapped reads：	比对至参考基因组上的reads数量（包括单端比对和双端比对）

Mapping rate：	比对率，比对至参考基因组上的reads数量占总 reads 数量的百分比

Dup. nums：	重复序列 reads 数量

Dup. rate：	重复序列 reads 数量占总 reads 数量的百分比

**结果目录：3_Mapping**

#### 比对深度和覆盖率统计

分别统计每一个样品的平均覆盖深度和覆盖度，结果如下。

&[表 6 比对测序深度和覆盖度结果统计](./table/table6.txt)

注：

Sample：	样本名；

Avg. Depth (×)：平均测序深度，比对至参考基因组的碱基总数除以基因组大小；

Coverage ≥ 1(% )：参考基因组中至少被 1 条序列覆盖的位点占基因的百分比；

Coverage ≥ 4(% )：参考基因组中至少被 4 条序列覆盖的位点占基因的百分比；

Coverage ≥ 10 (% )：参考基因组中至少被 10 条序列覆盖的位点占基因的百分比；

Coverage ≥ 20 (% )：参考基因组中至少被20条序列覆盖的位点占基因的百分比。

![图5 测序深度及覆盖图概述](./pictures/fig5_dep_cov.png)

左图为样品的测序深度分布图，横坐标代表测序深度，纵坐标代表在该测序深度下的碱基占所有碱基的比例。右图为在不同测序深度的累积碱基比例，横坐标代表测序深度，纵坐标代表超过该测序深度的碱基占所有碱基的比例。如测序深度为 1，纵坐标为 95，则代表 95% 的碱基其测序深度大于 1 ×。

![图6 测序深度分布图](./pictures/fig6_depth.png)

**结果目录：3_Mapping**

### SNP检测与注释

#### SNP检测与统计

SNP(单核苷酸多态性)主要是指在基因组水平上由单个核苷酸的变异所引起的DNA序列多态性，包括单个碱基的转换、颠换等。采用GATK软件（McKenna A等，2010）来进行SNP的检测，具体操作步骤如下：

(1) InDel附近的alignments 通常不可靠，需要利用已知的InDel信息进行 realignment。分两步：第一步利用GATK 软件包中的RealignerTargetCreator命令，输出一个包含所有可能的InDels的文件；第二步利用IndelRealigner命令对所有InDels附近的reads 进行重新比对，以提高SNP预测的准确率。

(2) 采用UnifiedGenotyper程序获得样品的SNP位点，stand_call_conf设置为30，stand_emit_conf设置为10；

为了保证 SNP 位点的可靠性，进一步对获得的SNP位点进行过滤，过滤标准如下：

(1) Fisher test of strand bias (FS) ≤ 60；

(2) HaplotypeScore≤ 13.0；

(3) Mapping Quality (MQ)≥ 40；

(4) Quality Depth(QD) ≥ 2；

(5) ReadPosRankSum≥ -8.0；

(6) MQRankSum> -12.5；

(7) alternative allele called in ≥ 4 reads。

按照上面的方法和过滤条件对每个样本得到的SNP 结果进行统计，结果见表7。

&[表 7 每个样本的SNP数目和类型统计](./table/table7.txt)

注：

Sample：		样本名

Heter：	杂合 SNPs 数量，杂合SNP 表示该位点的一个等位基因上有与参考基因序列碱基不同的SNP

Homo：	纯合 SNPs 数量，纯合SNP 表示该位点的两个等位基因上都出现与参考基因序列碱基不同的SNP，且两者相同

Ts：	转换(transitions) 数量，嘌呤和嘌呤之间的替换，或嘧啶和嘧啶之间的替换

Tv：	颠换(transversions) 数量，嘌呤和嘧啶之间的替换

![图7 SNP分布图](./pictures/fig7_distribution.png)

**结果目录：4_SNP\1_Detection**

#### SNP注释

采用 ANNOVAR（Wang K, Li M等，2010）软件对SNP 位点进行注释。其中一个样本的SNP注释结果见表8。

&[表 8-1 SNP注释结果统计](./table/table8-1.txt)

注：

exonic total:		外显子区域

synonymous SNV:		同义突变

nonsynonymous SNV:	非同义突变

stopgain:			导致获得终止密码子的SNP

stoploss:			导致丢失终止密码子的SNP

unknown:			由于注释用的基因结构注释数据库的错误导致的未知功能的位点

splicing: 			splicing junction 2 bp的区域

ncRNA total:			非编码 RNA 区域

ncRNA_exonic:			非编码区外显子区域

ncRNA_splicing:			非编码 RNA 的splicing junction 2 bp区域

ncRNA_exonic;splicing： 非编码区外显子区域的splicing junction 2 bp区域

ncRNA_intronic:			非编码区内含子区域

intronic:			内含子区域

intergenic: 		基因间区域

UTR5:			5’ UTR 区域

UTR3:			3’ UTR 区域

UTR5;UTR3:		5’ UTR 和3’ UTR 之间的区域

upstream:			转录起始位点上游 1 kb 的区域

downstream:		转录终止位点下游 1 kb 的区域

upstream;downstream:	转录起始位点上游和下游的区域

Total： 总计

&[表 8-2 编码区（CDS）SNP注释信息](./table/table8-2.txt)

注：

mutation_type：变异类型

gene:变异位点所在基因上的变异信息

chrom：参考序列名

pos：variant的位置

ref：参考序列的碱基

alt：Variant的碱基基

format 和XXX：这两行合起来提供了XXX这个样本的基因型的信息。XXX代表样品名称。format包含多个参数：GT、AD、DP、GQ和PL，其中GT表示的是样本的基因型；AD：(Allele Depth)为该样本中每一种allele的reads覆盖度,在diploid中则是用逗号分割的两个值，前者对应ref基因型，后者对应variant基因型；DP：（Depth）为该样本中该位点的覆盖度；GQ:基因型的质量值(Genotype Quality);PL：指定的三种基因型的质量值(provieds the likelihoods of the given genotypes);

@[图8 编码区上不同类型的SNP数目和基因组不同区域上SNP数目](./pictures/fig8_snp_annovar.html) 

**结果目录：4_SNP\2_Annotation**

#### SNP突变的碱基偏好性统计

为更加深入的研究突变的特征，根据突变前后碱基的类型可以看出不同类型的 SNP突变位点前后不同碱基的偏好性，其中一个样本的碱基偏好性统计如下图9。

![图9 突变碱基偏好性统计](./pictures/fig9_position_pref_SNP.png) 

横坐标为突变位点前后的碱基位置，0为SNP突变位点，负数代表突变位点前的碱基，正数代表突变位点后的碱基，纵坐标为不同碱基对应的数量。

**结果目录：4_SNP\1_Detection\stat_result**

#### SNP突变频谱分析

基因组SNP 突变可以分成6类。以T:A>C:G为例，此种类型SNP突变包括T>C和A>G。由于测序数据既可比对到参考基因组的正链，也可比对到参考基因组的负链，当T>C类型突变出现在参考基因组正链上，A>G类型突变即在参考基因组负链的相同位置，所以将T>C和A>G划分成一类。其中一个样本的SNP 频谱分析如图10所。

![图10 SNP突变频谱分析](./pictures/fig10_freq_SNP.png) 

**结果目录：4_SNP\1_Detection\stat_result**

#### SNP突变基因GO注释

GO是Gene Ontology的缩写。GO的产生主要是为了解决同一基因在不同数据库中定义的混乱性以及不同物种的同一基因在功能定义上的混乱性。它是一个国际标准化的基因功能分类体系，提供了一套动态更新的标准词汇表（controlled vocabulary）来全面描述生物体中基因和基因产物的属性。GO总共有三个ontology，分别描述基因的分子功能（molecular function）、所处的细胞位置（cellular component）、参与的生物学过程（biological process）。该部分如果未显示图片，则表示未注释到相关基因；如果有注释到相关基因，则如下图所示：

![图11 SNP突变基因GO注释](./pictures/fig11_GO_SNP.png)


#### SNP突变基因KEGG注释

KEGG（Kyoto Encyclopedia of Genes and Genomes），又称京都基因与基因组百科全书，是基因组破译方面的数据库。KEGG注释的主要目的包括两个：KO（KEGG Ortholog）注释，即将分子网络的相关信息进行跨物种注释；KEGGPathway注释，即代谢通路注释，获得物种内分子间相互作用和反应的网络。KO注释如果未显示图片，则表示未注释到相关基因；如果有注释到相关基因，则如下图所示：

![图12 SNP突变基因KEGG注释](./pictures/fig12_KEGG_SNP.png)

### InDel检测与注释

#### InDel检测与统计

InDel是Insertion和Deletion的总称，对检测到的InDel进行统计，结果见表9。插入缺失片段的长度分布见图13。

&[表 9 InDel检测结果统计](./table/table9.txt)

注：

Sample：		样本名				

Heter：		杂合InDel数量		

Homo：		纯合InDel数量

Insertion：		插入

Deletion：		缺失

![图13 InDel 长度分布](./pictures/fig13_Length_InDels.png) 

横坐标为插入缺失的长度（+为插入，-为缺失），纵坐标为相应长度InDel的数量。

**结果目录：5_indel\1_Detection**

#### InDel注释

采用 ANNOVAR（Wang K, Li M等，2010）软件对InDel位点进行注释。其中一个样本的InDel的注释结果见表10。

&[表 10-1 InDel注释结果统计](./table/table10-1.txt)

注：

exonic total:				外显子区域

frameshift deletion:			移码缺失导致蛋白编码基因的读框改变，长度为3的非整数倍

frameshift insertion:			移码插入导致蛋白编码基因的读框改变，长度为 3 的非整数倍

frameshift substitution: 移码替换，不改变蛋白编码基因的读框，长度为 3 的整数倍

nonframeshift deletion: 		非移码缺失，不改变蛋白编码基因的读框，长度为 3 的整数倍

nonframeshift insertion: 		非移码插入，不改变蛋白编码基因的读框，长度为 3 的整数倍

nonframeshift substitution: 非移码替换，不改变蛋白编码基因的读框，长度为 3 的整数倍

stopgain:					导致获得终止密码子的InDel

stoploss: 					导致丢失终止密码子的InDel

unknown: 				由于注释用的基因结构注释数据库的错误导致的未知功能的位点

splicing: 					splicing junction 2 bp的区域

ncRNA total:				非编码 RNA 区域

ncRNA_exonic:					非编码区外显子区域

ncRNA_exonic;splicing:			非编码 RNA 的exon和splicing之间的区域

ncRNA_splicing:					非编码 RNA 的splicing junction 2 bp区域

ncRNA_intronic:					非编码区内含子区域

ncRNA_UTR5: 					非编码区 5’ UTR 区域

intronic: 					内含子区域

intergenic: 				基因间区域

UTR5: 					5’ UTR 区域

UTR3: 					3’ UTR 区域

UTR5;UTR3:				5’ UTR 和3’ UTR 之间的区域

upstream: 					转录起始位点上游 1 kb 的区域

downstream: 				转录终止位点下游 1 kb 的区域

upstream;downstream:			转录起始位点上游和下游的区域

Total:  总计

&[表 10-2 编码区（CDS）InDel注释信息](./table/table10-2.txt)

注：

mutation_type：变异类型

gene:变异位点所在基因上的变异信息

chrom：参考序列名

pos：variant的位置

ref：参考序列的碱基

alt：Variant的碱基

format 和XXX：这两行合起来提供了XXX这个sample的基因型的信息。XXX代表样品名称。format包含多个参数：GT、AD、DP、GQ和PL，其中GT表示的是样本的基因型；AD：(Allele Depth)为sample中每一种allele的reads覆盖度,在diploid中则是用逗号分割的两个值，前者对应ref基因型，后者对应variant基因型；DP：（Depth）为sample中该位点的覆盖度；GQ:基因型的质量值(Genotype Quality);PL：指定的三种基因型的质量值(provieds the likelihoods of the given genotypes);

@[图14 编码区上不同类型的Indel数目和基因组不同区域上Indel数目](./pictures/fig14_indel_annovar.html)


**结果目录：5_indel\2_Annotation**

#### InDel突变基因GO注释

GO是Gene Ontology的缩写。GO的产生主要是为了解决同一基因在不同数据库中定义的混乱性以及不同物种的同一基因在功能定义上的混乱性。它是一个国际标准化的基因功能分类体系，提供了一套动态更新的标准词汇表（controlled vocabulary）来全面描述生物体中基因和基因产物的属性。GO总共有三个ontology，分别描述基因的分子功能（molecular function）、所处的细胞位置（cellular component）、参与的生物学过程（biological process）。该部分如果未显示图片，则表示未注释到相关基因；如果有注释到相关基因，则如下图所示：

![图15 InDel突变基因GO注释](./pictures/fig15_GO_INDEL.png)


#### InDel突变基因KEGG注释

KEGG（Kyoto Encyclopedia of Genes and Genomes），又称京都基因与基因组百科全书，是基因组破译方面的数据库。KEGG注释的主要目的包括两个：KO（KEGG Ortholog）注释，即将分子网络的相关信息进行跨物种注释；KEGGPathway注释，即代谢通路注释，获得物种内分子间相互作用和反应的网络。KO注释如果未显示图片，则表示未注释到相关基因；如果有注释到相关基因，则如下图所示：

![图16 INDEL突变基因KEGG注释](./pictures/fig16_KEGG_INDEL.png)


### CNV检测与注释

####  CNV检测与统计

拷贝数变异（Copy Number Variation，CNV）是一种复杂的现象，一般是由基因组发生重排导致的，一般指长度为1 kb以上的基因组大片段的拷贝数增加或者减少。采用CNVnator （version 0.2.7）（Abyzov A, et al. 2011）来检测全基因组中存在的CNV，其中bin_size设置为100，同时对CNVnator获得的结果进行筛选，将基因组中多拷贝区域去除，同时设置Read Depth值(将染色体正常区域的的Read Depth定义为1)，保留RD值<=0.05或>=1.8的区域。

对每个样本获得CNV区域的个数进行统计，结果见表11，分别将基因与这些区域对应起来，具体结果见“*_CNV”(*为样品名)。

&[表 11 各样本的CNV类型和结果统计](./table/table11.txt)

Deletion：拷贝数缺失的数目；

Duplication：拷贝数增加的数目。

####  CNV注释

对CNV区域内基因进行注释，结果见表12

&[表 12 CNV区域内基因注释](./table/table12.txt)

注：

CNV_Type：CNV变异类型

Chr_Pos:代表参考序列名和variant的位置

Length:拷贝数变化的区间长度

Normalized_readdepth:标准化后的read深度

T_test:置信值

Gaussian_value:Gaussian值

Gene:CNV变异区间存在的基因


**结果目录：6_CNV**

### SV分析

#### SV检测与统计

生物的染色体结构是相对稳定的，但在自然或人为条件影响下，染色体结构可能发生变异。染色体结构变异主要包括缺失(Deletion, DEL)，插入 (Insertion, INS)，倒位(Inversion, INV)，染色体内易位(intra-chromosomal translocation, ITX)，染色体间易位(Inter-chromosomal translocation, CTX)等。采用BreakDancer（v1.1）（[Chen et al., 2009](#_ENREF_2)）软件检测基因组中存在的染色体结构变异，该软件检测染色体结构变异的原理是基于Pair-end mapping，利用pair end read插入片段长度异常来进行检测。

对每个样本检测到的各种类型的结构变异数量进行统计，结果见表13。

&[表 13 各样本的SV类型和结果统计](./table/table13.txt)

CTX：	染色体间易位变异数量

DEL：	缺失变异数量

INS：	插入变异数量

INV：	倒置变异数量

ITX：	染色体内易位变异数量

![图17 SV长度分布](./pictures/fig17_SV_Length.png)

#### SV注释

对SV区域内基因进行注释，结果见表14

&[表 14 SV区域内基因注释](./table/table14.txt)

注：

Chr1和Chr2：参考序列名

Pos1和Pos2：variant的起始和终止的位置，Pos1为起始位置，Pos2为终止位置

Orientation1：variant起始位置处正向比对和反向比对的reads数

Orientation2：variant终止位置处正向比对和反向比对的reads数

Type：SV变异类型

Size：SV变异的长度

Score：SV变异的得分情况

num_Reads：SV变异区间平均reads数


Gene：SV变异区间基因信息


**结果目录：7_SV**

### 基因组变异图谱

结合每个样品的SNP、InDel、CNV和SV的分析结果，以参考序列为标尺，使用R circlize软件展示到环形图上。从图上可直观比较变异分析结果的分布情况。
结果如下所示：

![图18 circos图](./pictures/fig18_circos.png)
最外圈是参考序列位置坐标，由外到里，分别是基因位置，样品的SNP个数分布、InDel分布、CNV位置、SV位置

**结果目录：8_Circos**

## 参考文献

### 参考文献

[1] Lindgreen S. *AdapterRemoval: easy cleaning of next-generation sequencing reads.* BMC Res Notes. 2012, 5:337.

[2] Li H. and Durbin R. *Fast and accurate short read alignment with Burrows-Wheeler Transform*. Bioinformatics. 2009, 25:1754-60.

[3] McKenna A, Hanna M, Banks E, Sivachenko A, Cibulskis K, Kernytsky A, Garimella K, Altshuler D, Gabriel S, Daly M, DePristo MA. *The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data*. GENOME RESEARCH. 2010, 20:1297-303.

[4] Wang K, Li M, Hakonarson H. *ANNOVAR: Functional annotation of genetic variants from next-generation sequencing data.* Nucleic Acids Research. 2010, 38:e164.

[5] Abyzov A, Urban AE, Snyder M, Gerstein M. *CNVnator: an approach to discover, genotype, and characterize typical and atypical CNVs from family and population genome sequencing.* Genome Res. 2011, 21(6):974-84. 

[6] Ken Chen, John W Wallis, Michael D McLellan, David E Larson, Joelle M Kalicki, Craig S Pohl, Sean D McGrath, Michael C Wendl, Qunyuan Zhang, Devin P Locke, Xiaoqi Shi, Robert S Fulton, Timothy J Ley, Richard K Wilson, Li Ding, Elaine R Mardis. *BreakDancer: an algorithm for high-resolution mapping of genomic structural variation.* Nature Methods. 2009, 677–681.

[7] Shifu Chen, Yanqing Zhou, Yaru Chen, Jia Gu; fastp: an ultra-fast all-in-one FASTQ preprocessor, Bioinformatics, Volume 34, Issue 17, 1 September 2018, Pages i884–i890.



## 附录

### 名词解释

[4.1.1 名词解释](./static/icon/重测序名词解释.pdf)

### 文件格式介绍

[4.2.1 文件格式介绍](./static/icon/重测序文件格式介绍.pdf)

### 方法描述

[4.3.1 中文版方法描述](./static/icon/重测序分析材料与方法-中文版.pdf)

[4.3.2 英文版方法描述](./static/icon/重测序分析材料与方法-英文版.pdf)

### 结果解读

[4.4.1 结果目录概览](./static/icon/重测序结果目录.pdf)

[4.4.2 结果文件解读(pdf)](./static/icon/重测序分析结果解读.pdf)

[4.4.4 结果文件解读(视频)](https://meeting.tencent.com/wework/cloud-record/share?id=71647ff3-dd46-4e4e-a3f1-b3a0de024a5f&hide_more_btn=true&from=qywx)

[4.4.4 常见问题解答](./static/icon/重测序常见问题解答.pdf)

### 软件列表

&[软件列表](./static/icon/software.txt)


