# 重测序变异检测报告

## 项目整体流程概况

### 项目信息

&[项目信息](./table/project.txt)

### 分析项目及基本要求

&[分析项目](./table/content.txt)



### 参考基因组整理

根据项目提供参考基因组序列信息对其进行统计，具体的统计结果如表4。

&[表 4 参考基因组基本信息统计](./table/table4.txt)
Min sequence length：最短序列长度（bp）；
Max sequence length：最长序列长度（bp）；
Total sequence number：总序列数量；
Total sequence length：总序列长度（bp）；
N20：将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 20% 时，最后一条序列的长度（bp）；
N50：将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 50% 时，最后一条序列的长度（bp）；
N90：将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 90% 时，最后一条序列的长度（bp）；
N number：不确定碱基数量；
N rate：不确定碱基数量占拼接序列长度的比例；
GC content %：GC 含量百分比；
Sequences greater than 1kb：序列长度大于1 kb以上的序列数量。


**结果目录：1_RawData**

###  序列比对

将Reads 使用PacBio配套三代比对软件pbmm2 比对至参考基因组序列中，比对的参数按照默认参数设置，产生比对结果bam文件。序列比对的结果统计见下表。统计样品的平均覆盖深度和覆盖度，结果如下。

#### 序列比对结果概述

序列比对结果统计见下表。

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

SNV（单核苷酸突变）主要是指在基因组水平上由单个核苷酸的变异所引起的 DNA 序列多态性，包括单个碱基的转换、颠换等。我们采用 longshot（0.4.1）软件来进行 SNV 的检测：


&[表 7 每个样本的SNP数目和类型统计](./table/table7.txt)

注：

Sample：		样本名

Heter：	杂合 SNPs 数量，杂合SNP 表示该位点的一个等位基因上有与参考基因序列碱基不同的SNP

Homo：	纯合 SNPs 数量，纯合SNP 表示该位点的两个等位基因上都出现与参考基因序列碱基不同的SNP，且两者相同

Ts：	转换(transitions) 数量，嘌呤和嘌呤之间的替换，或嘧啶和嘧啶之间的替换

Tv：	颠换(transversions) 数量，嘌呤和嘧啶之间的替换

![图7 SNP分布图](./pictures/fig7_distribution.png)

**结果目录：4_Variants\stat**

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


**结果目录：5_Annotation**

#### SNP突变的碱基偏好性统计

为更加深入的研究突变的特征，根据突变前后碱基的类型可以看出不同类型的 SNP突变位点前后不同碱基的偏好性，其中一个样本的碱基偏好性统计如下图9。

![图9 突变碱基偏好性统计](./pictures/fig9_position_pref_SNP.png) 

横坐标为突变位点前后的碱基位置，0为SNP突变位点，负数代表突变位点前的碱基，正数代表突变位点后的碱基，纵坐标为不同碱基对应的数量。

**结果目录：4_Variants\stat**

#### SNP突变频谱分析

基因组SNP 突变可以分成6类。以T:A>C:G为例，此种类型SNP突变包括T>C和A>G。由于测序数据既可比对到参考基因组的正链，也可比对到参考基因组的负链，当T>C类型突变出现在参考基因组正链上，A>G类型突变即在参考基因组负链的相同位置，所以将T>C和A>G划分成一类。其中一个样本的SNP 频谱分析如图10所。

![图10 SNP突变频谱分析](./pictures/fig10_freq_SNP.png) 

**结果目录：4_Variants\stat**



### SV分析

#### SV检测与统计

生物的染色体结构是相对稳定的，但在自然或人为条件影响下，染色体结构可能发生变异。染色体结构变异主要包括：指定具有断点的复杂重排（BND/breakend标识中断记录），拷贝数变异（Copy Number Variation，CNV），缺失(Deletion, DEL)，重复（Duplications, DUP），插入 (Insertion, INS)，倒位(Inversion, INV)等。采用pbsv (commit v2.3.0)软件检测基因组中存在的染色体结构变异。

对每个样本检测到的各种类型的结构变异数量进行统计，结果见表13。

&[表 13 各样本的SV类型和结果统计](./table/table13.txt)


**结果目录：6_SV**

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


