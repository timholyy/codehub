# 真菌基因组近完成图

## 项目整体流程概况

### 项目信息

&[项目信息](./table/project.txt)

### 分析项目及基本要求

&[分析项目](./table/content.txt)

### 实验建库流程

#### 概述

样品经过 DNA 抽提、纯化、建库和测序，得到下机数据。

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


#### 三代文库制备
采用标准的 Pacbio Template Prep Kit 1.0 文库制备实验流程（20kb Template Preparation Using BluePippin Size Selection）构建所需的基因组上机文库。实验主要流程如下（试剂盒：Template Prep Kit 1.0）:

![实验建库流程图](./static/icon/3thlibprep.png)

1) 样品纯化：磁珠纯化提取好的基因组 DNA，然后用 Qubit 荧光计进行定量;

2) DNA 打断：纯化后的 DNA 加入 g-tube（covaris）打断管中打断，并用磁珠纯化;

3) 加入 ExoVII 核酸外切酶进行防止片段自连;

4) DNA Damage Repair Mix 修复 DNA 片断内部的 缺口;

5) End Repair Mix 修复 DNA 片段的黏性末端;

6) 磁珠再次纯化，并用 Qubit 荧光计定量;

7) 接头连接：在连接酶的作用下，孵育接头与 DNA 片段，使两者相连;

8) 再次加入核酸外切酶消化未连接片段;

9) 文库纯化：使用磁珠纯化，每步纯化后都进行 Qubit 定量；随后使用 Agilent Bioanalyzer 2100 检测文库，判定接下来片断分选的起始大小;

10) BluePippin 文库片段分选，并用磁珠纯化、Qubit 定量;

11) 使用 DNA Damage Repair Mix 孵育纯化分选片段 DNA 缺口修复;

12) 修复后文库进行磁珠纯化、Qubit 定量、2100 质检。




#### 三代上机测序

将文库单链环退火，分别与测序引物和聚合酶结合，随后将 binding 样品固定到 ZMW（zero-mode waveguides，零模波导孔）孔上，开始测序。

#### 三代测序碱基读取原理

在一个 SMRTCell（反应管：单分子实时反应孔）中有许多圆形纳米小孔——ZMW（零模波导孔），外径比检测激光波长小，激光从底部打上去后不能穿透小孔进入上方溶液区，能量被限制在一个小范围里，正好足够覆盖需要检测的部分，使得信号仅来自这个小反应区域，孔外过多游离核苷酸单体依然留在黑暗中，将背景降到最低。单个 ZMW 底部固定有一个结合了模板 DNA 的聚合酶，当加入测序反应试剂后，每个碱基配对合成后会发出相应的光并被检测。一个 Sequel SMRTCell 中有 100 万个 ZMW，每个孔中有一个单分子 DNA 链在高速合成。原始检测数据的结果，每合成一个碱基即显示为一个脉冲峰，每分钟 >100 个碱基的速度，配上高分辨率的光学检测系统，就能实时进行检测。

### 分析流程

![分析流程图](./static/icon/analysis.png)

## 项目分析结果

### 测序概述

本项目采用全基因组鸟枪法（Whole Genome Shotgun，WGS）策略，构建不同插入片段的文库，利用第二代测序技术（Next-Generation Sequencing，NGS），基于Illumina NovSeq测序平台，同时利用第三代单分子测序技术，基于PacBio Sequel测序平台对这些文库分别进行测序。本次测序总共构建了2个文库，文库的具体信息请参见下表。

&[测序概述](./table/table1.txt)

注:

Sample：		样本名

Insert Size：		文库插入片段长度

Sequencing Platform：	测序平台

Sequencing Mode：	测序模式

### 二代测序数据统计

对样品的下机数据进行统计，结果见下表。

&[测序数据统计](./table/table2.txt)

注:

Sample_Name：		样品名


Read_Num：		Reads总数

Total_base：	碱基总数

N(%)：			模糊碱基所占百分比	

GC(%)：			GC含量

Q20(%)：		碱基识别准确率在99%以上的碱基所占百分比

Q30(%)：		碱基识别准确率在99.9%以上的碱基所占百分比

 
**结果目录：1_RawData/illumina**

###  数据质控

采用fastp(https://github.com/OpenGene/fastp)软件对数据进行质量控制。

#### 碱基质量分布

测序错误率受测序仪本身、测序试剂、样品等多个因素共同影响。Reads不同位置的碱基平均质量值分布如下图所示。

![单碱基质量分布图](./pictures/qc1.png) 

横坐标表示碱基所在的Reads的位置，纵坐标表示单碱基的平均质量值。虚线左边为双端测序序列的R1端测序Reads的碱基质量值分布情况，虚线右边为R2端测序reads的碱基质量分布情况。

#### Reads 平均错误率分布

测序错误率是由每个碱基的测序Phred值（Phred score, Qphred）转化得到的。主要用来评价测序数据的预期出现测序错误的概率。Reads 平均预估错误率分布结果见下图。

![Reads 平均错误率分布图](./pictures/qc2.png)  

横坐标表示碱基所在的Reads的位置，纵坐标 为reads该位置上的平均错误率百分比。虚线左边为双端测序序列的R1端测序 Reads的错 误率分布情况，虚线右边为R2端测序reads 的错误率分布情况。

#### Reads 测序碱基含量分布

测序碱基类型（Base content）分布主要用于检测测序数据是否存在AT、GC分离现象。通常根据碱基互补配对原则AT、GC的数目应该是一致的，如果存在分离现象一般可能由于建库过程中的扩增或测序引入，这种现象会影响后续的生物信息分析结果。但是每条Reads起始的位置由于测序本身的局限性可能前几个碱基的A/T和C/G含量会有波动性，但并不会影响整体的数据质量。本次测序的Base content分布结果见下图。


![Reads 测序碱基含量分布图](./pictures/qc3.png) 

横坐标表示碱基所在的Reads的位置，纵坐标 为reads该位置上的平均碱基含量百分比。不同颜色的线代表不同类型的碱基。虚线左边为双端测序序列的R1端测序碱基含量分布情况，虚线右边为R2端测序reads的碱基含量分布情况。



**结果目录**：**1_RawData\QC**

### 二代测序高质量数据获取

测序数据包含一些带接头、低质量的 reads，这些序列会对后续的信息分析造成很大的干扰，为了保证后续信息分析质量，需要对下机数据进行进一步过滤，即将原始下机数据（rawdata）过滤生成高质量序列（high quality data）。数据过滤的标准主要包括以下几点：

(1) 接头污染去除，采用 fastp软件 去除 3' 端的接头污染；

(2) 质量过滤，采用滑动窗口法进行质量过滤，窗口大小设置为 5 bp 。从 3' 端向 5' 端滑动窗口，计算窗口内碱基的平均 Q 值，若 Q 值 < 20，删除窗口内的碱基；若 Q 值 ≥ 20，则停止滑动；

(3) 长度过滤，若双末端中任意一条 reads 的长度 ≤ 50 bp，则去除该双末端 reads。

(4) 模糊碱基N过滤，若双末端中 N碱基 的个数 ≥ 5，则去除该双末端 reads。

数据过滤的基本情况见下表。


&[高质量数据统计](./table/table3.txt)

注:

Sample：		样品名

HQ Reads：		高质量 reads数

HQ Reads%：		高质量reads 占下机reads 的百分比

HQ Data(bp)：		高质量 reads 碱基数

HQ Data %：		高质量序列碱基占下机碱基的百分比

**结果目录：2_HQData**

### 三代测序数据序列统计

对样品的三代下机数据进行统计，具体结果见下表，统计三代测序数据序列的长度分布，结果见下图。

&[三代数据统计](./table/table4.txt)

注：
Min sequence length (bp)：	最短序列长度

Max sequence length (bp)：	最长序列长度

Total sequence number：	总序列数量

N20 (bp)：	将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 20% 时，最后一条序列的长度

N50 (bp)：	将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 50% 时，最后一条序列的长度

N90 (bp)：	将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 90% 时，最后一条序列的长度

N number：	不确定碱基数量

N rate：	不确定碱基数量占拼接序列长度的比例

Total sequence length (bp)：	基因组长度

GC content：	GC 含量

Sequences greater than 1kb：	长度大于1kb的序列数量

![三代测序数据序列长度分布图](./pictures/fig5_reads_length.png) 

**结果目录：1_RawData/pacbio**

### Survey 分析

在进行正式的基因组组装前，可利用测序得到短插入片段文库（文库插入片段小于 1,500 bp）reads信息估算基因组的基本特征（如基因组大小）。即从一段连续序列中迭代地选取长度为K个碱基的序列，若read的长度为L，K-mer长度为K，则对于每一个reads，可以得到L-K+1个K-mer，选取K=19进行后续分析。K-mer深度分布曲线属于标准的泊松分布曲线，该曲线的形态受到以下几个因素的影响：测序错误率、基因组的杂合度和重复序列。以一个杂合度较高的物种的K-mer分布图为例，最左边的峰为测序错误峰，第二个峰为杂合峰，如果基因组杂合度比较低，则不会出现该峰；第三个峰为纯合峰，杂合峰的峰值所在位置一般为纯合峰所在位置的一半，基因组的杂合度越高，则杂合峰与纯合峰的比值越大；第四个峰为重复序列峰，在纯合峰值所在位置的两倍以上，重复序列越高，重复峰所占面积越大。

![K-mer 分布曲线示意图](./static/icon/survey-demo.png)   

采用JELLYFISH（version 2.0.0）计算得到每一个K-mer的深度分布图（Marcais G 和 Kingsford C，2011），如下图所示：

![19 k-mer深度分布图](./pictures/fig7_Survey.png)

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

&[19 k-mer分析结果统计](./table/table6.txt)

注：
K-mer：						K-mer长度
K-mer depth	：					K-mer分布图峰值对应的横坐标数值
Heterozygosity：			杂合率
Genome size (M)：					预估的基因组大小
Repetitive fraction：					重复序列比例
Used bases (G)：					所用reads的碱基数
X：						平均测序深度

**结果目录：3_Survey**

### 基因组序列拼装与分析

#### 基因组拼装

采用Flye、NextDenovo、Hifiasm等软件对测序数据进行从头拼装，构建contig和scaffold；使用pilon（Walker BJ等，2014）软件对结果进行校正，最终的contig文件见“*.contigs.fna”，scaffold文件见“*.scaffolds.fna”（*代表文件名）。

**结果目录：4_Assembly/1_AssemblyResult**

#### 基因组拼装效果评价

对拼装得到的contig和scaffold文件进行拼装效果评价，具体的拼装效果评估结果见下表。

&[基因组拼装结果统计](./table/table7.txt)

注：
Min sequence length:		最短序列长度
Max sequence length:	最长序列长度

Total sequence number		总序列数量
N20 (bp)			将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 20% 时，最后一条序列的长度
N50 (bp)			将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 50% 时，最后一条序列的长度
N90 (bp)			将所有序列按照长度从长到短排列，将序列长度按照该顺序依次相加，当相加的长度达到序列总长度的 90% 时，最后一条序列的长度
N number			不确定碱基数量
N rate			不确定碱基数量占拼接序列长度的比例
Total sequence length(bp)	基因组长度
GC content			GC含量
Sequences greater than 1kb：	序列长度大于1 kb以上的序列数量


**结果目录：4_Assembly/1_AssemblyResult**

#### 基因组拼装完整性与连续性评估


**结果目录：4_Assembly/2_BUSCO**

真核生物中存在一类蛋白，该类蛋白的氨基酸序列在大部分真核生物中高度保守，将基因组拼装后的序列与这些蛋白进行比较，检测这类蛋白序列的完整度，从而达到间接评估基因组拼装完整性目的。采用BUSCO（Benchmarking Universal Single-Copy Orthologs，http://busco.ezlab.org，v5.4.5）来评估基因组拼装的完整性（Robert M等，2017）；该软件通过真菌界内物种均存在的单拷贝直系同源基因的进化信息来预测基因组拼装的完整性。最终通过基因组序列当中完整比对到的单拷贝基因的数量占总单拷贝基因数量的百分比来评定基因组拼装完整性的优劣，统计结果见下表。

&[基因组拼装完整性评估](./table/table8.txt)

注：
number：					基因数量
percent(%)：					比对到的基因数量与总单拷贝基因数量的百分比
Complete BUSCOs：				完整比对到BUSCO单拷贝基因的数量
Complete and single-copy BUSCOs：		完整比对，且比对结果为一个拷贝基因的数量
Complete and duplicated BUSCOs：		完整比对，且比对结果多于一个拷贝基因的数量
Fragmented BUSCOs：				部分比对到BUSCO单拷贝基因的数量
Missing BUSCOs：				未比对到BUSCO单拷贝基因的数量
Total BUSCO groups searched：			BUSCO收录的总单拷贝基因数量


### 功能元件分析

#### 重复序列分析

基因组中的repeats依据其序列特征分为2类：串联重复(tandem repeats)和散在分布在基因组中的重复序列(interspersed repeats)。其中第二类主要是transposable elements(TEs)；其中第一类串联重复包含：microsatellites或simple sequence repeats（1-6个碱基为一个重复单元）和minisatellites（10-60个碱基的长序列为一个重复单元）。而TEs包含2种类型：class-I TEs通过RNA介导的（copy and paste）机制进行转座；class-II TEs通过DNA介导的（copy and paste）机制进行转座。前者成为retroelements，后者成为DNA transposons。

class-I TEs中主要由LTR(long terminal repeat)构成。LTR的部分序列可能具有编码功能。而non-LTR则包含2个子类：LINEs(long interspersed nuclear elements)和SINEs(short interspersed elements)，其中前者可能具有编码功能，后者则没有。\n\tclass-II TEs中加入了一个子类MITEs(miniature inverted repeat transposable elements)，是一类基于DNA的转座因子但却通过copy and paste的机制来转座。

重复序列的鉴定主要通过两种方式，即同源注释和从头注释。从头注释采用TRF软件（version 4.10.0）和RepeatModler（version v2.0.4）软件。RepeatModler程序的核心是两个从头重复序列搜索程序RECON（version 1.0.8，http://selab.janelia.org/recon.html）和RepeatScout（version1.0.5，http://repeatscout.bioprojects.org/），这两个程序采用互补的算法从生物学序列中鉴定重复元件的边界和重复元件家族之间的关系。RepeatModler辅助RECON和RepeatScout程序的运行，并利用RECON 和RepeatScout的结果创建、优化、分类假定的散在重复序列的保守模型。将RepeatModler分析得到的假定的散在重复序列的保守模型序列与Swiss-Prot数据库进行序列比对，将序列中与该数据库中有蛋白编码基因有序列相似性的序列去除（该编码蛋白的功能明显与重复序列无关）。同源注释采用RepeatMasker软件来完成（version 4.1.4），将 Repbase 数据库(版本为20150807)中包含的 Brassicaceae重复序列库与 RepeatModeler 预测结果合并作为本次搜索的lib文件，搜索引擎为 rmblastn2.2.27+。

**结果目录：5_FunctionalElements/1_RepeatSequence**

#### 非编码RNA预测

非编码RNA（non-coding RNA，ncRNA）是指不编码蛋白质的RNA。其主要类型包括转运RNA（tRNAs）、核糖体RNA（rRNAs）、snoRNAs、microRNAs、siRNAs、snRNAs、exRNAs、piRNAs、scaRNAs和长链非编码RNAs（lncRNAs）等。目前的研究发现，非编码RNA 与生物体内的很多细胞学过程相关，主要调控从DNA 到蛋白质的信息流，包括蛋白质的翻译过程、RNA剪接、DNA复制、基因表达调控等等。

采用tRNAscan-SE（version 2.0）预测全基因组中存在的tRNA（Lowe TM 和Eddy SR，1997）；采用Barrnap 0.9 预测rRNA 基因（Lagesen K等，2007）；其余非编码RNA 的预测主要通过与Rfam 进行比较获得（Griffiths-Jones S，2005），非编码RNA 预测的结果见下表。

&[非编码RNA预测结果统计](./table/table9.txt)

注：
Type：				非编码 RNA 的类型
Copy：				非编码 RNA 的拷贝数
Avg. Length (bp)：		非编码 RNA 的平均长度
Total Length (bp)：		非编码 RNA 的总长度
% of Genome：			非编码 RNA 占基因组总长度的比例

**结果目录：5_FunctionalElements/2_ncRNA**

#### 蛋白编码基因的预测
真核生物的基因结构包含编码区和非编码区，其编码区是间隔的，不连续的，可分为外显子和内含子，外显子能够转录出mRNA，编码出蛋白质，而内含子则不可以。真核生物的非编码区不能转录出mRNA，但是对基因的转录具有调控作用。其中，最重要的是位于基因5’ 端非编码区的启动子和3’ 非编码区的终止子，分别起到驱动和终止转录的作用。相比原核生物，真核生物的基因结构更为复杂，因此基因预测的准确性相对不高。为了提高基因预测的准确性，采用以下流程对基因模型进行预测：

1) 基因模型的从头预测，分别采用 Augustus（version 2.5.5）、glimmerHMM（version 3.0.4）和 GeneMark-ES（version 4.71）三种软件从头预测本基因组的基因模型（Stanke M 和 Morgenstem B，2005；Majoros WH，2004；er-Hovhannisyan V等，2008），并获得相应的基因预测结果；

2) 近缘物种的同源预测，采用exonerate软件（version 2.2.0， http://www.ebi.ac.uk/about/vertebrate-genomics/software/）利用近缘物种的蛋白质序列获得相应的基因预测结果。

3) 基因预测结果整合，采用EVidenceModeler（version 2.0.0）软件对从头预测结果、近缘物种同源预测结果进行整合（Haas BJ等，2008）。

基因预测的具体统计结果见下表。

&[基因预测结果统计](./table/table10.txt)

注：
Total Genes Length (bp)：			总基因序列长度
Genes Percentage of Genome (%)：		总基因长度占基因组长度的比例
Total Genes Number：				总基因数量
Average gene Length (bp)：			平均基因长度
Total Exons Number：				外显子数量
Average Exons Per Gene：			平均每个基因的外显子数量
Total Exons Length (bp)：			总外显子的长度
Exons Percentage Of Genome (%)：		外显子总长度占基因组长度的比例
Average Exons Length (bp)：			外显子的平均长度
Average Introns Length (bp)：			内含子的平均长度
Total CDSs Length (bp)：			CDS 的总长度
CDSs Percentage of Genome (%)：			CDS 占基因组的比例
Average CDS Length (bp)：			CDS 的平均长度

![基因长度分布图](./pictures/fig_genelength.png)

**结果目录：5_FunctionalElements/3_Gene**


### 亚系统分析

亚系统是生物体中功能的集合体，该集合体执行某一特定的生物学过程或形成特殊的结构复合体。

####  碳水化合物活性酶（CAZy）分析

CAZy 全称为Carbohydrate-Active enzymes Database（http://www.cazy.org），即碳水化合物活性酶数据库（Vincent L等，2014）。该数据库主要包含与糖苷键降解、修饰及生成相关的酶类家族。主要包含 5 大分类：糖苷水解酶（Glycoside Hydrolases，GHs）、糖基转移酶（Glycosyl Transferases，GTs）、多糖裂解酶（Polysaccharide Lyases，PLs）、碳水化合物酯酶（Carbohydrate Esterases，CEs)、辅助活性酶（Auxiliary Activities，AAs）。此外，该数据库还包含与碳水化合物结合相关的酶（Carbohydrate-Binding Modules，C1s）。

碳水化合物结合结构域是一种非催化结构域，能折叠成特定的三维空间结构，具有结合碳水化合物的功能。近年来研究表明：碳水化合物结合结构域能通过结合碳水化合物活性酶的底物，提高碳水化合物活性酶的催化结构域作用于底物的活性。

采用hmmscan（3.2.1, February 2015）（AndersK等，1994）软件来预测在基因组序列中存在的CAZy 酶类基因。

比对结果选取ORF序列长度>80 个氨基酸，E-value 临界值设置为 1e-5；氨基酸序列比对长度大于数据库当中氨基酸序列的30%；若序列比对长度< 80 个氨基酸，E-value 临界值设置为 1e-3，氨基酸序列比对长度大于数据库当中氨基酸序列的30%也作为选取对象。CAZy 分析的结果统计见下表，CAZy功能分类图，见下图。

&[CAZy 分析结果统计](./table/table11.txt)

注：
Type：				碳水化合物酶类型
Number of ORF：			注释到的基因数量
Percentage (%)：		注释到的基因数量占总预测到的ORF数量的比例


![CAZy功能分类图](./pictures/fig8_CAZy.png)

**结果目录：6_SubSystem/1_CAZy**

####  抗生素抗性（CARD）分析

CARD全称为The Comprehensive Antibiotic Resistance Database，即综合的抗生素抗性数据库（McArthur AG等，2013），通过抗生素抗性分析可以获得基因组序列中的抗生素抗性基因。

采用BLAST 软件预测在基因组中存在的与抗生素抗性相关的基因，BLAST比对设定参数E-value为1e-6，氨基酸序列的一致性在 45% 以上，且序列比对的长度与其序列长度的比值不低于 70%。抗生素抗性分析的结果统计见下表。

&[抗生素抗性分析结果统计](./table/table12.txt)

注：
Antibiotic Resistance genes：		抗生素耐药性基因
Antibiotic Target genes：		抗生素靶基因
Antibiotic Biosynthesis genes：		抗生素合成相关基因
Number of Genes：			基因数量
Percentage：				基因数量占总蛋白编码基因的比例

**结果目录：6_SubSystem/2_CARD**

####  真菌致病因子（DFVF）分析

真菌病原体会引起动植物宿主多种疾病。尽管真菌对人类健康和生命产生了广泛影响，但人们对新出现的真菌病原体构成的威胁知之甚少。DFVF的全称为database of fungal virulence factors，是真菌致病因子的综合在线数据库，该数据库收集了来自85个属的228个真菌菌株产生的2058个致病基因。
真菌致病因子的分析结果见“dfvf.xls”。

**结果目录：6_SubSystem/3_DFVF**

### 蛋白编码基因的亚细胞定位分析

#### 信号肽预测

信号肽（signal peptides）是蛋白质N-末端一段编码长度为5-30的疏水性氨基酸序列，用于引导新合成蛋白质向通路转移的短肽链。信号肽存在于分泌蛋白、跨膜蛋白和真核生物细胞器内的蛋白中。

信号肽指引蛋白质转移的方式有两种：（1）常规的分泌（Sec/secretory）通路；（2）双精氨酸转移（Tat/twin-arginine）通路。前者存在于原核生物蛋白质转移到质膜过程中，以及真核生物蛋白质转移到内质网膜的过程中。后者存在于细菌、古菌、叶绿体和线粒体中，信号肽序列较长、疏水性较弱且尾部区含有两个连续精氨酸。相比于前者转运非折叠蛋白质，后者能转运折叠蛋白质跨越双层脂质膜 。

信号肽指引蛋白质转运后，将由信号肽酶进行切除。信号肽酶有三种：（1）一型信号肽酶（SPaseI）；（2）二型信号肽酶（SPaseII）；（3）三型信号肽酶（SPaseIII）。大部分信号肽由SPaseI进行移除，SPaseI存在古菌、细菌和真核生物中，且在真核生物的内质网膜上仅存在一型信号肽酶。

采用SignalP 5.0软件（http://www.cbs.dtu.dk/services/SignalP/） 预测蛋白编码基因中存在的信号肽序列， 第五版本结合了深度神经网络（deep neural network）、条件随机分类（Conditional random field classification）和迁移学习（transfer learning）方法，能对信号肽在蛋白中的位置进行更准确的预测。针对真核生物仅含有 Sec/SPI信号肽进行预测。 

信号肽断裂位点结果如下图所示，该图中纵坐标为概率值，红线（SP）较高的区域为信号肽区域，黄线（OTHER）较高的区域为非信号肽区域，绿线（CS）较高的位点为切除位点（cleavage site），第24个氨基酸位置即为信号肽剪切位点。

![信号肽预测原理图](./static/icon/signalp.png)

每一个蛋白质序列的信号肽预测结果及切割位置见“signalp.xls”，部分结果如下表所示

&[信号肽预测的部分结果](./table/table14.txt)

注：
ID：			蛋白质ID
Prediction：		信号肽转移方式和信号肽酶组合
SP(Sec/SPI)		从N端氨基酸开始到剪切位点处各氨基酸的平均SP值
OTHER			从N端氨基酸开始到剪切位点处各氨基酸的平均OTHER值
CS Position		切除位点的位置及可能性

**结果目录：7_SubcellularLocations/1_Signal**

#### 跨膜螺旋预测

采用TMHMM（Server v 2.0）预测蛋白编码基因中的跨膜螺旋结构（Chen Y等，2003），该软件的预测原理主要基于隐马尔科夫模型。TMHMM读取FASTA格式的蛋白质序列，预测每一条蛋白质序列中跨膜区域、细胞内及细胞外区域。
具体每一个蛋白质序列的跨膜区域、细胞内及细胞外区域预测结果见“tmhmm_final.txt”。

**结果目录：7_SubcellularLocations/2_Tmhmm**

#### 分泌蛋白预测

分泌蛋白是指在细胞内合成后，在信号肽的引导下穿过细胞膜分泌到细胞外起作用的蛋白质。分泌蛋白中有许多是生命活动所需的重要酶类。分泌蛋白的N端是由15～30个氨基酸组成的信号肽，对分泌蛋白的分泌起主导作用。

使用信号肽预测工具SignalP，采用神经网络和隐马氏模型的方法预测蛋白序列是否是具有信号肽结构，再通过TMHMM工具对蛋白序列进行跨膜结构预测，最终筛选具有信号肽结构并且不含有跨膜结构的蛋白为分泌蛋白，结果统计如下表所示：

具体每一个蛋白质序列的信号肽预测结果及切割位置见“secretory_protein.xls”，部分结果如下表所示。

&[分泌蛋白预测的部分结果](./table/table15.txt)

注：
ID：			蛋白质ID
Prediction：		信号肽转移方式和信号肽酶组合
SP(Sec/SPI)		从N端氨基酸开始到剪切位点处各氨基酸的平均SP值
OTHER			从N端氨基酸开始到剪切位点处各氨基酸的平均OTHER值
CS Position		切除位点的位置及可能性


**结果目录：7_SubcellularLocations/3_Secretory_Protein**

#### 蛋白质亚细胞定位

亚细胞定位是指某种蛋白或表达产物在细胞内的具体存在部位,确定某种蛋白质或表达产物所在亚细胞位置的过程对于了解其功能和作用机制非常重要。准确预测蛋白质的细胞定位对于生物学研究具有重要意义,使用软件TargetP2.0分析蛋白亚细胞定位，结果见“*.targetp2.xls”文件。


**结果目录：7_SubcellularLocations/4_TargetP**

#### 次级代谢产物基因簇分析

许多微生物基因组中含有多个（30-40）编码次级代谢产物的基因簇。因而挖掘遗传数。据已成为现代检测抗生素或化疗药物等生物活性物质的重要方法。使用 antiSMASH（https://antismash.secondarymetabolites.org）寻找次级代谢产物，antiSMASH（The antibiotics and secondary metabolites analysis shell）是由 Tilmann Weber/Kai Blin (DTU) 和 Marnix Medema（Wageningen University）所开发的从基因组中寻找次级代谢基因簇的综合流程。

&[antismash分析结果](./table/table_antismash.txt)

注：

Seq ID：序列ID；

Region: 次级产物索引；

Type: 产物类型；

From, To: 在核酸序列上的位置；

Most similar known cluster: 在 MiBIG 数据库中找到的最相近的化合物；

Similarity: 与最相近的化合物的相似度；

![次级代谢产物基因簇分析](./static/icon/antiSMASH.png)

注:

1. antiSMASH 版本信息；

2. 预测到的次级代谢产物，颜色表示类型；

3. 输入序列信息；

4. 预测到的次级产物在输入序列上的位置分布；

5. 预测到的次级产物的具体信息。



**结果目录：7_SubcellularLocations/5_antiSMASH**

#### T3SS分泌系统预测

致病菌的生存繁殖扩散和非致病菌为了适应生存环境均会向外分泌蛋白质，其中细菌通过分泌通路进行蛋白质的跨胞浆膜转运的系统称为分泌系统。目前，分泌系统分为7类：I-VII，其中III型分泌系统(T3SS)与许多病原菌的感染机制相关。结果如下表所示。

&[T3SS 预测部分结果](./table/table_t3ss.txt)

注：

Seq ID：序列ID；

Description:描述；

Score：得分；

is secreted：是否为III型分泌系统；



**结果目录：7_SubcellularLocations/6_T3SS**


#### 真菌效应蛋白预测

许多真菌和卵菌是毁灭性的植物病原体，这些真核丝状病原体分泌效应蛋白以促进植物感染。EffectorP是一种用于分泌体中真菌和卵菌效应子预测的机器学习方法。使用EffectorP- 3.0软件实现对病原真菌的效应子预测,结果见“EffectorP.xls”文件。

**结果目录：7_SubcellularLocations/7_EffectorP**

### 蛋白编码基因功能注释

#### 概述
蛋白编码基因的功能注释的主要目的是对所有蛋白编码基因进行功能解析，从而在分子水平上对该物种进行解析。

蛋白编码基因功能注释的主要方法是将所有预测得到的蛋白编码基因与各种数据库中包含的蛋白质进行比较，若该蛋白质和数据中的某一蛋白质具有显著的序列相似性，则可以初步确定该蛋白具有和数据库中的蛋白质具有相似甚至是相同的功能。蛋白编码基因的功能注释的准确性依赖于两方面：

1) 即数据库本身的准确性。数据库根据其数据来源可以分为一级数据库和二级数据库。一般而言，二级数据库的准确性高于一级数据库，如Swiss-Prot数据库均来自于文献，准确性比较高；而其他大部分蛋白质数据库如Uniprot，Refseq，NR，NT大部分序列采用功能注释的方法获得，因此相对包含比较多的错误注释信息。在进行功能注释的过程中，尽量选取准确性高的数据库。
2) 判别规则的严谨性。即在序列比对的过程中，如何才能认为两个蛋白质序列具有显著的序列的相似性。一般而言，两条序列比对的区域越长，序列一致性越高，那么两条序列的功能就越有可能相似。在进行功能注释的过程中，尽量选取较为严谨的判别规则。蛋白编码基因功能注释的概述性结果见下表。

&[蛋白编码基因功能注释概述](./table/table16.txt)
注：
Database：		蛋白编码基因能在数据库中搜索到Hits
No. Of Genes：		在数据库中能搜索到Hits的蛋白编码基因数量
%：			在数据库中能搜索到Hits的蛋白编码基因数量占总数量的百分比

![蛋白编码基因功能注释统计图](./pictures/fig_genesummary.png)

#### 蛋白编码基因的序列比对

蛋白编码基因的序列比对采用 diamond（v2.0.14）软件来完成（B. Buchfink等，2015），序列比对所采用的数据库为NCBI nr数据库（release 2017.10.10）（准确性相对较高），序列比对的临界值选取为 1e-6，选取一个最佳的Hits进行功能的判别。序列比对的具体结果见“blastnr.xls”。

![NR注释物种统计图](./pictures/fig_NR.png)


**结果目录：8_Annotation/1_NR**

#### 蛋白编码基因的eggNOG注释

eggNOG是evolutionary genealogy of genes: Non-supervised Orthologous Groups的缩写。构成每个eggNOG的蛋白都是被假定为来自于一个祖先蛋白，并且因此或者是直系同源（orthologs）或者是旁系同源（paralogs）。Orthologs是指来自于不同物种的由垂直家系（物种形成）进化而来的蛋白，并且典型的保留与原始蛋白有相同的功能。Paralogs是那些在一定物种中的来源于基因复制的蛋白，可能会进化出新的与原来有关的功能。
相似的eggNOG 进一步被归类为更高级别的分类目录，如能量产生与转换、碳水化合物转运和代谢等等。通过eggNOG分析，可以得到每一个蛋白所属的eggNOG，从而推断出该蛋白质的功能。通过进一步的归类分析，可以获得该物种在基因组eggNOG注释的概述性结果。
蛋白编码基因的eggNOG的注释采用eggNOG-mapper软件（Jaime HC等，2017）来完成，diamond所采用的数据库为eggNOG（V4.5，2017.11.28），临界值选取 1e-6；eggNOG的功能判别规则为：E-value < 1e-6，选取一个最佳hits的eggNOG编号赋值给相应的蛋白编码基因。eggNOG注释的具体结果见文件“*.eggNOG_annotation.xls”，eggNOG注释的统计结果见文件“*.eggNOG_summary.xls”，*代表样品名。进一步利用eggNOG编号与eggNOG分类目录之间的对应关系，将每一个蛋白归类到eggNOG分类目录上，每一个eggNOG分类目录的数据统计结果见下图。

![eggNOG功能分类图](./pictures/fig10_eggNOG.png)


&[eggNOG分类注释结果统计](./table/table17.txt)
注：
Category：		eggNOG分类目录缩写；
Description：		eggNOG分类目录描述；
Value：			归类至该eggNOG分类目录中蛋白编码基因的数量；
%：			归类至该eggNOG分类目录中蛋白编码基因的数量占所有蛋白编码基因数量的百分比。

**结果目录：8_Annotation/2_eggNOG**

#### 蛋白编码基因的KEGG注释

KEGG（Kyoto Encyclopedia of Genes and Genomes），又称京都基因与基因组百科全书，是基因组破译方面的数据库。KEGG注释的主要目的包括两个：KO（KEGG Ortholog）注释，即将分子网络的相关信息进行跨物种注释；KEGG Pathway注释，即代谢通路注释，获得物种内分子间相互作用和反应的网络。
蛋白编码基因的KO及Pathway注释主要采用KEGG 的KAAS自动化注释系统完成（Moriya Y等，2007），其中基因集选择 “For Eukaryotes”，基因KO的判别规则选取 bi-directional best hit（BBH），KO注释的结果见“*.kegg.xls”文件，*代表样品名。KO注释完成后，将KO映射到相应的KEGG Pathway通路上，统计结果见“*.kegg.summary”文件，*代表样品名。KEGG Pathway的统计结果见下图。具体的KEGG代谢通路图如下图，详细通路图见“map”目录内文件。

![KEGG统计图](./pictures/fig11_KEGG.png)

![KEGG代谢通路图](./pictures/fig12_KEGGPathway.png)

**结果目录：8_Annotation/3_KEGG**

#### 蛋白编码基因的Swiss-Prot注释

Swiss-Prot数据库为二级数据库，Swiss-Prot数据库中的所有序列条目都经过有经验的分子生物学家和蛋白质化学家通过计算机工具并查阅有关文献资料仔细核实。Swiss-Prot数据库的每个条目都有详细的注释，包括结构域、功能位点、跨膜区域、二硫键位置、翻译后修饰、突变体等。该数据库中还包括了与核酸序列数据库EMBL/GenBank/DDBJ、蛋白质结构数据库PDB以及Prosite、PRINTTS等十多个二级数据库的交叉引用代码。
蛋白编码基因的Swiss-Prot（release 2017.11.22）的注释采用BLAST软件来完成，序列比对的临界值选取 1e-6；序列的功能判别规则为：E-value < 1e-6，选取一个最佳hits的Swiss-Prot名称赋值给相应的蛋白编码基因。SwissProt的注释结果见“*.SwissProt.xls”，*代表样品名。

**结果目录：8_Annotation/4_Swissprot**

#### 蛋白编码基因的GO注释

GO是Gene Ontology的缩写。GO的产生主要是为了解决同一基因在不同数据库中定义的混乱性以及不同物种的同一基因在功能定义上的混乱性。它是一个国际标准化的基因功能分类体系，提供了一套动态更新的标准词汇表（controlled vocabulary）来全面描述生物体中基因和基因产物的属性。GO总共有三个ontology，分别描述基因的分子功能（molecular function）、所处的细胞位置（cellular component）、参与的生物学过程（biological process）。GOSlim是缩减版的GO术语，它提供了基因组GO注释的概述性结果。
蛋白编码基因的GO注释采用InterPro（version 66.0，release 2017.11.23）软件来完成（Robert D. F等，2017），GO注释是将InterPro注释得到的结果对应到InterPro2GO序列ID当中并提取得到GO号。GOSlim注释结果采用map2slim完成（GOSlim采用Generic文件），GO注释的具体结果见“*.GO_annotation.xls”文件，GO注释的统计结果见“*.GO_summary.xls”文件，*代表样品名，GOSlim的分析结果见下图。

![GOSlim注释图](./pictures/fig13_GO.png)

**结果目录：8_Annotation/5_GO**

#### 细胞色素 P450 家族分析

细胞色素P450（cytochrome P450， CYP）是包含血红素作为辅因子的一个庞大的酶超家族，其起单加氧酶的作用。 在哺乳动物中，这些蛋白质氧化类固醇，脂肪酸和异源生物，对清除各种化合物以及激素合成和分解都很重要。 在植物中，这些蛋白质对于防御性化合物，脂肪酸和激素的生物合成很重要。
CYP通常是电子转移链中的末端氧化酶，大致可归类为含P450的系统(P450-containing systems)。 术语“P450”是从处于还原状态并与一氧化碳络合的酶的最大特征吸收波长（450 nm）处的分光光度的峰值而得名P450。 大多数CYP都需要蛋白质伴侣来传递一个或多个电子以还原铁（并且最终还原分子氧）。大多数细胞色素P450酶的功能是催化氧化有机化合物。细胞色素P450的受质包括有：如脂质与甾体激素的代谢中间产物，亦有药物与其他毒性化学物质等非生物物质。细胞色素P450类是涉及药物代谢与生物激活作用的主要酶类，约占到各种代谢反应总数的75%。
采用 BLASTP (2.5.0+) 软件预测在基因组序列中存在的P450基因。序列比对所采用的数据库为P450蛋白序列数据库。序列比对的临界值选取为 1e-5，选取一个最佳的Hits进行功能的判别。


**结果目录：8_Annotation/6_P450**

#### TCDB数据库注释

TCDB，全称是Transporter Classification Database，转运蛋白分类数据库，是膜转运蛋白，包括离子通道（ion channels）的分类系统 （TC system）。TCDB数据库转移系统以5个级别进行分类，第一级统计结果如下图： 

![TCDB功能一级分类图](./pictures/fig_TCDB.png)

![TCDB功能二级分类图](./pictures/fig_TCDB.subclass.png)

横坐标表示TCDB一级分类类型，纵坐标表示注释上的基因个数。

**结果目录：8_Annotation/7_TCDB**

#### Pfam数据库注释

蛋白质一般由一个或多个功能区构成，这些区通常被称为域。结构域的不同组合方式产生的蛋白质在自然界中各种不同。因此蛋白结构域 的鉴别对分析蛋白质的功能来说尤其重要。 Pfam数据库有两个组成部分：Pfam-A和Pfam-B，其中Pfam-A经过人工筛选，质量较高，详见http://pfam.xfam.org/。

**结果目录：8_Annotation/8_Pfam**

#### PHI数据库注释

PHI全称为Pathogen Host Interactions Database，病原与宿主互作数据库，主要来源于真菌、卵菌和细菌病原，感染的宿主包括动 物、植物、真菌以及昆虫。该数据库对寻找药物干预的靶基因研究有重要作用，同时该数据库还包括抗真菌化合物和相应的靶基因。数据库中 的每个基因都包含核酸和氨基酸序列，以及感染宿主过程中预测的蛋白功能的详细描述。 病原体PHI表型突变类型基因数目的统计情况如下图所示：

![病原体PHI表型突变类型分布图](./pictures/fig15_PHI.png)

横坐标表示表型突变类型，纵坐标表示注释上的基因个数。

**结果目录：8_Annotation/9_PHI**


#### MEROPS蛋白酶数据库注释

蛋白酶，也称多肽酶、蛋白水解酶。是水解蛋白质或多肽中氨基酸之间肽键的酶，可在肽链中的特定位置将肽链切断。MEROPS是一个关于蛋白酶及其抑制剂的数据库。采用 BLAST 软件（Stephen F.A 等，1990），将基因编码蛋白序列与MEROPS数据库进行比对，序列比对筛选统计结果见"MEROPS.xls"文件，蛋白酶序列文件见*fa文件。

**结果目录：8_Annotation/10_MEROPS**

### 基因组圈图绘制

基于基因预测的结果和注释信息，采用circos软件绘制该基因组的圈图，默认选择大于长度1M的序列进行绘图：

![基因组圈图](./pictures/fig-circos.png)

从内到外：第一圈：GC skew;第二圈：G+C content；第三圈： Cazy；第四圈：DFVF 第五圈：负义链上每一个 CDS 所属的 COG；第六圈：正义链上每一个 CDS 所属的 COG；第 七圈：刻度。

**结果目录：9_Circos**


## 参考文献

### 参考文献

[1]	Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ: Basic local alignment search tool. Journal of molecular biology 1990, 215(3):403-410.
[2]	Blake JD, Cohen FE: Pairwise sequence alignment below the twilight zone. Journal of molecular biology 2001, 307(2):721-735.
[3]	Conesa A, Gotz S: Blast2GO: A comprehensive suite for functional analysis in plant genomics. International journal of plant genomics 2008, 2008:619832.
[4]	Griffiths-Jones S: Annotating non-coding RNAs with Rfam. Current protocols in bioinformatics / editoral board, Andreas D Baxevanis 2005, Chapter 12:Unit 12 15.
[5]	Haas BJ, Salzberg SL, Zhu W, Pertea M, Allen JE, Orvis J, White O, Buell CR, Wortman JR: Automated eukaryotic gene structure annotation using EVidenceModeler and the Program to Assemble Spliced Alignments. Genome biology 2008, 9(1):R7.
[6]	Kajitani R, Toshimoto K, Noguchi H, Toyoda A, Ogura Y, Okuno M, Yabana M, Harada M, Nagayasu E, Maruyama H et al: Efficient de novo assembly of highly heterozygous genomes from whole-genome shotgun short reads. Genome research 2014, 24(8):1384-1395.
[7]	Kapitonov VV, Jurka J: A universal classification of eukaryotic transposable elements implemented in Repbase. Nature reviews Genetics 2008, 9(5):411-412.
[8]	Kelley DR, Schatz MC, Salzberg SL: Quake: quality-aware detection and correction of sequencing errors. Genome biology 2010, 11(11):R116.
[9]	Korf I: Gene finding in novel genomes. 1C bioinformatics 2004, 5:59.
[10]	Lagesen K, Hallin P, Rodland EA, Staerfeldt HH, Rognes T, Ussery DW: RNAmmer: consistent and rapid annotation of ribosomal RNA genes. Nucleic acids research 2007, 35(9):3100-3108.
[11]	Lombard V, Golaconda Ramulu H, Drula E, Coutinho PM, Henrissat B: The carbohydrate-active enzymes database (CAZy) in 2013. Nucleic acids research2013, 42(D1):D490-D495.
[12]	Lowe TM, Eddy SR: tRNAscan-SE: a program for improved detection of transfer RNA genes in genomic sequence. Nucleic acids research 1997, 25(5):955-964.
[13]	Majoros WH, Pertea M, Salzberg SL: TigrScan and GlimmerHMM: two open source ab initio eukaryotic gene-finders. Bioinformatics 2004, 20(16):2878-2879.
[14]	Marcais G, Kingsford C: A fast, lock-free approach for efficient parallel counting of occurrences of k-mers. Bioinformatics 2011, 27(6):764-770.
[15]	Mikhail Kolmogorov, Jeffrey Yuan, Yu Lin and Pavel Pevzner,Assembly of Long Error-Prone Reads Using Repeat Graphs.Nature Biotechnology2019,37,540–546
[16]	Moriya Y, Itoh M, Okuda S, Yoshizawa AC, Kanehisa M: KAAS: an automatic genome annotation and pathway reconstruction server. Nucleic acids research 2007, 35(Web Server issue):W182-185.
[17]	Parra G, Bradnam K, Korf I: CEGMA: a pipeline to accurately annotate core genes in eukaryotic genomes. Bioinformatics 2007, 23(9):1061-1067.
[18]	Powell S, Forslund K, Szklarczyk D, Trachana K, Roth A, Huerta-Cepas J, Gabaldon T, Rattei T, Creevey C, Kuhn M et al: eggNOG v4.0: nested orthology inference across 3686 organisms. Nucleic acids research 2014, 42(Database issue):D231-239.
[19]	Schubert M, Lindgreen S, Orlando L: AdapterRemoval v2: rapid adapter trimming, identification, and read merging. 1C research notes 2016, 9:88.
[20]	Stanke M, Morgenstern B: AUGUSTUS: a web server for gene prediction in eukaryotes that allows user-defined constraints. Nucleic acids research 2005, 33(Web Server issue):W465-467.
[21]	er-Hovhannisyan V., Lomsadze A., Chernoff Y. and Borodovsky M. Gene prediction in novel fungal genomes using an ab initio algorithm with unsupervised training. Genome Research, 2008, Dec 18(12):1979-90
[22]	Tempel S: Using and understanding RepeatMasker. Methods in molecular biology 2012, 859:29-51.
[23]	Walker BJ, Abeel T, Shea T, Priest M, Abouelliel A, Sakthikumar S, Cuomo CA, Zeng Q, Wortman J, Young SK, Earl AM: Pilon: an integrated tool for comprehensive microbial variant detection and genome assembly improvement. PLoS One 2014, 9(11): e112963.


## 附录

### 名词解释

#### 质量值（Q值）

质量值，简称 Q 值，是碱基读取错误率 p 的取整映射结果。目前，Q 值与 p 值的对应关系有两种计算方式：标准 Sanger 变体计算方式以及早期 Solexa管道（如Illumina Genome Analyzer 软件）计算方式。以标准 Sanger 变体方式为例，Q 值被称为 Phred quality score，它与 p 值之间的对应关系用以下公式计算得到：

Qphred = -10 log10**p**

测序错误率与 Q 值的简明对应方式如下：

&[碱基错误率与质量值对应表](./static/icon/Q.txt)

不同测序平台得到的 FASTQ 文件中碱基的质量编码采用不同的方案，Q 值与碱基质量的对应关系为：Q 值加上一个偏移数值，得到的结果按照 ASCII 码表转换成对应的字符，参考信息如下所示（http://en.wikipedia.org/wiki/FASTQ_format）。

![img](./static/icon/phred_range.png)

如果FASTQ 文件采用 Illumina 1.8+ 版本编码，将所有字符的 ASCII值减去偏移值 33，即可得到碱基的 Q 值。如字符 I 在 ASCII 码表中对应的值为73，减去 33 后得到40，则该字符对应位置的碱基的 Q 值为 40，换算为测序错误率为 0.01%。

### 文件格式介绍

#### Fastq格式

样品经过 DNA 抽提、纯化、建库和测序，得到下机数据。下机数据以双端（Paired-end） FASTQ 格式保存，见图 1。FASTQ 格式是一种文本格式，常用于存储生物学序列及其对应的质量分值。FASTQ 格式文件可以采用文本工具（如写字板、UltraEdit等工具）打开，其中第一行为序列名称（以 @ 开头）；第二行为原始序列；第三行为“+”号；不代表任何意义；第四行为第二行序列所对应的碱基质量信息。

@M00200:111:000000000-A6VNV:1:1101:15594:1337 1:N:0:6

ACGCGGGTATCTAATCCTGTTTGCTCCCCACGCTTTCGCGCCTCAGTGTCAGTTAC

+

ABABADBBDFFFGGGFGGGFGGHGBGHGGHGGGGGGHGGGGGGGHHGGFBGEG

### 软件列表

&[软件列表](./static/icon/software.txt)

### 方法材料

[真菌基因组材料方法描述](./static/icon/真菌近完成图材料方法描述.pdf)

[真菌基因组建库测序方法描述](./static/icon/真菌近完成图建库测序英文版本-Pacbio.pdf)

[真菌基因组DNA提取方法](./static/icon/真菌提取方法.pdf)

### 真菌基因组NCBI上传


[原始数据上传](./static/icon/原始数据上传SRA教程.pdf)

[真菌基因组NCBI上传教程-无注释版本](./static/icon/真菌基因组NCBI上传教程-无注释版本.pdf)

[真菌基因组NCBI上传教程-上传注释版本](./static/icon/真菌基因组NCBI上传教程-上传注释版本.pdf)


### 常见问题解答

[真菌常见问题解答](./static/icon/真菌常见问题解答.pdf)
