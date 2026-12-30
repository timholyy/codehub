# TDNA检测报告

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

首先对高通量测序的原始下机数据根据序列质量进行初步评估与过滤，获得高质量数据。采用 TDNAscan 软件（https://github.com/noble-research-institute/TDNAscan）进行T-DNA 检测。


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

### TDNA检测

#### 参考基因组整理

根据项目提供参考基因组序列信息对其进行统计，具体的统计结果如表4。

&[表 4 参考基因组基本信息统计](./table/table4.txt)

**结果目录：0_Refenrence**

####  TDNA检测结果

采用 TDNAscan 软件（https://github.com/noble-research-institute/TDNAscan）进行 T- DNA 检测，插入位点检测结果如下表：

&[表 5 TDNA插入位点统计](./table/table5.txt)

注：

Seq:           Chromosome number;

Breakpoint:	Start position of insertions (~ represents insertion position nearby);

SuppRead:		CLR represents the clipped reads number; DIR represents discordant reads number; 

TDNA_info: 	tdna_st and tdna_end represent the start and end position of T-DNA sequence truncated when inserted to reference genome;

Orientation: 	forward or reverse T-DNA inserted to reference genome; 

Freq: 		Insertion frequency。


**结果目录：TDNA**



## 参考文献

### 参考文献

[1] Lindgreen S. *AdapterRemoval: easy cleaning of next-generation sequencing reads.* BMC Res Notes. 2012, 5:337.

[2] Li H. and Durbin R. *Fast and accurate short read alignment with Burrows-Wheeler Transform*. Bioinformatics. 2009, 25:1754-60.




