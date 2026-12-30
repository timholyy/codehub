# 甲基化检测结题报告

## 项目整体流程概况

### 项目信息

&[项目信息](./table/project.txt)

### 分析项目及基本要求

&[分析项目](./table/content.txt)


## 项目分析结果

### 表观修饰

使用SMRT Link v6.0.0.47841，对最终的基因组组装结果进行甲基化位点检测和可能的甲基化转移酶识别的核苷酸基序（motif）的预测。能够预测到的修饰类型包括m6A，m4C，以及未知类型(modified_base)。结果统计如下表。

&[【表】 样品基因组修饰位点各类型统计信息](./table/tab1.txt)

注：
Type:	修饰位点类型, 
Number:	修饰位点个数, 
Percent%:	修饰位点占所有中的百分比。

### 基序信息统计

分别对每个样品的基因组基序信息进行统计，结果见下表。

&[【表】 样品基因组基序motif统计信息](./table/tab2.txt)

注：
motif:	甲基转移酶识别的核苷酸motif序列,
centerPos:	修饰碱基所在的位置,
modificationType:   甲基化类型，
fraction：  甲基化比例，
nGenome:	基因组中motif的个数, 
Mean Coverage: 修饰的motif的平均覆盖，
objectiveScore: 全部motif的总得分值。



### 甲基化motif在GR/IGR上的分布统计

#### 甲基化motif在GR/IGR上的分布统计 

甲基化motif在GR/IGR上的分布统计信息

&[【表】 甲基化motif在GR/IGR上的分布统计信息](./table/tab3.txt) 

注：
m4C. in genome:	m4C甲基化类型在基因组上的数量，
m4C. in GR(%)：	m4C甲基化类型在基因区域上的占比，
m6A. in genome:	m6A甲基化类型在基因组上的数量，
m6A. in GR(%)：	m6A甲基化类型在基因区域上的占比，
modified_base. in genome: 未知类型甲基化类型在基因组上的数量，
modified_base. in GR(%)：	未知类型甲基化类型在基因区域上的占比，



### motif基因注释

#### motif基因注释 

样品各motif位点上的基因在NR，SwissProt，KEGG，GO等各大数据库的注释情况展示。

#### motif基因注释结果 

motif基因注释结果见下表。

&[【表】motif基因注释](./table/tab4.txt)

注：
Pos: 位置；
Mod：修饰；
Info：信息；
Gene：基因；
nr_Hit_name：NR注释；
nr_Hit_description：NR描述；
ENOG_number：COG注释；
COG_categories：COG类型；
COG_function：COG功能
GO_number：GO注释；
KO：KEGG注释；
SwissProt_Hit_name：SwissProt注释；
SwissProt_Hit_description：SwissProt描述；
pfam_target_identifiers：pfam注释；
phi_Hit_name：PHI注释；
phi_Hit_description：PHI描述
tcdb_Hit_name：TCDB注释；
tcdb_Hit_description：TCDB描述。


### COG注释分布图

#### COG注释分布图 

甲基转移酶识别的核苷酸motif序列的COG注释和绘图分析。

![【图】 样品表观修饰基因COG注释](./pictures/cog.png)



### 甲基化圈图

#### 甲基化分布图 

表观修饰分布圈图如下图。

![【图】 样品表观修饰分布圈图](./pictures/circos.png)

注：
图中各圈从外至内依次代表：
基因组位置；
GC含量：以窗口2000bp，步长2000bp来统计，向内的红色部分表示该区域GC含量低于全基因组平均GC含量，向外的绿色部分与之相反，且峰值越高表示与平均GC含量差值越大；
GC偏好性：以窗口2000bp，步长2000bp来统计，具体算法为G-C/G+ C，向内的粉色部分表示该区域G的含量低于C的含量，向外的浅绿色部分与之相反。



## 参考文献

### 参考文献

[1] Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics. 2018 Sep 1;34(17):i884-i890.
[2] Li, H., and R. Durbin, Fast and accurate short read alignment with Burrows-Wheeler transform. Bioinformatics 2009,25(14):1754-60.
[3] Li H.*, Handsaker B.*, Wysoker A., Fennell T., Ruan J., Homer N., Marth G., Abecasis G., Durbin R. and 1000 Genome Project Data Processing Subgroup The Sequence alignment/map (SAM) format and SAMtools. Bioinformatics, 2009,25, 2078-9.
[4] Zhu P Fau - He, Lingyu, et al.Correction: OTG-snpcaller: An Optimized Pipeline Based on TMAP and GATK for SNP Calling from Ion Torrent Data. Electronic2015,26,1932-6203.
[5] McKenna A, Hanna M, Banks E. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. 2010 GENOMERESEARCH 20:1297-303
[6] Wang K, Li M, Hakonarson H. ANNOVAR: Functional annotation of genetic variants from next-generation sequencing data, Nucleic Acids Research, 2010,38:e164.
[7] Abyzov A, Urban AE, Snyder M, Gerstein M. CNVnator: an approach to discover, genotype, and characterize typical and atypical CNVs from family and population genome sequencing. Genome Res. 2011 Jun;21(6):974-84.
[8] Fan X, Abbott TE, Larson D, Chen K. BreakDancer: Identification of Genomic Structural Variation from Paired-End Read Mapping. Curr Protoc Bioinformatics. 2014;45:15.6.1-11.

