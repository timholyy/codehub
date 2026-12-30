# 甲基化分析前准备
### 基因组文件建立索引:

```
###bismark_genome_preparation
/PERSONALBIO/work/transcriptome/t00/software/biosoftware/bismark_v0.21.0/bismark_genome_preparation ./
##bismark软件会识别目录下的fa文件，所以需要保证目录内只有DNA的fa文件
```

### 基因不同区域的甲基化水平统计 

```
Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/genomeRegion/genomeRegion.r GTF.bed
sort -S 8G -k1,1 -k2,2n exon.txt|grep -vP "\t-\d+" > exon.bed
sort -S 8G -k1,1 -k2,2n intron.txt|grep -vP "\t-\d+" > intron.bed
sort -S 8G -k1,1 -k2,2n promoter.txt |grep -vP "\t-\d+" > promoter.bed

##NCBI染色体可能要加上这个参数gene.obj=readTranscriptFeatures(argv[1],remove.unusual=FALSE)
#/Business/psn_company/Work/Transcriptome/Datum/Public/Database/genome/Solanum_lycopersicum_NCBI/DNA/BSSeq/genomeRegion.r
```

### 基因组圈图

```
awk 'BEGIN{FS=OFS="\t"}{chr[$1]=$2;}END{for(i in chr){print "chr","-",i,i,0,chr[i],"black"}}' genome.fa.fai > karyotype.txt
#然后这里用sed去掉不展示的染色体
#step2 染色体GC比（这里window大小切记要注意调试，不可过多过少！！！）circos上图的标记有数量限制，需要控制track数量在70000以下，window的大小用基因组大小除以35000估算
#做基因组的bed文件
awk 'BEGIN{FS=OFS="\t";window=20000}{for(i=window;i<=$2;i=i+window){print $1,i-window,i}if(i>$2){print $1,i-window,$2}}' genome.fa.fai|sort  -k1,1 -k2,2n > genome.sorted.bed
#同样用sed去掉不需要的染色体
#计算GC比
bedtools nuc -fi genome.fa -bed genome.sorted.bed  |awk 'BEGIN{FS=OFS="\t"}FNR>1{print $1,$2,$3,$5}' > GC.txt
#统计正反链上的基因
awk 'BEGIN{FS=OFS="\t"}$5=="+"{print $2,$3,$4 >> "genes.plus.txt"}$5=="-"{print $2,$3,$4 >> "genes.negative.txt"}' Annotation.xls
```

### 差异甲基化区域分析

```
awk '$3=="gene"{print}'  gene.gtf |perl -alne '($x)=$_=~/gene_id \"([^\;]+)\"/;($y)=$_=~/gene_biotype \"([^;]+)\"/;$start= $F[6] eq "+"? $F[3]-2000:$F[4];$end=$F[6] eq "+"?$F[3]:$F[4]+2000;$start=0 if $start < 0;print join("\t",$F[0],$start,$end,$F[6],$x,$y||$x)'|sort -k1V -k2n > gene_promoter
awk '$3=="gene"{print}'  gene.gtf |perl -alne '($x)=$_=~/gene_id \"([^\;]+)\"/;($y)=$_=~/gene_biotype \"([^;]+)\"/;print join("\t",@F[0,3,4,6],$x,$y)'|sort -k1V -k2n > gene_annotation
```

chr_list
```
#chr_list 染色体太多改一下chr_list，要不图片展示的时候染色体会堆在一起，就保留常染色体
```

## 准备config文件夹

group.txt
```
group\tsample
```
contrast.txt

```
control\ttreat
```
dmr_infile

```
sample\tDIR/03_Methylation/Methylation_Extractor/Sample/Sample_clean_R1_bismark_bt2_pe.deduplicated.CX_report.txt
```

## 报告准备

report_tmp(library_info.txt and project.txt)
```
library_info.txt

Sample	Lib. Name	Lib. Insert Size	Sequencing platform	Sequencing Mod
E35_0h	LBS00335	380 bp	Illumina	Paired-end, 2×150 bp
E36_0h	LBS00336	380 bp	Illumina	Paired-end, 2×150 bp

project.txt
项目编号	Tnj202204064
开题单号	TPL202204921
项目类型	全基因组甲基化测序（Whole Genome BS-Seq）
物种名	水稻（<i>Os Nipponbare</i>）
样本形式	原样
样本数目	8
测序平台	Illumina
读长模式	2×150bp
数据量	20G /样本
分析项目	标准生物信息分析
分析者工号	PSN12019193
完成日期	2022/6/24
```

## 分析

```
source ~/software/miniconda3/bin/activate snakemake_env
snakemake -s /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/BS_Snakemake/BS_SnakemakePipline.smk   -j 56 --restart-times 3 --cluster-config /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/BS_Snakemake/cluster.json  --cluster '/PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/BS_Snakemake/bsub_cluster.py {dependencies}'
```
![分析流程图](./workflow.png)

## 部分分析结果统计
```
python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/result_static.py -r result_dir
```
## 报告
```
#生成结果文件夹
sh  result_make.sh result_dir outdir group.txt

#报告展示文件准备及生成报告
sh  report_make2.sh result_dir outdir  sample
#sample 为报告要展示的样品，随机给一个样品名称

```
