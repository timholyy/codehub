# 全长转录组分析流程

## 1  下机数据整理
### 1.1 pacbio 下机数据处理
```
原始下机数据需要整理成  
movie.subreads.bam     
movie.subreads.bam.pbi
movie.subreads.subreadset.xml  


#isoseq数据在处理的时候只有ccs和二代校正3代比较慢，对测了多个cell的数据，对每个cell单独做ccs会比较快
#对数据量需要截取的，使用ScriptManager/lib/IsoSeq/cut_out_bam/cut_out_bam.pl


如果没有subreadset.xml (原始的下机数据一般都有，一般只需要针对截取后的数据处理)
dataset create --force --type SubreadSet movie.subreads.subreadset.xml  movie.subreads.bam  

如果没有.pbi(情况同上)
pbindex movie.subreads.bam 
```

### 1.2 二代测序数据处理
```
参考二代数据过滤的流程
放到01_Filter
```

## 2  Pacbio 下机数据处理
```
#注意，三代的每个样品需要单独处理
mkdir 02_Isoseq
mkdir 02_Isoseq/sample
cd 02_Isoseq/sample

#一步处理
#准备一个
cat movie_list :
m64032_200413_080304

cat primer.fa:
>NEB_5p
GCAATGAAGTCGCAGGGTTGGG
>Clontech_5p
AAGCAGTGGTATCAACGCAGAGTACATGGGG
>NEB_Clontech_3p
GTACTCTGCGTTGATACCACTGCTT


source /PERSONALBIO/Publicsoftware/anaconda3/bin/activate isoseq3
mkdir 01_CCS 02_Lima 03_Refine 04_Cluster 05_polish
cat movie.list|xargs -i ccs /path/RawData/{}.subreads.2--2.bam 01_CCS/{}.ccs.bam --min-rq 0.9

cat movie.list|xargs -i lima 01_CCS/{}.ccs.bam primer.fa 02_Lima/{}.fl.bam --isoseq --peek-guess

cat movie.list|xargs -i isoseq3 refine 02_Lima/{}.fl.Clontech_5p--NEB_Clontech_3p.bam primer.fa 03_Refine/{}.flnc.bam --require-polya

ls 03_Refine/*.flnc.bam > flnc.fofn

isoseq3 cluster flnc.fofn 04_Cluster/clustered.bam --verbose --use-qvs

dataset create --type SubreadSet merged.subreadset.xml movie1.subreadset.xml movie2.subreadset.xml movieN.subreadset.xml

isoseq3 polish 04_Cluster/clustered.bam merged.subreadset.xml 05_polish/polished.bam
```

### 2.1 CCS 
```
#ccs/roi,从subreads中提取每一个ZMW中的一致性序列
ccs m64032_200413_080304.subreads.2--2.bam 01_CCS/m64032_200413_080304.ccs.bam --min-rq 0.9
```

### 2.2 lima 
```
#lima，识别reads两端的接头，提取全长序列
lima 01_CCS/m64032_200413_080304.ccs.bam primer.fa 02_Lima/m64032_200413_080304.fl.bam --isoseq --peek-guess
```

### 2.3 refine 
```
#提取带polyA的全长非嵌合序列FLNC
isoseq3 refine 02_Lima/m64032_200413_080304.fl.Clontech_5p--NEB_Clontech_3p.bam primer.fa 03_Refine/m64032_200413_080304.flnc.bam --require-polya
```

### 2.4 cluster
```
#合并冗余的转录本，pacbio官方的cluster流程基于的是序列的相似性，可以理解为将表达了多条的RNA合并，根据合并的转录本数目，可以鉴定整条转录本的可信度，这一步已经可以得到HQ 和 LQ 转录本
ls 03_Refine/*.flnc.bam > flnc.fofn
isoseq3 cluster flnc.fofn 04_Cluster/clustered.bam --verbose --use-qvs
```

### 2.5 polish
```
#用subreads对转录本进行polish，得到高质量的isoform,这一步处理后可以得到每个碱基的质量
#理论上经过ccs和cluster之后，已经可以得到高质量的转录本，这一步的目的是对转录本上的碱基进行QC，得到每个碱基的质量值
```

### 2.6 二代校正3代
```
#用到的软件为proovread，这个软件会迭代的将二代测序数据与3代序列进行比对，根据比对结果进行校正，运行速度比较慢
#多个样品的一直用-s将fq文件追加到命令中,需要将gz文件解压
proovread -t 20 -l polished.hq.fasta -o leaf -s ../L0_1_clean_R1.fq -s ../L0_1_clean_R2.fq ...
#trimmed和untrimmed都是校正后的结果，trimmed截掉了未校正区域
#做全长转录组分析的时候使用untrimmed.fq ，而做基因组拼接可以使用trimmed
```





## 3 三代数据比对参考基因组和合并冗余
```
mkdir 03_Map
```

### 3.1 比对基因组
```
# isoseqs3 polish后的高质量序列，或者经过二代校正的高质量序列
#    polished.hq.fasta / proovread.untrimmed.fq
# 基因组DNA序列
#    genome.fa
# 基因组注释文件
#    gene.gtf
# 需要注意: minimap默认情况下只能对4G以下的基因组进行mapping，4G以上的基因组会进行拆分，进行多次比对，出来的sam文件其实是多份map结果的合并，不能直接进行后续分析，所以比对的时候需要加上-I nG 增加minimap索引的上限
minimap2 -ax splice -t 30 -uf --secondary=no -C5   genome.fa  polished.hq.fasta -o hq_isoforms.sam

samtools view -bS -o hq_isoforms.bam hq_isoforms.sam 

samtools sort -o hq_isoforms.sorted.bam hq_isoforms.bam 

samtools view -h hq_isoforms.sorted.bam  > hq_isoforms.sorted.sam

```


### 3.2 合并冗余的转录本
```
#三代后续分析需要的系统环境
#主要需要的是cDNA_cupcake
source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/activate isoseq_downanalysis

#这里合并掉的转录本主要是剪切模式相同的序列，可以理解为将因为SNP,INDEL或者降解导致的转录本序列差异合并掉
#第一步是根据剪切模式合并转录本
collapse_isoforms_by_sam.py --input polished.hq.fasta  -s hq_isoforms.sorted.sam --dun-merge-5-shorter -o map
get_abundance_post_collapse.py map.collapsed  /path/polish.cluster_report.csv

##这一步跑完可以做一下map summary
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/Isoseq/collasped_stat/map_summary.pl -i 03_Map/ -o 03_Map/Map_summary.txt


#第二步是将剪接模式相似，5'端短的序列合并到长的序列上
filter_away_subset.py map.collapsed
```

### 3.3 对pacbio的测序饱和度进行评估
```
#这一步主要是根据flnc模拟样品的转录本数目，然后进行重抽样，根据不同抽样数目下检测到的geneloci和trancript数目评估测序的饱和情况
python ../../../../software/cDNA_Cupcake/annotation/make_file_for_subsampling_from_collapsed.py -i map.collapsed -o map.collapsed.for_subsampling.txt
```

### 3.4 合并多个样品的转录本
```
#上面的去冗余都是针对单个样品的，如果测了多个样品的pacbio，可以用下面的命令将转录本合并
mkdir 03_Map/Merge
#首先需要准备一个配置文件
#SAMPLE给的是每个样品的合并冗余结果的目录
chain.config：
SAMPLE=Leaf;/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/YF2018456/TPL201907032/Map/Leaf
SAMPLE=Root;/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/YF2018456/TPL201907032/Map/Root

GROUP_FILENAME=map.collapsed.group.txt
GFF_FILENAME=map.collapsed.filtered.gff
COUNT_FILENAME=map.collapsed.abundance.txt
FASTQ_FILENAME=map.collapsed.filtered.rep.fa


chain_samples.py sample.config count_fl

merged/
├── all_samples.chained_count.txt
├── all_samples.chained.gff
├── all_samples.chained_ids.txt
├── all_samples.chained.rep.fa
└── all_samples.chained.rep.renamed.fasta
```


## 4 与参考注释对比
```
mkdir 04_SQANTI
mkdir 04_SQANTI/sample


export PYTHONPATH=$PYTHONPATH:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/cDNA_Cupcake/sequence/

#如果是三加二的项目，二代数据要先使用STAR比对到基因组，需要的是比对的junction信息 #STAR构建基因组索引
STAR --runMode genomeGenerate --runThreadN 16 --genomeDir ./Ref --genomeFastaFiles Citrus_clementina_JGI/DNA/Cclementina_182_v1.fa --genomeSAindexNbases 13 --sjdbGTFfile Cclementina_182_v1.0.gene_AddGene_protein_coding.gtf 
#运行star， 
STAR --runThreadN 20 --genomeDir Danio_rerio_star --outSAMtype BAM SortedByCoordinate --twopassMode Basic --outFileNamePrefix wt_1 --readFilesIn ../../02_Filter/wt_1_clean_R1.fq ../../02_Filter/wt_1_clean_R2.fq
#最后得到的结果只需要*.out.tab

#注意输入的数据，单个样品和多个样品的时候文件有所差异
#如果没有二代数据， -c 参数不需要给
#/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/YF2018579/TPA202004375/04_SQANTI/SQANTI2-master/
python sqanti_qc2.py -t 30  --geneid --gtf all_samples.chained.gff gene.gtf genome.fa --fl_count all_samples.chained_count.txt --polyA_motif_list polyA.list -c "/path_to/STAR_map/*out.tab" --geneid 
```

## 5 融合基因分析
```
mkdir 05_Fusion
mkdir 05_Fusion/sample
```

### 5.1 融合基因
```
#需要的是3代的比对结果
fusion_finder.py --input hq_isoforms.fastq --fq -s hq_isoforms.fastq.sorted.sam -o lq_isoforms.fasta.fusion --cluster_report_csv polish.cluster_report.csv

perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/Isoseq/Fusion/filter_fusion_by_sam.pl -s hq_isoforms.fastq.sorted.sam -f lq_isoforms.fasta.fusion.rep.fa -g lq_isoforms.fasta.fusion.group.txt  -c lq_isoforms.fasta.fusion.abundance.txt -gff lq_isoforms.fasta.fusion.read_stat.txt  -o filtered
```

### 5.2 合并多个样品的融合基因
```
chain.config：
SAMPLE=wt;/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/YF2018579/TPA202004375/03_Map/fusion/wt
SAMPLE=rbm;/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/YF2018579/TPA202004375/03_Map/fusion/rbm46

GROUP_FILENAME=lq_isoforms.fasta.fusion.group.txt
GFF_FILENAME=filtered.fusion.gff
COUNT_FILENAME=filtered.fusion.abundance.txt
FASTQ_FILENAME=filtered.fusion.rep.fa

chain_fusion_samples.py chain.config count_fl

#融合基因注释
python sqanti_qc2.py --gtf ../all_samples.chained.gff --is_fusion --geneid gene.gtf genome.fa --skipORF 

perl -alne 'next if $.==1;($g,$t)=$F[0]=~/(\S+)\.(\d+)/;$hash{$g}{$t}=$F[6];END{foreach $y(keys %hash){print join("\t",$y,join("\t",map{$hash{$y}{$_}}sort keys %{$hash{$y}}))}}' Annot/all_samples.chained_classification.txt > anno
perl -alne '($x)=$_=~/transcript_id \"(\S+)\"/;($g,$t)=$x=~/(\S+)\.(\d+)/;$hash{$g}{$t}=$F[0].":".$F[3]."-".$F[4].":".$F[6];END{foreach $y(keys %hash){print join("\t",$y,join("|",map{$hash{$y}{$_}}sort keys %{$hash{$y}}))}}' all_samples.chained.gff|awk 'FNR==NR{a[$1]=$0}FNR<NR{$1=a[$1];OFS="\t";print}' - anno  > fusion.loci.txt
```

## 6 可变剪切分析
```
mkdir 06_AS
mkdir 06_AS/sample

#可变剪切分析需要的环境与之前的步骤不同，注意替换
source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/activate tapis

gene_model_to_splicegraph.py -a -A -d out_splicegraph -m 04_SQANTI/sample/map.collapsed.filtered_corrected.gtf
python splicegraph_statistics.py -a out_splicegraph/ -o AS_statistics.txt
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/Isoseq/AS/splicegrapher_plotter.pl -o ./ -AS_model out_splicegraph/ -pb_gtf 04_SQANTI/sample/map.collapsed.filtered_corrected.gtf -ref gene.gtf -AS_list GeneWithAs.txt

#汇总统计和画柱状图
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/Isoseq/AS/AS_stat.pl -i Leaf/AS_statistics.txt,Root/AS_statistics.txt -o ./

```


## 7 可变多聚腺苷酸化（APA）分析
```
mkdir 07_APA
mkdir 07_APA/sampel

source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/activate tapis
#tapis 在分析的时候需要调用gmap进行比对
cd 07_APA
gmap_build -d gmap_index genome.fa

cd sample/

#提取每个样品的flnc序列
#如果有多个movie，需要合并
samtools fasta -0 m54171_190711_232000.flnc.fasta -n 3_refine_removepolyA/m54171_190711_232000.flnc.bam

alignPacBio.py gmap_index/  genome/ genome.fa flnc.fasta  -p 20
run_tapis.py -p gene.gtf filtered/aligned.bam 


#汇总统计和画柱状图
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/Isoseq/APA/APA_stat.pl -i Leaf/tapis_out/polyA_summary.csv,Root/tapis_out/polyA_summary.csv -o ./
```


## 8 转录本注释
```
mkdir 08_Annotation
```

### 8.1 ORF预测
```
mkdir 08_Annotation/ORF
#多样品使用合并后的转录本03_Map/merge
#先提取转录本的ORF
/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/TransDecoder-TransDecoder-v5.5.0/TransDecoder.LongOrfs -t all_samples.chained.rep.fa -S --output_dir ./
#对提取的ORF进行blastp和pfam预测，作为蛋白质序列的数据库支持，非必须
diamond blastp -q longest_orfs.pep -d /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_NR/Viridiplantae.fa.dmnd -o blastp.outfmt6 -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5
hmmscan --cpu 20 --domtblout pfam.domtblout /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/PfamScan/data/Pfam-A.hmm longest_orfs.pep
#预测ORF
/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/TransDecoder-TransDecoder-v5.5.0/TransDecoder.Predict --single_best_only -t all_samples.chained.rep.fa --retain_pfam_hits  pfam.domtblout --retain_blastp_hits blastp.outfmt6 --output_dir ./ 

perl -ne '$_=~s/\.p\d+// if $_=~/^>/;print $_' all_samples.chained.rep.fa.transdecoder.cds > transdecoder.cds.fa
perl -ne '$_=~s/\.p\d+// if $_=~/^>/;print $_' all_samples.chained.rep.fa.transdecoder.pep > transdecoder.protein.fa
```


### 8.2 Annotation
```
#针对transdecoder.protein.fa 跑一边无参的Annotation流程
#注意这个文件为蛋白质文件，需要改成 diamond blastp
```

### 8.3 NovelGene Annotation
```
从Annotation中挑出novelgene的注释
```

## 9 表达量
```
mkdir 09_Expression
```

### 9.1 RSEM
```
#构建索引
mkdir 09_Expression/index
perl align_and_estimate_abundance.pl --transcripts index/all_samples.chained.rep.fa --seqType fa --est_method RSEM --prep_reference --output_dir ./ --gene_trans_map ../gene2transcript --aln_method bowtie2

#运行RSEM
perl align_and_estimate_abundance.pl --transcripts index/all_samples.chained.rep.fa --seqType fq --est_method RSEM  --output_dir ./ --gene_trans_map ../gene2transcript --aln_method bowtie2 --samples_file samplefile.txt --aln_method bowtie2

ls */RSEM.isoforms.results > rsem.isoforms.list

perl abundance_estimates_to_matrix.pl --est_method RSEM --out_prefix transcript --name_sample_by_basedir rsem.isoforms.list

mv transcript.counts.matrix transcript.reads_counts.xls
mv transcript.TMM.fpkm.matrix transcript.fpkm.xls
```

### 9.2 expression picture
```
# PCA
Rscript PCA.r transcript.reads_counts.xls mRNA_group.txt ./
# violin_plot
Rscript ScriptManager/lib/Expression/violin/violin.r -i transcript.fpkm.xls -o ./

# density
Rscript plot_FPKM.R transcript.fpkm.xls ./
# cor_pearson
Rscript  correlation.r transcript.fpkm.xls ./
```



## 10 Different expresed transcript
```
mkdir 10_DE
# DESeq
/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl

perl run_DE_analysis.pl --matrix isoform.RSEM.counts.xls --method DESeq --samples_file group.txt --output DESeq --contrasts contrast.txt
```




## 11 富集分析
参考常规项目的富集分析


## 12 UTR
```
gffcompare -r gene.gtf -s genome.fa -o gffcmp map.collapsed.filtered_corrected.gtf 
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Structure/UTR_search/UTR_search.pl -loci gffcmp.loci -gtf gene.gtf -o UTR_result
```

## 13 LncRNA
```
#针对没有任何注释的序列进行lncRNA预测
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/Isoseq/LncRNA/getUnannotSeq.pl --out unannot.fa --annotation ../08_Annotation_new/Annotation/Annotation.result.xls -t ../03_Map/new_merged/all_samples.chained.rep.fa
/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/cpc-0.9-r2/bin/run_predict_local.sh unannot.fa result.txt ./
```
