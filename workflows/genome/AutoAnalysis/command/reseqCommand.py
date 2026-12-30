
referenceCommand=\
r'''

cd 0_Reference/

if [[ -e reference.finished ]];then
    echo 'using previously prepared reference'
else

    [ -e Genome.dict ] && rm Genome.dict

    java -jar /PERSONALBIO/Publicsoftware/picard/picard-2.18/picard.jar CreateSequenceDictionary R=Genome.fasta O=Genome.dict;
    /PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools faidx Genome.fasta
    perl /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/Assembly_stat_evaluation.pl Genome.fasta Genome.summary;
    /PERSONALBIO/Publicsoftware/bin/gff3ToGenePred Genome.gff3 Anno_refGene.txt;
    perl /PERSONALBIO/Publicsoftware/annotation/annovar/annovar2017/retrieve_seq_from_fasta.pl --format refGene --seqfile Genome.fasta Anno_refGene.txt --out Anno_refGeneMrna.fa;
    /PERSONALBIO/Publicsoftware/bwa/bwa-0.7.17/bwa index Genome.fasta


    [ -e split_bed ] && rm -r split_bed
    mkdir -p split_bed
    cd split_bed

    annoType='{annoType}'

    if [[ $annoType = "prot" ]];then
        echo $annoType
        awk '{{print $1"\t0\t"$2}}' ../Genome.fasta.fai > supper0.bed
    fi
    if [[ $annoType = "euk" ]];then
        echo $annoType
        /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/group_to_bed.py ../Genome.dict  {split_num}
    fi

    cd ..
    touch ../reference.finished

fi



'''

rawDataCommand=\
r'''
mkdir -p 1_RawData

#awk '{{if(!a[$1]++){ op=">" }else{op=">>"} ;print "cat "$3" "op" "$1"/1_RawData/"$1"_PE400_R1.fq.gz"}}' raw_fastq.txt |sh
#awk '{{if(!a[$1]++){ op=">" }else{op=">>"} ;print "cat "$4" "op" "$1"/1_RawData/"$1"_PE400_R2.fq.gz"}}' raw_fastq.txt |sh


awk '{a[$1]++}END{for(x in a){if(a[x] == 1)print x } }' raw_fastq.txt |awk 'FNR==NR{a[$1]++}FNR<NR{if(a[$1])print "ln -s "$3" 1_RawData/"$1"_PE400_R1.fq.gz\nln -s "$4" 1_RawData/"$1"_PE400_R2.fq.gz"  }' - raw_fastq.txt > link_fq.sh

awk '{a[$1]++}END{for(x in a){if(a[x] > 1)print x } }' raw_fastq.txt |awk 'FNR==NR{a[$1]++}FNR<NR&&a[$1]{if(!b[$1]++){ op=">" }else{op=">>"} print "cat "$3" "op" 1_RawData/"$1"_PE400_R1.fq.gz"; print "cat "$4" "op" 1_RawData/"$1"_PE400_R2.fq.gz" }' - raw_fastq.txt  > cat_fq.sh

cat link_fq.sh cat_fq.sh |sh

'''

fastqcCommand=\
r"""
mkdir -p 1_RawData/fastQC 
fastqc -t 2 -o 1_RawData/fastQC 1_RawData/{sample}_PE400_R*.fq.gz
cd 1_RawData/fastQC
#[ -e {sample}_PE400_R1_fastqc ] || unzip {sample}_PE400_R1_fastqc.zip
#[ -e {sample}_PE400_R2_fastqc ] || unzip {sample}_PE400_R2_fastqc.zip
"""
hqdataCommand=\
r"""
mkdir -p 2_HQData/
/PERSONALBIO/Work/Genome/G04/.local/bin/fastp -i 1_RawData/{sample}_PE400_R1.fq.gz -o 2_HQData/{sample}_HQ_R1.fq.gz -I  1_RawData/{sample}_PE400_R2.fq.gz -O 2_HQData/{sample}_HQ_R2.fq.gz --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT --length_required=50  -e 20 --n_base_limit 0 -w 10 -j 1_RawData/{sample}.json  -h 1_RawData/{sample}.html  
"""
fastqsummaryCommand=\
r'''
cd 1_RawData/
cat {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz | /PERSONALBIO/Work/Genome/Pipeline/Evo/Scripts/seqtk xuhqc - > {sample}.summary
sed -i 's/prefix/{sample}/g' {sample}.summary
md5sum {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz > {sample}.md5
cd ../2_HQData
cat {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz | /PERSONALBIO/Work/Genome/Pipeline/Evo/Scripts/seqtk xuhqc - > {sample}.summary
sed -i 's/prefix/{sample}/g' {sample}.summary
md5sum {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz > {sample}.md5
'''


mappingCommand=\
r'''
mkdir -p 3_Mapping/sorted
cd 3_Mapping/sorted
/PERSONALBIO/Publicsoftware/bwa/bwa-0.7.17/bwa mem -t 16 -R '@RG\tID:{sample}\tSM:{sample}\tPL:illumina\tLB:PE400\tPU:unit' ../../0_Reference/Genome.fasta ../../2_HQData/{sample}_HQ_R1.fq.gz ../../2_HQData/{sample}_HQ_R2.fq.gz | /PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools sort -@ 6 > {sample}.sorted.bam

/PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools index -@ 4 -b {sample}.sorted.bam {sample}.sorted.bai

'''

markdupCommand=\
r'''
mkdir -p 3_Mapping/markdup
cd 3_Mapping/markdup
/PERSONALBIO/Publicsoftware/sambamba/sambamba markdup -t 4 ../sorted/{sample}.sorted.bam {sample}.dedup_reads.bam 

'''

realignCommand=\
r'''
mkdir -p 3_Mapping/realign
mkdir -p 3_Mapping/plot/{sample}
cd 3_Mapping/realign
 # Realign possible indels
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T RealignerTargetCreator -R ../../0_Reference/Genome.fasta -I ../markdup/{sample}.dedup_reads.bam -o {sample}.intervals 
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T IndelRealigner -targetIntervals {sample}.intervals -R ../../0_Reference/Genome.fasta -I ../markdup/{sample}.dedup_reads.bam -o {sample}.realigned.bam 



'''

mapStatCommand=\
r'''
mkdir -p 3_Mapping/plot/{sample}

cd 3_Mapping/realign
/PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools flagstat {sample}.realigned.bam > {sample}.mapping_info

cd ../plot
perl /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/depth_v3.pl -b ../realign/{sample}.realigned.bam -o {sample}

Rscript /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/genome_depth.R {sample}/depth.txt ../../0_Reference/chr.list {sample}/{sample}


cd ../../

/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3 /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/map_stat.py 3_Mapping/
#mkdir -p 3_Mapping/plot/

'''

callVariantCommand=\
r'''
mkdir -p 4_SNP/{sample}
cd 4_SNP/{sample}    
[ -e bam.list ] || realpath ../../3_Mapping/realign/{bamtag}.realigned.bam > bam.list;

type='{type}'

if [[ $type = 'Mg' ]];then
    echo 'call snps in Mg model'
    java -jar -Xmx4g /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T UnifiedGenotyper -R ../../0_Reference/Genome.fasta -I bam.list -stand_call_conf 50  -nt 8 -glm BOTH -o {sample}.{chr}.raw_variants.vcf -L ../../0_Reference/split_bed/{chr}.bed;
else
    echo 'call snps in G model'
    java -jar -Xmx4g /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T UnifiedGenotyper -R ../../0_Reference/Genome.fasta -I bam.list -stand_call_conf 30  -nt 8 -glm BOTH -o {sample}.{chr}.raw_variants.vcf -L ../../0_Reference/split_bed/{chr}.bed;
fi


'''

concatCommand=\
r'''

cd 4_SNP/

mkdir -p ../5_INDEL/{sample}

realpath {sample}/{sample}.*.raw_variants.vcf  > {sample}/vcf.list

type='{type}'

# Call snp
java -jar /PERSONALBIO/Publicsoftware/picard/picard-2.18/picard.jar MergeVcfs I={sample}/vcf.list O={sample}/{sample}.raw_variants.vcf R=../0_Reference/Genome.fasta D=../0_Reference/Genome.dict
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T SelectVariants -R ../0_Reference/Genome.fasta -V {sample}/{sample}.raw_variants.vcf -selectType SNP -o {sample}/{sample}.raw_snps.vcf

if [[ $type = 'Mg' ]];then
    echo 'call snps in Mg model'
    java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ../0_Reference/Genome.fasta -V {sample}/{sample}.raw_snps.vcf --filterExpression "DP < 4 || QD < 2.0 || FS > 60.0 || MQ < 40.0 || HaplotypeScore > 13.0 || MappingQualityRankSum < -12.5 || ReadPosRankSum < -8.0" --filterName "LowQualFilter" -o {sample}/{sample}.marked_snps.vcf
else
    echo 'call snps in G model'
    java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ../0_Reference/Genome.fasta -V {sample}/{sample}.raw_snps.vcf --filterExpression "DP < 4 || DP > 2000 || QD < 2.0 || FS > 60.0 || MQ < 40.0 || HaplotypeScore > 13.0 || MappingQualityRankSum < -12.5 || ReadPosRankSum < -8.0" --filterName "LowQualFilter" -o {sample}/{sample}.marked_snps.vcf
fi
# Reseq
grep -vE "(LowQual|/2|/3)" {sample}/{sample}.marked_snps.vcf > {sample}/{sample}.final_snps.vcf 

# Call indel
[ -e ../5_INDEL ] || mkdir ../5_INDEL
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T SelectVariants -R ../0_Reference/Genome.fasta -V {sample}/{sample}.raw_variants.vcf -selectType INDEL -o ../5_INDEL/{sample}/{sample}.raw_indels.vcf
cd ../5_INDEL
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ../0_Reference/Genome.fasta -V {sample}/{sample}.raw_indels.vcf --filterExpression "DP < 4 ||QD < 2.0 || FS > 200.0 || ReadPosRankSum < -20.0" --filterName "LowQualFilter" -o {sample}/{sample}.marked_indels.vcf
# Reseq
grep -vE "(LowQual|/[2-9])" {sample}/{sample}.marked_indels.vcf > {sample}/{sample}.final_indels.vcf


'''

vcfStatCommand=\
r'''
cd 4_SNP

name="{sample}"

if [[ $name = "Total" ]];then
    perl /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/SNPInDelStats_total.pl -S {sample}/{sample}.final_snps.vcf -N {sample} -R ../0_Reference/Genome.fasta -O {sample}/stat;
    #python3 /PERSONALBIO/Work/Genome/G08/Script/Reseq_G/Snakemake_version/Scripts//hthm_v2.py {sample}/{sample}.final_snps.vcf {sample}/SNP.stat.xls;
else 
    perl /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/SNPInDelStats.pl -S {sample}/{sample}.final_snps.vcf -N {sample} -R ../0_Reference/Genome.fasta -O {sample}/stat;
fi
        
cd {sample}/stat;
perl /PERSONALBIO/Work/Genome/G08/Script/Reseq_G/Snakemake_version/Scripts/grep_chr.pl ../../../0_Reference/chr.list ../{sample}.final_snps.vcf >CMplot.data;
if [ ! -s CMplot.data ];then echo -e "0\t0\t0" >CMplot.data;fi
if [[ `grep -c 'SNP' CMplot.data` ==  1 ]];then cat CMplot.data|while read i m n;do echo -e "$i\t$m\t$n" >> CMplot.data;done;fi
/PERSONALBIO/Publicsoftware/R/R-3.4.4/bin/Rscript /PERSONALBIO/Work/Genome/G08/Script/Reseq_G/Snakemake_version/Scripts/after.call/snp_density.R CMplot.data
if [ ! -e SNP-Density.Col1.Col0.jpg ];then touch SNP-Density.Col1.Col0.jpg SNP-Density.Col1.Col0.pdf;fi
cd ../../../5_INDEL
perl /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/SNPInDelStats_total.pl -I {sample}/{sample}.final_indels.vcf -N {sample} -R ../0_Reference/Genome.fasta -O {sample}/stat;
#python3 /PERSONALBIO/Work/Genome/G08/Script/Reseq_G/Snakemake_version/Scripts/hthm_v2.py {sample}/{sample}.final_indels.vcf {sample}/Indel.stat.xls;

'''

annovarCommand=\
r'''


annoType='{annoType}'
perl /PERSONALBIO/Publicsoftware/annotation/annovar/annovar2017/convert2annovar.pl -format vcf4old 4_SNP/{sample}/{sample}.final_snps.vcf -out 4_SNP/{sample}/{sample}_final_snp.avinput -includeinfo -withzyg;
perl /PERSONALBIO/Publicsoftware/annotation/annovar/annovar2017/convert2annovar.pl -format vcf4old 5_INDEL/{sample}/{sample}.final_indels.vcf -outfile 5_INDEL/{sample}/{sample}_final_indel.avinput -includeinfo -withzyg;

if [[ $annoType = "prot" ]];then
    echo $annoType
    /PERSONALBIO/Work/Mg/Mg02/software/annovar/annotate_variation_bacteria.pl -geneanno --comment -buildver Anno 4_SNP/{sample}/{sample}_final_snp.avinput 0_Reference;
    /PERSONALBIO/Work/Mg/Mg02/software/annovar/annotate_variation_bacteria.pl -geneanno --comment -buildver Anno 5_INDEL/{sample}/{sample}_final_indel.avinput 0_Reference;
fi
if [[ $annoType = "euk" ]];then
    echo $annoType
    perl /PERSONALBIO/Publicsoftware/annotation/annovar/annovar2017/annotate_variation.pl -geneanno --comment -buildver Anno 4_SNP/{sample}/{sample}_final_snp.avinput 0_Reference;
    perl /PERSONALBIO/Publicsoftware/annotation/annovar/annovar2017/annotate_variation.pl -geneanno --comment -buildver Anno 5_INDEL/{sample}/{sample}_final_indel.avinput 0_Reference;
fi

samples=$( grep '#CHROM' 5_INDEL/{sample}/{sample}.final_indels.vcf | cut -f10- );
cat 5_INDEL/{sample}/{sample}_final_indel.avinput.exonic_variant_function | cut --complement -f 1,5,6,7,8,9,10,12,15,16,17 | sed "1i\mutation_type\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 5_INDEL/{sample}/All.indel.exonic_variant;
cat 4_SNP/{sample}/{sample}_final_snp.avinput.exonic_variant_function     | cut --complement -f 1,5,6,7,8,9,10,12,15,16,17 | sed "1i\mutation_type\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 4_SNP/{sample}/All.snp.exonic_variant
cat 5_INDEL/{sample}/{sample}_final_indel.avinput.variant_function        | cut --complement -f 4,5,6,7,8,9,11,14,15,16    | sed "1i\region\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 5_INDEL/{sample}/All.indel.variant
cat 4_SNP/{sample}/{sample}_final_snp.avinput.variant_function            | cut --complement -f 4,5,6,7,8,9,11,14,15,16    | sed "1i\region\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 4_SNP/{sample}/All.snp.variant


if [[ -e 0_Reference/Annotation.xls ]];then
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/annotateExonAnnovar.py 0_Reference/Annotation.xls 4_SNP/{sample}/All.snp.exonic_variant 4_SNP/{sample}/All.snp.exonic_variant.xls
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/annotateExonAnnovar.py 0_Reference/Annotation.xls 5_INDEL/{sample}/All.indel.exonic_variant 5_INDEL/{sample}/All.indel.exonic_variant.xls
    cut -f 2 4_SNP/{sample}/All.snp.exonic_variant|sed 's/:.*//' |sort -u > 4_SNP/{sample}/geneList
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Enrichment/CountGO.py -annotation 0_Reference/Annotation.xls -o 4_SNP/{sample}/ -geneList 4_SNP/{sample}/geneList
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Enrichment/CountKEGG.py -species ko -annotation 0_Reference/Annotation.xls  -o 4_SNP/{sample}/ -geneList 4_SNP/{sample}/geneList

    cut -f 2 5_INDEL/{sample}/All.indel.exonic_variant|sed 's/:.*//' |sort -u > 5_INDEL/{sample}/geneList
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Enrichment/CountGO.py -annotation 0_Reference/Annotation.xls -o 5_INDEL/{sample}/ -geneList 5_INDEL/{sample}/geneList
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Enrichment/CountKEGG.py -species ko -annotation 0_Reference/Annotation.xls  -o 5_INDEL/{sample}/ -geneList 5_INDEL/{sample}/geneList


fi

/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3 /PERSONALBIO/Work/Genome/G08/Script/Reseq_G/Snakemake_version/Scripts/annovar_stat.py 4_SNP/{sample}/{sample}_final_snp.avinput 4_SNP/{sample}/Total.snp.stat.xls;
/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3 /PERSONALBIO/Work/Genome/G08/Script/Reseq_G/Snakemake_version/Scripts/annovar_stat.py 5_INDEL/{sample}/{sample}_final_indel.avinput 5_INDEL/{sample}/Total.indel.stat.xls;

'''


cnvCommand=\
r'''
mkdir -p 6_CNV
cd 6_CNV/
chrom=$(sort -k 2,2nr ../0_Reference/Genome.fasta.fai|awk 'FNR<51{{print $1}}' | xargs)

/PERSONALBIO/Work/Genome/G05/Soft/CNVnator_v0.3.3/src_50W/cnvnator -root out_{sample}.root -tree ../3_Mapping/realign/{sample}.realigned.bam
#/PERSONALBIO/Work/Genome/G05/Soft/CNVnator_v0.3.3/src_50W/cnvnator -root out_{sample}.root -his 100 -d ../0_Reference/split_Genome/
/PERSONALBIO/Work/Genome/G05/Soft/CNVnator_v0.3.3/src_50W/cnvnator -root out_{sample}.root -his 100 -chrom ${{chrom}} -fasta ../0_Reference/Genome.fasta
/PERSONALBIO/Work/Genome/G05/Soft/CNVnator_v0.3.3/src_50W/cnvnator -root out_{sample}.root -stat 100
/PERSONALBIO/Work/Genome/G05/Soft/CNVnator_v0.3.3/src_50W/cnvnator -root out_{sample}.root -partition 100
/PERSONALBIO/Work/Genome/G05/Soft/CNVnator_v0.3.3/src_50W/cnvnator -root out_{sample}.root -call 100 | awk 'BEGIN{{FS="\t"}}{{if($4<=0.05||$4>=1.8){{print}} }}' | cut -f 1-6 | sed "1i\CNV_Type\tChr_Pos\tLength\tNormalized_readdepth\tT_test\tGaussian_value"  > {sample}.CNV.xls
cut -f 1 {sample}.CNV.xls | sort | uniq -c > {sample}.CNV.stat

/PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/annotateCNV.py {sample}.CNV.xls ../0_Reference/Genome.gff3 ../0_Reference/Annotation.xls {sample}_CNV.annotation.xls



'''



svCommand=\
r'''
mkdir -p 7_SV
cd 7_SV
perl /PERSONALBIO/Publicsoftware/sv/breakdancer2015/lib/breakdancer-maxunstable/bam2cfg.pl  -q 20 -c 4 -g  ../3_Mapping/realign/{sample}.realigned.bam > {sample}.bamcfg
/PERSONALBIO/Publicsoftware/sv/breakdancer2015/bin/breakdancer-max -q 20 -d ./ {sample}.bamcfg > {sample}.ctx
sed -n '5,$p' {sample}.ctx |awk -F "\t" 'FNR==1||$10>5' |cut -f 1-10 > {sample}_final.sv.xls
sed '/^#/d' {sample}_final.sv.xls | cut -f 7 | sort| uniq -c | sed -r 's/^\s+//g' | sed -r 's/\s/\t/g' > {sample}.stat

/PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/annotateSV.py {sample}_final.sv.xls ../0_Reference/Genome.gff3 ../0_Reference/Annotation.xls {sample}_sv.annotation.xls
Rscript /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot.sv.length.r {sample}_final.sv.xls {sample}.sv.length_distribution.png
Rscript /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot.sv.length.r {sample}_final.sv.xls {sample}.sv.length_distribution.png




'''


circosCommand=\
r'''
mkdir -p 8_Circos/{sample}
cd 8_Circos/{sample}


annoType='{annoType}'
awk 'FNR==NR{{a[$1]++}}FNR<NR{{if(a[$1])print}}' ../../0_Reference/chr.list ../../0_Reference/Genome.fasta.fai >Genome.fasta.fai 
if [[ $annoType = "euk" ]];then
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot.circos.py ../../4_SNP/{variantName}/{variantName}.final_snps.vcf ../../5_INDEL/{variantName}/{variantName}.final_indels.vcf ../../0_Reference/Genome.fasta.fai ../../0_Reference/Genome.gff3 ../../0_Reference/chr.list
    sed 's/^#//' ../../7_SV/{sample}_final.sv.xls > final.ctx
    awk '{{print}}END{{print "name1\tname2\tname3\t2\t3\t4";print "blank\tblank\t1:2\t1\t1\t1"}}' ../../6_CNV/{sample}.CNV.xls > final_CNV.xls
    awk 'FNR==NR{{a[$1]++}}FNR<NR{{if(a[$1])print}}' ../../0_Reference/chr.list ../../0_Reference/Genome.fasta.fai >Genome.fasta.fai 
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot.circos.R
fi

if [[ $annoType = "prot" ]];then
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot.circos_bac.py -fa ../../0_Reference/Genome.fasta -chrlist ../../0_Reference/chr.list -depth ../../3_Mapping/plot/{sample}/depth.txt -gff ../../0_Reference/Genome.gff3 -snp ../../4_SNP/{sample}/{sample}.final_snps.vcf -indel ../../5_INDEL/{sample}/{sample}.final_indels.vcf
    /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot.circos_bac.R
fi

/PERSONALBIO/Work/Mg/Mg01/software/ImageMagick/bin/mogrify -density 800,800  -format png circos.pdf

'''


reportCommand=\
r'''

[ -e Report ] && rm -r Report

cut -f 1 map >list
for name in `cat list`;do sh  /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/anno_go_kegg_nr.sh $name;done
/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3 /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/plot_html2.py

perl /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/table_Report.pl map {address} {contractID} {projectID} 

sh /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/cp_result.sh






'''
