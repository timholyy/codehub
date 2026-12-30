
referenceCommand=\
r'''

cd 0_Reference/

if [[ -e reference.finished ]];then
    echo 'using previously prepared reference'
else
    [ -e Genome.dict ] && rm Genome.dict

    java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/picard/picard.jar CreateSequenceDictionary R=Genome.fasta O=Genome.dict;
    samtools faidx Genome.fasta
    perl /PERSONALBIO/work/genome/g04/bin/Reseq/Assembly_stat_evaluation.pl Genome.fasta Genome.summary;
    gff3ToGenePred Genome.gff3 Anno_refGene.txt;
    perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/retrieve_seq_from_fasta.pl --format refGene --seqfile Genome.fasta Anno_refGene.txt --out Anno_refGeneMrna.fa;
    bwa index Genome.fasta
    touch reference.finished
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
[ -e {sample}_PE400_R1_fastqc ] || unzip {sample}_PE400_R1_fastqc.zip
[ -e {sample}_PE400_R2_fastqc ] || unzip {sample}_PE400_R2_fastqc.zip
"""
hqdataCommand=\
r"""
mkdir -p 2_HQData/
fastp -i 1_RawData/{sample}_PE400_R1.fq.gz -o 2_HQData/{sample}_HQ_R1.fq.gz -I  1_RawData/{sample}_PE400_R2.fq.gz -O 2_HQData/{sample}_HQ_R2.fq.gz --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT --length_required=50  -e 20 --n_base_limit 5 -w 10 -j 1_RawData/{sample}.json  -h 1_RawData/{sample}.html  
mkdir -p 1_RawData/QC/
python3 /PERSONALBIO/work/genome/g04/bin/GeneCloud/fastpQC.py 1_RawData/{sample}.json  1_RawData/QC/ 1_RawData/ 2_HQData/
"""
fastqsummaryCommand=\
r'''
cd 1_RawData/
cat {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz | seqtk xuhqc - > {sample}.summary
sed -i 's/prefix/{sample}/g' {sample}.summary
md5sum {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz > {sample}.md5
cd ../2_HQData
cat {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz | seqtk xuhqc - > {sample}.summary
sed -i 's/prefix/{sample}/g' {sample}.summary
md5sum {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz > {sample}.md5
'''

fastqmd5Command=\
r'''
cd 1_RawData/
md5sum {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz > {sample}.md5
cd ../2_HQData
md5sum {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz > {sample}.md5
'''

mappingCommand=\
r'''
mkdir -p 3_Mapping/sorted
cd 3_Mapping/sorted
bwa mem -t 16 -R '@RG\tID:{sample}\tSM:{sample}\tPL:illumina\tLB:PE400\tPU:unit' ../../0_Reference/Genome.fasta ../../2_HQData/{sample}_HQ_R1.fq.gz ../../2_HQData/{sample}_HQ_R2.fq.gz | samtools sort -@ 6 -T {sample} > {sample}.sorted.bam

samtools index -@ 4 -b {sample}.sorted.bam {sample}.sorted.bai

'''

markdupCommand=\
r'''
mkdir -p 3_Mapping/markdup
cd 3_Mapping/markdup
sambamba markdup -t 4 ../sorted/{sample}.sorted.bam {sample}.dedup_reads.bam 

'''

realignCommand=\
r'''
mkdir -p 3_Mapping/realign
cd 3_Mapping/realign
# Realign possible indels
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T RealignerTargetCreator -R ../../0_Reference/Genome.fasta -I ../markdup/{sample}.dedup_reads.bam -o {sample}.intervals 
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T IndelRealigner -targetIntervals {sample}.intervals -R ../../0_Reference/Genome.fasta -I ../markdup/{sample}.dedup_reads.bam -o {sample}.realigned.bam 

'''
realignGBSCommand=\
r'''
mkdir -p 3_Mapping/realign
cd 3_Mapping/realign
# Realign possible indels
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T RealignerTargetCreator -R ../../0_Reference/Genome.fasta -I ../markdup/{sample}.sorted.bam -o {sample}.intervals 
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T IndelRealigner -targetIntervals {sample}.intervals -R ../../0_Reference/Genome.fasta -I ../markdup/{sample}.sorted.bam -o {sample}.realigned.bam 
perl /PERSONALBIO/work/genome/g04/bin/GeneCloud/analysisScript/bam/GBS_Tag_Stat.pl {sample}.realigned.bam {sample}.tag.tsv

'''


mapStatCommand=\
r'''

mkdir -p 3_Mapping/plot/{sample}
cd 3_Mapping/plot/
samtools flagstat ../realign/{sample}.realigned.bam > ../realign/{sample}.mapping_info
perl /PERSONALBIO/work/genome/g04/bin/Reseq/depth_v3.pl -b ../realign/{sample}.realigned.bam -o {sample}


'''

callVariantCommand=\
r'''
mkdir -p 4_SNP/
cd 4_SNP/ 
[ -e bam.list ] || realpath ../3_Mapping/realign/*.realigned.bam > bam.list;

java -jar -Xmx4g /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T UnifiedGenotyper -R ../0_Reference/Genome.fasta -I bam.list -stand_call_conf 30  -nt 8 -glm BOTH -o Total.{chr}.raw_variants.vcf -L ../0_Reference/split_bed/{chr}.bed;


'''

concatCommand=\
r'''
cd 4_SNP/

mkdir -p ../5_INDEL/

realpath Total.*.raw_variants.vcf  > vcf.list


# Call snp
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/picard/picard.jar MergeVcfs I=vcf.list O=Total.raw_variants.vcf R=../0_Reference/Genome.fasta D=../0_Reference/Genome.dict
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T SelectVariants -R ../0_Reference/Genome.fasta -V Total.raw_variants.vcf -selectType SNP -o Total.raw_snps.vcf

java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ../0_Reference/Genome.fasta -V Total.raw_snps.vcf --filterExpression "DP < 4 || DP > 2000 || QD < 2.0 || FS > 60.0 || MQ < 40.0 || HaplotypeScore > 13.0 || MappingQualityRankSum < -12.5 || ReadPosRankSum < -8.0" --filterName "LowQualFilter" -o Total.marked_snps.vcf

grep -vE "(LowQual|/2|/3)" Total.marked_snps.vcf > Total.final_snps.vcf 

# Call indel
[ -e ../5_INDEL ] || mkdir ../5_INDEL
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T SelectVariants -R ../0_Reference/Genome.fasta -V Total.raw_variants.vcf -selectType INDEL -o ../5_INDEL/Total.raw_indels.vcf
cd ../5_INDEL
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ../0_Reference/Genome.fasta -V Total.raw_indels.vcf --filterExpression "DP < 4 ||QD < 2.0 || FS > 200.0 || ReadPosRankSum < -20.0" --filterName "LowQualFilter" -o Total.marked_indels.vcf
# Reseq
grep -vE "(LowQual|/[2-9])" Total.marked_indels.vcf > Total.final_indels.vcf


'''

vcfStatCommand=\
r'''
cd 4_SNP


perl /PERSONALBIO/work/genome/g04/bin/Reseq/SNPInDelStats_total.pl -S Total.final_snps.vcf -N Total -R ../0_Reference/Genome.fasta -O stat;
python3 /PERSONALBIO/work/genome/g04/bin/Evo/hthm_v2.py Total.final_snps.vcf SNP.stat.xls;
        
cd stat;
perl /PERSONALBIO/work/genome/g04/bin/Reseq/grep_chr.pl ../../0_Reference/chr.list ../Total.final_snps.vcf >CMplot.data;
Rscript /PERSONALBIO/work/genome/g04/bin/Reseq/snp_density.R CMplot.data

cd ../../5_INDEL
perl /PERSONALBIO/work/genome/g04/bin/Reseq/SNPInDelStats_total.pl -I Total.final_indels.vcf -N Total -R ../0_Reference/Genome.fasta -O stat;
python3 /PERSONALBIO/work/genome/g04/bin/Evo/hthm_v2.py Total.final_indels.vcf Indel.stat.xls;

'''

annovarCommand=\
r'''


perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/convert2annovar.pl -format vcf4old 4_SNP/Total.final_snps.vcf -out 4_SNP/Total_final_snp.avinput -includeinfo -withzyg;
perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/convert2annovar.pl -format vcf4old 5_INDEL/Total.final_indels.vcf -outfile 5_INDEL/Total_final_indel.avinput -includeinfo -withzyg;

perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/annotate_variation.pl -geneanno --comment -buildver Anno 4_SNP/Total_final_snp.avinput 0_Reference;
perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/annotate_variation.pl -geneanno --comment -buildver Anno 5_INDEL/Total_final_indel.avinput 0_Reference;

samples=$( grep '#CHROM' 5_INDEL/Total.final_indels.vcf | cut -f10- );
cat 5_INDEL/Total_final_indel.avinput.exonic_variant_function | cut --complement -f 1,5,6,7,8,9,10,12,15,16,17 | sed "1i\mutation_type\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 5_INDEL/All.indel.exonic_variant;
cat 4_SNP/Total_final_snp.avinput.exonic_variant_function     | cut --complement -f 1,5,6,7,8,9,10,12,15,16,17 | sed "1i\mutation_type\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 4_SNP/All.snp.exonic_variant
cat 5_INDEL/Total_final_indel.avinput.variant_function        | cut --complement -f 4,5,6,7,8,9,11,14,15,16    | sed "1i\region\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 5_INDEL/All.indel.variant
cat 4_SNP/Total_final_snp.avinput.variant_function            | cut --complement -f 4,5,6,7,8,9,11,14,15,16    | sed "1i\region\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 4_SNP/All.snp.variant



python3 /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/annovar_stat.py 4_SNP/Total_final_snp.avinput 4_SNP/Total.snp.stat.xls;
python3 /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/annovar_stat.py 5_INDEL/Total_final_indel.avinput 5_INDEL/Total.indel.stat.xls;

'''



pcaCommand=\
r'''
mkdir -p 6_PCA
cd 6_PCA


vcftools --vcf ../4_SNP/Total.final_snps.vcf --plink --out PopA
#plink --noweb --file PopA --make-bed --out PopA_bfile 
#gcta64 --bfile PopA_bfile --maf 0.05 --make-grm --out PopA_grm --thread-num 16
#gcta64 --grm PopA_grm --pca 3 --out PopA_pca
#cat ../pop_map | sort -k1,1 > pop_new
#awk '{print $2"\t"$3"\t"$4"\t"$5}' PopA_pca.eigenvec | sort -k1,1 > PopA_pca.eigenvec.new
#join -j 1 PopA_pca.eigenvec.new pop_new | awk 'BEGIN{OFS="\t";print "Sample","PC1","PC2","PC3","Population"}{print $1,$2,$3,$4,$5}' > PCA_data.txt
#Rscript /PERSONALBIO/work/genome/g04/bin/Evo/PCA_plot.R PCA_data.txt PopA_pca.eigenval

plink --file PopA --make-bed --out PopA_bfile --pca --make-grm-bin
cat ../pop_map | sort -k1,1 > pop_new
awk '{print $2"\t"$3"\t"$4"\t"$5}' PopA_bfile.eigenvec | sort -k1,1 > PopA_bfile.eigenvec.new
join -j 1 PopA_bfile.eigenvec.new pop_new | awk 'BEGIN{OFS="\t";print "Sample","PC1","PC2","PC3","Population"}{print $1,$2,$3,$4,$5}' > PCA_data.txt
Rscript /PERSONALBIO/work/genome/g04/bin/Evo/PCA_plot.R PCA_data.txt PopA_bfile.eigenval

'''

treeCommand=\
r'''
mkdir -p 7_Phytree;
cd 7_Phytree;
[ -e Total.final_snps.vcf ] || ln -s ../4_SNP/Total.final_snps.vcf .
python /PERSONALBIO/work/genome/g04/bin/Evo/vcf2phylip.py -i Total.final_snps.vcf -f -p;
FastTreeMP -nt -gtr -gamma < Total.final_snps.min4.fasta > Tree.nwk;

Rscript /PERSONALBIO/work/genome/g04/bin/Evo/tree.R Tree.nwk ../pop_map
'''

structureCommand=\
r'''
mkdir -p 8_Structure;
cd 8_Structure
vcftools --vcf ../4_SNP/Total.final_snps.vcf --plink --out filter
plink --noweb --file filter --geno 0.25 --maf 0.05 --make-bed --out filter
awk 'NR==FNR{a[$1]=$2;next}{print $1,a[$2]}' ../pop_map filter.fam  > pop_map

'''

admixtureCommand=\
r'''
cd 8_Structure
admixture -j8 --cv filter.bed {i} | tee log{i}.out
'''

structureplotCommand=\
r'''
mkdir -p 8_Structure;
cd 8_Structure
grep -h CV log*.out | awk '{match($0,/K=(.*)\): (.*)/,a);print a[1]"\t"a[2]}' | sort -nk1 | sed '1i\\K\tCV_error' > CV_for_plot
mkdir -p Q
mv *.Q Q
Rscript /PERSONALBIO/work/genome/g04/bin/Evo/Admixture_plot.R ./Q pop_map CV_for_plot

'''



diversityCommand=\
r'''
mkdir -p 9_GeneticDiversity 
mkdir -p 10_HaplotypeDiversity 
mkdir -p 11_Fst 

populations -V 4_SNP/Total.final_snps.vcf -M pop_map -t 16 --fstats --min_maf 0.05 -O diversity
cat diversity/*.sumstats_summary.tsv | awk -v FS="\t" -v OFS="\t" '{if($0~/^# All/) exit;else print $1,$3,$9,$12,$15,$18,$21,$24}' > 9_GeneticDiversity/GeneticDiversity.xls
cat diversity/*.hapstats.tsv | awk -v FS="\t" -v OFS="\t" '{if($0!~/^#/) print $2,$5,$6,$7,$11,$14;else if($0~/^# Batch ID/) print $2,$5,$6,$7,$11,$14;else print $0}' > 10_HaplotypeDiversity/HaplotypeDiversity.xls
cp diversity/*.fst_summary.tsv 11_Fst/Fst.xls

cd 11_Fst
Rscript /PERSONALBIO/work/genome/g04/bin/Evo/fst_plot.R

'''

tajimadCommand=\
r'''
mkdir -p 12_TajimaD
cd 12_TajimaD
sh /PERSONALBIO/work/genome/g04/bin/Evo/TajimaD.sh ../4_SNP/Total.final_snps.vcf ../0_Reference/chr.list ../pop_map 
'''


ldCommand=\
r'''
mkdir -p 13_LD
cd 13_LD

awk '{print $1 >> $2".list"}' ../pop_map 
cut -f 2 ../pop_map|uniq|xargs -i PopLDdecay -InVCF ../4_SNP/Total.final_snps.vcf  -OutStat {}.LDdecay -MaxDist 1000 -SubPop {}.list

cut -f 2 ../pop_map|uniq|awk '{print $1".LDdecay.stat.gz\t"$1}' > allLDdecay.list
perl /PERSONALBIO/work/genome/g00/software/biosoftware/PopLDdecay/PopLDdecay-3.42/bin/Plot_MultiPop.pl  -inList  allLDdecay.list  -output LD -bin1 50 -bin2 1000 -break 200


'''

gmatrixCommand=\
r'''
mkdir -p 14_Gmatrix
cd 14_Gmatrix
[ -e filter.map ] || ln -s ../8_Structure/filter.map ./
[ -e filter.ped ] || ln -s ../8_Structure/filter.ped ./
plink --file filter --recode 12 --out filter.12 --threads 4

cat filter.12.ped | cut -d ' ' -f2,7- | awk '{$1=NR; print}' > marker.dat
[ -e map.dat ] && rm map.dat
ln -s filter.12.map map.dat
cp /PERSONALBIO/work/genome/g04/bin/Evo/par.dat ./
/PERSONALBIO/work/genome/g00/software/biosoftware/G-matrix/Ver2/gmatrix par.dat > g.output
cut -d" " -f 1 filter.12.ped > sample.list
Rscript /PERSONALBIO/work/genome/g00/software/biosoftware/G-matrix/Ver2/heatmap_g.R pop.gmat sample.list


'''

ibsCommand=\
r'''
mkdir -p 15_IBS
cd 15_IBS

[ -e filter.map ] || ln -s ../8_Structure/filter.map ./
[ -e filter.ped ] || ln -s ../8_Structure/filter.ped ./
plink --file filter --cluster --distance ibs flat-missing square
Rscript /PERSONALBIO/work/genome/g00/software/biosoftware/G-matrix/Ver2/heatmap_ibs.R plink.mibs plink.mibs.id
'''

treemixCommand=\
r'''
mkdir -p 16_TreeMix
cd 16_TreeMix

populations -V ../4_SNP/Total.final_snps.vcf -M ../pop_map --treemix -O treemix

[ -e treemix/Total.final_snps.treemix.gz ] && rm treemix/Total.final_snps.treemix.gz
sed -i '1d' treemix/Total.final_snps.treemix
gzip treemix/Total.final_snps.treemix

cut -f 2 ../pop_map|sort -u > pop_order

ngroup=$(awk '{if(!a[$2]++)b++}END{print b}'  ../pop_map)

treemix -i treemix/Total.final_snps.treemix.gz treemix/Total.final_snps.treemix.gz -m ${ngroup} -noss -o out${ngroup}

Rscript /PERSONALBIO/work/genome/g04/bin/Evo/treeMix.plot.R ${ngroup}

'''

sweepCommand=\
r'''
mkdir -p 17_Sweep
cd 17_Sweep

awk '{print $1 >> $2".list"}'  ../pop_map 

cut -f 2 ../pop_map|sort -u|xargs -i vcftools --vcf ../4_SNP/Total.final_snps.vcf --out {} --keep {}.list --max-missing 0.001 --recode

cut -f 2 ../pop_map|sort -u|xargs -i vcftools --vcf {}.recode.vcf  --window-pi 20000 --window-pi-step 5000  --out {}.pi.txt

perl -alne '$hash{$F[1]}++;END{@a=sort keys %hash;foreach $x(0..$#a-1){map{print "sh /PERSONALBIO/work/genome/g04/bin/Evo/sweep.sh ",$a[$x]," ",$a[$_]}($x+1..$#a)}}'  ../pop_map  > run.sh

ParaFly -c run.sh -CPU 5 



'''

rohCommand=\
r'''
mkdir 18_ROH
cd 18_ROH
sh /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Evo/ROH.sh ../4_SNP/Total.final_snps.vcf $(awk '{a+=$2}END{print int(a/1000)}' ../0_Reference/Genome.fasta.fai) ../pop_map

'''


reportCommand=\
r'''

[ -e Report ] && rm -r Report

python3 /PERSONALBIO/work/genome/g04/bin/Evo/map_stat.py 3_Mapping

python3 /PERSONALBIO/work/genome/g04/bin/GeneCloud/projectSummary.py

[ -e Report ] && rm -r Report
[ -e upload ] && rm -r upload

python3 /PERSONALBIO/work/genome/g04/bin/Evo/Evo_Report.py -contractID {contractID}  -projectID {projectID} -address {address} -map map






'''