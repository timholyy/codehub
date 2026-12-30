indir=$1
outdir=$2
tmpdir=$3

## tongwh script
cat $indir/02_Filter/Clean_cutData/*.summary|sed -n 'n;p'|awk '{print $1"\t"$2"\t"$3"\t"$12"\t"$6"\t"$11"\t"$13}' > $outdir/1_rawDataQC/1.1_rawSummary/rawdata_info.xls
cat $indir/02_Filter/Clean_cutData/*.summary|sed -n 'n;p'|cut -f 1,14,15,26,27 > $outdir/1_rawDataQC/1.2_cleanSummary/cleandata_info.xls 
cat $indir/config/raw_fastq.txt|awk '{print $1}' > $indir/config/sample

mkdir -p $indir/02_Filter/pre_json
for s in `cat $indir/config/sample`; do
    sed -n '/>>Per base sequence quality/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $indir/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_quality
    sed -n '/>>Per base sequence quality/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $indir/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_quality
    cat $indir/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_quality $1/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_quality > $indir/02_Filter/pre_json/${s}_Per_base_sequence_quality

    sed -n '/>>Per base sequence content/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $indir/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_content
    sed -n '/>>Per base sequence content/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $indir/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_content
    cat $indir/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_content $indir/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_content > $indir/02_Filter/pre_json/${s}_Per_base_sequence_content

    sed -n '/>>Per sequence quality scores/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $indir/02_Filter/FastQC/${s}_R1_fastqc/Per_sequence_quality_scores
    sed -n '/>>Per sequence quality scores/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $indir/02_Filter/FastQC/${s}_R2_fastqc/Per_sequence_quality_scores
    cat $indir/02_Filter/FastQC/${s}_R1_fastqc/Per_sequence_quality_scores $indir/02_Filter/FastQC/${s}_R2_fastqc/Per_sequence_quality_scores > $indir/02_Filter/pre_json/${s}_Per_sequence_quality_scores
done

echo -e "indir <- \"$indir/05_Expression\"\noutdir <- \"$outdir/4_expression/4.5_correlation/example/output/\"\nexp <- \"fpkm\"\nmap <- \"map.tsv\"\nscale <- \"none\"\nclustering_distance <- \"euclidean\"\nclustering_method \<- \"average\"\ncor_method \<- \"pearson\" " >$tmpdir/4.5_correlation_default_conf

echo -e "indir <- \"$indir/05_Expression/\"\noutdir <- \"$outdir/5_diffExp/5.4_heatmap/example/output/\"\nmap <- \"map.tsv\"\nexp <- \"fpkm\"\ndIn <- \"$2/5_diffExp/5.2_diffStats/example/output/\"\nscale <- \"row\"\ngroup <- \"F\"\nclustering_distance_rows <- \"euclidean\"\nclustering_distance_cols <- \"euclidean\"\nclustering_method_rows <- \"average\"\nclustering_method_cols <- \"average\"" > $tmpdir/5.4_heatmap_analysis.conf


## shenlk script
cat ${indir}/config/mRNA_group.txt |awk '{FS=OFS="\t"}{print $2,$2,$1}' |sed '1i SampleID\tSampleName\tdefault' > ${indir}/config/map.tsv

awk '{for(i=1;i<=NF;i=i+1){a[NR,i]=$i}}END{for(j=1;j<=NF;j++){str=a[1,j];for(i=2;i<=NR;i++){str=str"\t"a[i,j]}print str}}' ${indir}/05_Expression/geneBiotype.stat.txt > ${outdir}/4_expression/4.3_geneBiotypeStat/geneBiotype.stat.xls

cat ${indir}/08_Structure/SNP/result.stat.txt| sed -n '1,/^$/p'|sed '/^$/d' |sed -n '2,$p' > ${indir}/08_Structure/SNP/snp.stat.txt
cat ${indir}/08_Structure/SNP/result.stat.txt| sed -n '/Indel/,/^$/p'|sed '$d'|sed -n '2,$p' > ${indir}/08_Structure/SNP/indel.stat.txt
cat ${indir}/08_Structure/SNP/result.stat.txt| sed -n '/Genetype/,$p' > ${indir}/08_Structure/SNP/variantionStat.xls

## luoyj script
cp $indir/06_DEG/DESeq/*DE_results $outdir/5_diffExp/5.1_diffExp/
rename 'DE_results' 'DE_results.xls' $outdir/5_diffExp/5.1_diffExp/*DE_results

head="Chr\tSource\tFeature\tStart\tEnd\tScore\tStand\tFrame\tAttribute"
#cp $indir/08_Structure/Transcript/*gtf ./ && rm merged.gtf && tar -zcf all.gtf.gz 

cp $indir/08_Structure/UTR/UTR_result $outdir/7_structure/7.3_UTR/UTR_result.xls

ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/A3SS.txt $outdir/7_structure/7.4_diffAS/{}.A3SS.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/A5SS.txt $outdir/7_structure/7.4_diffAS/{}.A5SS.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/MXE.txt $outdir/7_structure/7.4_diffAS/{}.MXE.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/RI.txt $outdir/7_structure/7.4_diffAS/{}.RI.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/SE.txt $outdir/7_structure/7.4_diffAS/{}.SE.xls
ls $indir/08_Structure/diffAS/|grep '_vs_'|xargs -i cp $indir/08_Structure/diffAS/{}/summary.txt $outdir/7_structure/7.4_diffAS/{}.summary.txt

