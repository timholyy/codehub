if [ $# != 3 ] ; then
        echo ""
        echo "USAGE: sh $0 result_dir outdir group"
                echo "USAGE: sh $0 BS_result_dir outdir group.txt"
        echo ""
        exit 1;
fi

result_dir=$1
outdir=$2
group_file=$3

#01_RawData
mkdir -p ${outdir}/Result
mkdir -p ${outdir}/Result/01_RawData/FastQC/  ${outdir}/Result/01_RawData/RawData/
ln -s ${result_dir}/01_RawData/RawData/*.fastq.gz*  ${outdir}/Result/01_RawData/RawData/

for i in ` less ${group_file}|cut -f2|awk '{print $1"_R1_fastqc\n"$1"_R2_fastqc"}'|xargs`;do mkdir  ${outdir}/Result/01_RawData/FastQC/${i};cp ${result_dir}/01_RawData/FastQC/${i}/Images/per_base_quality.png ${outdir}/Result/01_RawData/FastQC/${i};cp ${result_dir}/01_RawData/FastQC/${i}/Images/per_base_sequence_content.png ${outdir}/Result/01_RawData/FastQC/${i};cp ${result_dir}/01_RawData/FastQC/${i}/Images/per_sequence_gc_content.png ${outdir}/Result/01_RawData/FastQC/${i};cp ${result_dir}/01_RawData/FastQC/${i}/Images/per_sequence_quality.png  ${outdir}/Result/01_RawData/FastQC/${i};done

#02_Map
mkdir -p ${outdir}/Result/02_Map/Coverage ${outdir}/Result/02_Map/Map
ln -s ${result_dir}/02_Map/Deduplicate/*deduplicated.bam ${outdir}/Result/02_Map/Map

write_excel.pl -i  ${result_dir}/02_Map/bismark.stat.xls  -o ${outdir}/Result/02_Map/bismark.stat.xlsx

mkdir -p ${outdir}/Result/02_Map/Coverage/genome
cp ${result_dir}/02_Map/Coverage/genome/*pdf ${outdir}/Result/02_Map/Coverage/genome
cp -r ${result_dir}/02_Map/Coverage/cytosine/ ${outdir}/Result/02_Map/Coverage/ && rm -f ${outdir}/Result/02_Map/Coverage/cytosine/*/*depth ${outdir}/Result/02_Map/Coverage/cytosine/*/Rplots.pdf

#03_Methylation
mkdir -p ${outdir}/Result/03_Methylation/Circos ${outdir}/Result/03_Methylation/Meth_extractor ${outdir}/Result/03_Methylation/Sample_Correlation ${outdir}/Result/03_Methylation/Sample_Plot

cp ${result_dir}/04_Sample_methylation_analysis/circos/circos.png ${result_dir}/04_Sample_methylation_analysis/circos/circos.svg ${outdir}/Result/03_Methylation/Circos/
for i in  ` less ${group_file}|cut -f2|xargs`; do mkdir ${outdir}/Result/03_Methylation/Sample_Plot/${i}; cp   ${result_dir}/04_Sample_methylation_analysis/chrMethylation/${i}/*pdf ${outdir}/Result/03_Methylation/Sample_Plot/${i}/ ; cp ${result_dir}/04_Sample_methylation_analysis/area/${i}.gene_region_methylation.pdf ${outdir}/Result/03_Methylation/Sample_Plot/${i};done

ln -s ${result_dir}/03_Methylation/Sorted/* ${outdir}/Result/03_Methylation/Meth_extractor
cp ${result_dir}/03_Methylation/Methylation_Extractor/*/*_clean_R1_bismark_bt2_pe.deduplicated.M-bias_R*.png ${outdir}/Result/03_Methylation/Meth_extractor/

cp ${result_dir}/04_Sample_methylation_analysis/correlation/*pdf ${outdir}/Result/03_Methylation/Sample_Correlation

#04_DMR
mkdir   ${outdir}/Result/04_DMRs 
mkdir -p ${outdir}/Result/04_DMRs/DMR_anno_gene  ${outdir}/Result/04_DMRs/DMR_plot  ${outdir}/Result/04_DMRs/DMR_result 
cp ${result_dir}/05_DMR_Analysis/DMR_result/*_vs_*.DSS.result.txt ${outdir}/Result/04_DMRs/DMR_result/
cp ${result_dir}/05_DMR_Analysis/DMR_result/*.pdf ${outdir}/Result/04_DMRs/DMR_plot/
mkdir ${outdir}/Result/04_DMRs/DMR_anno_gene/gene ${outdir}/Result/04_DMRs/DMR_anno_gene/promote
cp ${result_dir}/05_DMR_Analysis/DMR_promoter/*.DSS.result.txt ${outdir}/Result/04_DMRs/DMR_anno_gene/promote/
 cp ${result_dir}/05_DMR_Analysis/DMR_gene/*.DSS.result.txt ${outdir}/Result/04_DMRs/DMR_anno_gene/gene/

#Enrichment
cp -r ${result_dir}/06_Enrichment_gene ${outdir}/Result/05_Enrichment_gene
cp -r ${result_dir}/06_Enrichment_promoter ${outdir}/Result/05_Enrichment_promoter
rm -rf  ${outdir}/Result/05_Enrichment_promoter/*/TMP  ${outdir}/Result/05_Enrichment_gene/*/TMP

#pdf convert png
find ${outdir}/Result/ -name '*.pdf' -type f |egrep -v "05_Enrichment_gene|05_Enrichment_promoter" |sed 's/.pdf$//'|xargs -i -P 20 convert {}.pdf -append -flatten {}.png
find ${result_dir}/0[2345]* -name '*.pdf' -type f|sed 's/.pdf$//'|xargs -i -P 20 convert {}.pdf -append -flatten {}.png
#for i in `find ${outdir}/Result/ -name '*.pdf' -type f | xargs -i ls -l {} |awk '{print $9}'|egrep -v "05_Enrichment_gene|05_Enrichment_promoter" |sed 's/.pdf$//'`;do  convert ${i}.pdf -append -flatten ${i}.png;done
#for i in `find ${result_dir}/0[2345]* -name '*.pdf' -type f | xargs -i ls -l {} |awk '{print $9}' |sed 's/.pdf$//'`;do  convert ${i}.pdf -append -flatten ${i}.png;done
