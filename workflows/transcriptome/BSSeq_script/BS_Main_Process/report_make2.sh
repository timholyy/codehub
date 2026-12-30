if [ $# != 3 ] ; then
        echo ""
        echo "USAGE: sh $0 result_dir outdir sample"
                echo "USAGE: sh $0 result_dir outdir  ${sample}"
        echo ""
        exit 1;
fi

result_dir=$1
outdir=$2
sample=$3

cp -r /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/report_md/report  ${outdir}/report
cp ${result_dir}/01_RawData/Stat/raw_data.txt ${outdir}/report/table/raw_data.txt
cp ${result_dir}/01_RawData/Stat/clean_data.txt ${outdir}/report/table/clean_data.txt

#FastQC
cp ${result_dir}/01_RawData/FastQC/${sample}_R1_fastqc/Images/per_base_quality.png ${outdir}/report/picture
cp ${result_dir}/01_RawData/FastQC/${sample}_R1_fastqc/Images/per_base_sequence_content.png ${outdir}/report/picture
cp ${result_dir}/01_RawData/FastQC/${sample}_R1_fastqc/Images/per_sequence_gc_content.png ${outdir}/report/picture
cp ${result_dir}/01_RawData/FastQC/${sample}_R1_fastqc/Images/per_sequence_quality.png ${outdir}/report/picture

#结果文件
less ${result_dir}/01_RawData/bs_conversion_rate.xls|cut -f1,3 > ${outdir}/report/table/bs_conversion_rate.xls
cp ${result_dir}/02_Map/bismark.stat.xls ${outdir}/report/table/
cp ${result_dir}/02_Map/Coverage/genome/coverage.statistic.txt ${outdir}/report/table/
cp ${result_dir}/02_Map/Coverage/genome/Sequencing_Depth_distribution.png  ${outdir}/report/picture/
cp ${result_dir}/02_Map/Coverage/genome/Sequencing_Depth_Cumulative.png  ${outdir}/report/picture/

cp ${result_dir}/02_Map/Coverage/cytosine/${sample}/*png  ${outdir}/report/picture/ 
cp  ${result_dir}/02_Map/Map/meth_stat  ${outdir}/report/table/meth_stat.txt

less  ${result_dir}/02_Map/Map/meth_stat|sed '1i Sample\tTotal Cytosine\tCpG\tCHG\tCHH\tUnknown context' > ${outdir}/report/table/meth_stat.txt
less ${result_dir}/03_Methylation/Sorted/${sample}_sorted.cx.txt|head |sed '1i Chr\tPositon\tstrand\tCount methylated\tCount unmethylated\tC-context\ttrinucleotide context' >  ${outdir}/report/table/CX_report.txt


cp  ${result_dir}/03_Methylation/Methylation_Extractor/${sample}/${sample}_clean_R1_bismark_bt2_pe.deduplicated.M-bias_R1.png ${outdir}/report/picture/bismark_bt2_pe.deduplicated.M-bias_R1.png
cp  ${result_dir}/03_Methylation/Methylation_Extractor/${sample}/${sample}_clean_R1_bismark_bt2_pe.deduplicated.M-bias_R2.png ${outdir}/report/picture/bismark_bt2_pe.deduplicated.M-bias_R2.png

cp ${result_dir}/04_Sample_methylation_analysis/chrMethylation/${sample}/CX_proportion_per_chrom.png ${outdir}/report/picture/
cp ${result_dir}/04_Sample_methylation_analysis/chrMethylation/${sample}/CX_methlevel_per_chrom.png ${outdir}/report/picture/
cp ${result_dir}/04_Sample_methylation_analysis/area/${sample}.gene_region_methylation.png ${outdir}/report/picture/gene_region_methylation.png
cp ${result_dir}/04_Sample_methylation_analysis/circos/circos.png ${outdir}/report/picture/

cp ${result_dir}/04_Sample_methylation_analysis/correlation/*.png  ${outdir}/report/picture/
cp ${result_dir}/report_tmp/library_info.txt ${outdir}/report/table
cp ${result_dir}/report_tmp/project.txt ${outdir}/report/table
cd ${outdir}/report && python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/report_md/md2html.py /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/report_md/WGBS2.md  > report.html
