[ -e result_tmp ] && rm -r result_tmp
mkdir -p result_tmp/Reference
mkdir -p result_tmp/Report
[ -e  0_Reference/Genome.fasta.gz ] || gzip -c 0_Reference/Genome.fasta > 0_Reference/Genome.fasta.gz;
[ -e  0_Reference/Genome.gff3.gz  ] || gzip -c 0_Reference/Genome.gff3 >  0_Reference/Genome.gff3.gz;
ln -s `pwd`/0_Reference/{Genome.fasta.gz,Genome.gff3.gz,Genome.summary,GO_summary.xls,GO.xls,KEGG.summary.xls,KEGG.xls,NR.xls,Annotation.xls} result_tmp/Reference/
ln -s `pwd`/Report/{pictures,report.html,static,table} result_tmp/Report/

mkdir -p result_tmp/4_SNP/1_Detection/stat_result;
mkdir -p result_tmp/4_SNP/2_Annotation;
mkdir -p result_tmp/5_InDel/1_Detection/stat_result;
mkdir -p result_tmp/5_InDel/2_Annotation;
#4
[ -e 4_SNP/Total/Total.final_snps.vcf.gz ] || gzip -c  4_SNP/Total/Total.final_snps.vcf >  4_SNP/Total/Total.final_snps.vcf.gz

ln -s `pwd`/4_SNP/Total/Total.final_snps.vcf.gz result_tmp/4_SNP/1_Detection/
ln -s `pwd`/4_SNP/Total/Total.p2.html result_tmp/4_SNP/1_Detection/stat_result/Total.snp.stat.pie.html
ln -s `pwd`/4_SNP/Total/stat/Table7_SNP_stat result_tmp/4_SNP/1_Detection/stat_result/Total.snp.stat.txt
ln -s `pwd`/4_SNP/Total/stat/SNP_frequency_Total.png result_tmp/4_SNP/1_Detection/stat_result/Total.SNP_frequency.png
ln -s `pwd`/4_SNP/Total/stat/SNP_frequency_Total.pdf result_tmp/4_SNP/1_Detection/stat_result/Total.SNP_frequency.pdf
ln -s `pwd`/4_SNP/Total/stat/Total.position_pref_SNP.png result_tmp/4_SNP/1_Detection/stat_result/Total.position_pref_SNP.png
ln -s `pwd`/4_SNP/Total/stat/Total.position_pref_SNP.pdf result_tmp/4_SNP/1_Detection/stat_result/Total.position_pref_SNP.pdf
ln -s `pwd`/4_SNP/Total/stat/SNP-Density.Col1.Col0.jpg result_tmp/4_SNP/1_Detection/stat_result/Total.distribution.png
ln -s `pwd`/4_SNP/Total/stat/SNP-Density.Col1.Col0.pdf result_tmp/4_SNP/1_Detection/stat_result/Total.distribution.pdf

ln -s `pwd`/4_SNP/Total/GO.pdf result_tmp/4_SNP/2_Annotation/Total.GO.pdf 
ln -s `pwd`/4_SNP/Total/GO.png result_tmp/4_SNP/2_Annotation/Total.GO.png 
ln -s `pwd`/4_SNP/Total/KEGG.pdf result_tmp/4_SNP/2_Annotation/Total.KEGG.pdf 
ln -s `pwd`/4_SNP/Total/kegg.txt result_tmp/4_SNP/2_Annotation/Total.KEGG.txt
ln -s `pwd`/4_SNP/Total/KEGG.png result_tmp/4_SNP/2_Annotation/Total.KEGG.png
ln -s `pwd`/4_SNP/Total/Total.p3.html result_tmp/4_SNP/2_Annotation/Total.snp.annova.pie.html
ln -s `pwd`/4_SNP/Total/Total.snp.stat.xls result_tmp/4_SNP/2_Annotation/Total.snp.Annovar_stats.txt


ln -s `pwd`/4_SNP/Total/Total.snp.exonic_function_annotation.xlsx result_tmp/4_SNP/2_Annotation/Total.snp.exonic_function_annotation.xlsx

[ -e 4_SNP/Total/All.snp.variant.gz ] || gzip -c 4_SNP/Total/All.snp.variant >  4_SNP/Total/All.snp.variant.gz
ln -s `pwd`/4_SNP/Total/All.snp.variant.gz result_tmp/4_SNP/2_Annotation/Total.snp.variant_function.xls.gz

[ -e 4_SNP/Total/All.snp.exonic_variant.xls.gz ] || gzip -c 4_SNP/Total/All.snp.exonic_variant.xls >  4_SNP/Total/All.snp.exonic_variant.xls.gz
ln -s `pwd`/4_SNP/Total/All.snp.exonic_variant.xls.gz result_tmp/4_SNP/2_Annotation/Total.snp.exonic_function_annotation.xls.gz


#5
[ -e 5_INDEL/Total/Total.final_indels.vcf.gz ] || gzip -c 5_INDEL/Total/Total.final_indels.vcf  > 5_INDEL/Total/Total.final_Indels.vcf.gz 
ln -s `pwd`/5_INDEL/Total/Total.final_Indels.vcf.gz result_tmp/5_InDel/1_Detection/
ln -s `pwd`/5_INDEL/Total/Total.p4.html result_tmp/5_InDel/1_Detection/stat_result/Total.Indel.stat.pie.html
ln -s `pwd`/5_INDEL/Total/stat/Table9_InDel_stats result_tmp/5_InDel/1_Detection/stat_result/Total.Indel_stats.txt
ln -s `pwd`/5_INDEL/Total/stat/Indel_Length_Total.png result_tmp/5_InDel/1_Detection/stat_result/Total.Indel.Length.png
ln -s `pwd`/5_INDEL/Total/stat/Indel_Length_Total.pdf result_tmp/5_InDel/1_Detection/stat_result/Total.Indel.Length.pdf


ln -s `pwd`/5_INDEL/Total/GO.pdf result_tmp/5_InDel/2_Annotation/Total.GO.pdf 
ln -s `pwd`/5_INDEL/Total/GO.png result_tmp/5_InDel/2_Annotation/Total.GO.png 
ln -s `pwd`/5_INDEL/Total/KEGG.pdf result_tmp/5_InDel/2_Annotation/Total.KEGG.pdf 
ln -s `pwd`/5_INDEL/Total/KEGG.png result_tmp/5_InDel/2_Annotation/Total.KEGG.png
ln -s `pwd`/5_INDEL/Total/kegg.txt result_tmp/5_InDel/2_Annotation/Total.KEGG.txt
ln -s `pwd`/5_INDEL/Total/Total.p3.html result_tmp/5_InDel/2_Annotation/Total.Indel.annova.pie.html
ln -s `pwd`/5_INDEL/Total/Total.indel.stat.xls result_tmp/5_InDel/2_Annotation/Total.Indel.Annovar_stats.txt


ln -s `pwd`/5_INDEL/Total/Total.indel.exonic_function_annotation.xlsx result_tmp/5_InDel/2_Annotation/Total.indel.exonic_function_annotation.xlsx

[ -e 5_INDEL/Total/All.indel.variant_function.xls.gz ] || gzip -c `pwd`/5_INDEL/Total/All.indel.variant > 5_INDEL/Total/All.indel.variant.xls.gz  
ln -s `pwd`/5_INDEL/Total/All.indel.variant.xls.gz  result_tmp/5_InDel/2_Annotation/Total.indel.variant.xls.gz

[ -e 5_INDEL/Total/All.indel.exonic_variant.xls.gz ] || gzip -c `pwd`/5_INDEL/Total/All.indel.exonic_variant.xls > 5_INDEL/Total/All.indel.exonic_variant.xls.gz  
ln -s `pwd`/5_INDEL/Total/All.indel.exonic_variant.xls.gz  result_tmp/5_InDel/2_Annotation/Total.indel.exonic_function_annotation.xls.gz




cat map |while read name library
do 
mkdir -p result_tmp/${name}/1_RawData/QC;
mkdir -p result_tmp/${name}/2_HQData;
mkdir -p result_tmp/${name}/3_Mapping/1_Bam;
mkdir -p result_tmp/${name}/3_Mapping/2_Stat;
mkdir -p result_tmp/${name}/6_CNV;
mkdir -p result_tmp/${name}/7_SV;
mkdir -p result_tmp/${name}/8_Circos;

#1
ln -s `pwd`/1_RawData/${name}_PE400_R*.fq.gz result_tmp/${name}/1_RawData/
ln -s `pwd`/1_RawData/${name}.md5 result_tmp/${name}/1_RawData/
ln -s `pwd`/1_RawData/${name}.summary result_tmp/${name}/1_RawData/
#ln -s `pwd`/1_RawData/fastQC/${name}_* result_tmp/${name}/1_RawData/fastQC
ln -s `pwd`/1_RawData/QC/${name}* result_tmp/${name}/1_RawData/QC
#2
ln -s `pwd`/2_HQData/${name}_HQ_R*.fq.gz result_tmp/${name}/2_HQData/
ln -s `pwd`/2_HQData/${name}.md5 result_tmp/${name}/2_HQData/
ln -s `pwd`/2_HQData/${name}.summary result_tmp/${name}/2_HQData/

#3
ln -s `pwd`/3_Mapping/realign/${name}.realigned.ba* result_tmp/${name}/3_Mapping/1_Bam
ln -s `pwd`/3_Mapping/realign/${name}.mapping_info result_tmp/${name}/3_Mapping/2_Stat
ln -s `pwd`/3_Mapping/plot/${name}/{histPlot.png,histPlot.pdf,DepthPlot.png,DepthPlot.pdf,cumuPlot.png,cumuPlot.pdf} result_tmp/${name}/3_Mapping/2_Stat
ln -s `pwd`/3_Mapping/plot/${name}/${name}_Depth.png result_tmp/${name}/3_Mapping/2_Stat/${name}.Depth.png
ln -s `pwd`/3_Mapping/plot/${name}/${name}_Depth.pdf result_tmp/${name}/3_Mapping/2_Stat/${name}.Depth.pdf
cat `pwd`/3_Mapping/Depth.stat.xls  |awk -va=${name} '{if ($1 == "Sample" || $1 == a){print $0}}' >result_tmp/${name}/3_Mapping/2_Stat/Depth.stat.xls
cat `pwd`/3_Mapping/Mapping.stat.xls |awk -va=${name} '{if ($1 == "Sample" || $1 == a){print $0}}'>result_tmp/${name}/3_Mapping/2_Stat/Mapping.stat.xls

#6
ln -s `pwd`/6_CNV/${name}.CNV.xls  result_tmp/${name}/6_CNV/${name}.cnv.xls
ln -s `pwd`/6_CNV/${name}.CNV.stat result_tmp/${name}/6_CNV/${name}.cnv.stat
ln -s `pwd`/6_CNV/${name}.cnv.annotation.xlsx result_tmp/${name}/6_CNV/${name}.cnv.annotation.xlsx
[ -e 6_CNV/${name}.cnv.annotation.xls.gz ] || gzip -c `pwd`/6_CNV/${name}_CNV.annotation.xls > 6_CNV/${name}.cnv.annotation.xls.gz  
ln -s `pwd`/6_CNV/${name}.cnv.annotation.xls.gz  result_tmp/${name}/6_CNV/${name}.cnv.annotation.xls.gz

#7
ln -s `pwd`/7_SV/${name}_final.sv.xls  result_tmp/${name}/7_SV/${name}.final.sv.xls
ln -s `pwd`/7_SV/${name}.stat  result_tmp/${name}/7_SV/
ln -s `pwd`/7_SV/${name}.sv.annotation.xlsx  result_tmp/${name}/7_SV/${name}.sv.annotation.xlsx
[ -e 7_SV/${name}.sv.annotation.xls.gz ] || gzip -c `pwd`/7_SV/${name}_sv.annotation.xls > 7_SV/${name}.sv.annotation.xls.gz  
ln -s `pwd`/7_SV/${name}.sv.annotation.xls.gz  result_tmp/${name}/7_SV/${name}.sv.annotation.xls.gz
ln -s `pwd`/7_SV/${name}.sv.length_distribution.png   result_tmp/${name}/7_SV/${name}.sv.length.distribution.png

#8
ln -s `pwd`/8_Circos/${name}/circos.pdf result_tmp/${name}/8_Circos/${name}.circos.pdf
ln -s `pwd`/8_Circos/${name}/circos.png result_tmp/${name}/8_Circos/${name}.circos.png

done
