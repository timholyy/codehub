mkdir 02_Cleandata
cp Filter/Clean_cutData/*summary* 02_Cleandata/
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/AutoProcess_wlp/Prokaryote/bin/Clean_Map_data_self.pl -i design/Clean_Map_File -O 03_Map/Summary

Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Structure/Vcf_stat/variant_stat.r 07_SNP/result/result.stat.txt  07_SNP/result/
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/protist/geneBodyCoverage.sh 03_Map/MapQC/ geneBodyCoverage
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/protist/geneBodyCoverage.sh 03_Map/MapQC/ saturation
cp ./05_DESeq/DESeq_Results/genomeCircos.p* ./05_DESeq/DESeq/
#perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/genome_circlize/genome_circlize.pl -c cytoband.txt -g GTF2 -chr_list chr_list -o 05_DESeq/DESeq 05_DESeq/DESeq/ReadCount.*

perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i 07_SNP/result/result.stat.txt -o 07_SNP/result/result.stat.xlsx
cp ./08_Rockhopper/TSS_TTS/TSS_TTS.txt ./08_Rockhopper/Operons/TSS_TTS.txt
cp 05_DESeq/tmp_DESeq/DEG_count.txt ./05_DESeq/DESeq/DEG_stat.txt
sed -i 's/Case/Treat/g' 05_DESeq/DESeq/DEG_stat.txt
Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/DEG_stat/DEG_stat.r 05_DESeq/DESeq/DEG_stat.txt 05_DESeq/DESeq
cat Filter/Clean_cutData/*ry|grep -v "^Sample"|cut -f 1-3,12,6,11,13|less >report_tmp/rawdata_info.txt
cat Filter/Clean_cutData/*ry|grep -v "^Sample"|cut -f 1,14,15,26,27|less >report_tmp/cleandata_info.txt
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/txt2xlsx_dir.sh "05_DESeq/Enrichment/*/" "*.xls"
rename xls.xlsx xlsx 05_DESeq/Enrichment/*/*

perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/run_heatmap/run_heatmap.pl -g design/group.txt -fpkm 04_Expression/RPKM.xls -o 05_DESeq/Heatmap/ 05_DESeq/DESeq/ReadCount.*.DESeq.DE_results
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/txt2xlsx_dir.sh 05_DESeq/Heatmap/ "*.txt"
rename txt.xlsx xlsx 05_DESeq/Heatmap/*
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/txt2xlsx_dir.sh 04_Expression/Picture/ "*.txt"
rename txt.xlsx xlsx 04_Expression/Picture/*
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i 04_Expression/Expression.xls -o 04_Expression/Expression.xlsx
#sh 08_Rockhopper/run_tmp0.sh
#/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/ELPH/sources/elph 08_Rockhopper/UTR/up25.fa LEN=6 > 08_Rockhopper/UTR/ELPH.RBS
#sed -n '/Seq.no/,$p' 08_Rockhopper/UTR/ELPH.RBS |awk 'BEGIN{OFS="\t"}{if(NF==7){if($3~/[A-Z]/){$3="-\t"$3}else{$4=$4"\t-"};print $1,$2,$3,$4,$5,$6,$7}else if(NF==8){print $1,$2,$3,$4,$5,$6,$7,$8}else{}}' > 08_Rockhopper/UTR/ELPH_report.txt

ls 05_DESeq/Venn/*venn.pdf|head -1|awk '{print "cp "$0" 05_DESeq/Venn/venn.pdf"}'|sh
ls 05_DESeq/Venn/*venn.png|head -1|awk '{print "cp "$0" 05_DESeq/Venn/venn.png"}'|sh
