sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/protist/geneBodyCoverage.sh 03_Map/MapQC/ geneBodyCoverage
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/protist/geneBodyCoverage.sh 03_Map/MapQC/ saturation
cp 03_Map/MapQC/*geneBodyCoverage.curves.png Results/03_Map/GeneCoverage/
cp 03_Map/MapQC/*saturation.png Results/03_Map/Saturation/

cp 05_DESeq/V_MA/*.png Results/05_DESeq/V_MA/
cp -r 05_DESeq/DESeq_Results/genomeCircos* Results/05_DESeq/DESeq/
cp 05_DESeq/Heatmap/*.png Results/05_DESeq/Heatmap/
rm Results/05_DESeq/Heatmap/*name*

Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Structure/Vcf_stat/variant_stat.r 07_SNP/result/result.stat.txt  07_SNP/result/
cp 07_SNP/result/*.png Results/06_Structure/SNP/
