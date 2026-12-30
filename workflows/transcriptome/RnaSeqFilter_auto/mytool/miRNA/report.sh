#sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/miRNA/mirna_target_enrichment.sh $1 $2 $3
#sh 09_DESeq/target/Enrichment.sh
#awk -F "\t" 'NR==FNR{if(NR==1){print $0}else{a[$1]=$0}}NR!=FNR{if(a[$1]){print a[$1]}}' Annotation.xls 09_DESeq/target/gene/NC_vs_CP |less -S>09_DESeq/target/Enrichment/gene.xls

ls 09_DESeq/target/gene|perl -lane 'print "awk -F \"\\t\" \"NR==FNR{if(NR==1){print \$0}else{a[\$1]=\$0}}NR!=FNR{if(a[\$1]){print a[\$1]}}\" $1 09_DESeq/target/gene/$_ > 09_DESeq/target/Enrichment/$_/gene.xls && perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i 09_DESeq/target/Enrichment/$_/gene.xls -o 09_DESeq/target/Enrichment/$_/gene.xlsx "'|tr "\"NR" "'NR"|sh

awk '{print $2"\t"$1"\t"$1}' design/group.txt >t
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/Tnj201902005/TPL201903220/sRNA_venn_pre_wlp.pl 03_smallRNASeq/ t all
sh 03_smallRNASeq/venn_plot.sh

perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/miRNA/sRNA_summary.pl 03_smallRNASeq/reads_collapsed.fa design/ncRNA_file 08_summary

cp 09_DESeq/tmp_DESeq/DEG_count.txt 09_DESeq/DESeq/
Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/DEG_stat.r 09_DESeq/DESeq/DEG_count.txt 09_DESeq/DESeq/
rename DEG_stat DEG_stat.barplot 09_DESeq/DESeq/*

mv 07_novo/mireap_out/mireap*aln 07_novo/mireap_out/mireap.aln
mv 07_novo/mireap_out/mireap*gff 07_novo/mireap_out/mireap.gff

cp 09_DESeq/tmp_DESeq/DEG_count.txt 09_DESeq/
cp 09_DESeq/tmp_DESeq/*.list 09_DESeq/DESeq/
rename .list .xls 09_DESeq/DESeq/*

rename DOWN.xls Down.xls 09_DESeq/DESeq/*
rename UP.xls Up.xls 09_DESeq/DESeq/*

sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/miRNA/target_summary.sh 09_DESeq/target/miRNA_mRNA/miRNA_target.txt.gz 09_DESeq/target/
#sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/miRNA/mirna_target.sh 09_DESeq/tmp_DESeq/ $1
#sh 09_DESeq/target/miRNA_target.sh

#cd 09_DESeq/tmp_DESeq/
#Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/venn_list/venn_list.r C_vs_P.list C_vs_PS.list P_vs_PS.list 09_DESeq/Venn

#cp 09_DESeq/Venn/*venn.png 09_DESeq/Venn/venn.png
#cp 09_DESeq/Venn/*venn.pdf 09_DESeq/Venn/venn.pdf
#rename UpSet DEG_Upset 09_DESeq/Venn/*
