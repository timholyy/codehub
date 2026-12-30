mv report_tmp/library_info.txt report_tmp/RNASeq_library_info.txt
mv report_tmp Tables

#rename 'UpSet' 'DEG_Upset' 04_DEG/UpSet.p*
#rename 'DEG_stat' 'DEG_stat.barplot' 04_DEG/DEG_stat.p*
#rename 'UpSet' 'allsample.Upset' 03_Expression/picture/UpSet*
#rename 'heatmap_cluster_plots' 'Cluster.plot' 08_Heatmap/heatmap_cluster_plots.p*
#rename 'network' 'PPI.network' 10_PPI/*network.txt
#rename 'network' 'PPI' 10_PPI/*network.p*
#rename 'attributes' 'PPI.attributes' 10_PPI/*attributes.txt

rename heatmap all 08_Heatmap/heatmap.[ph]*

perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/report/conventional_report/conventional_report.pl -v RNASeq_noref_variable_cfg.ini -type RNASeq_noref
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/report/report_common_handle/report_common_handle.pl -v RNASeq_noref_variable_cfg.ini -r /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/report/conventional_report/report_src/noref

cp /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/project/Tnj201909045/TPL201909766/analysis/report/static/icon/图片* report/static/icon/
cp /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/project/Tnj201909045/TPL201909766/analysis/report/static/icon/DAG_exam.png report/static/icon/
mkdir report/result/Structure/ORF/
cp 07_Structure/ORF/Unigene.fa.transdecoder.[cgp]* report/result/Structure/ORF/
rm report/result/Structure/ORF/*fa.gz

mkdir  report/result/RNASeq_Pretreat/Rawdata