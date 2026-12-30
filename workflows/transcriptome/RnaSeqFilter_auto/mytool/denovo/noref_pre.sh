mkdir 01_Assembly
cp trinity_out_dir/Trinity.fasta 01_Assembly/
cp trinity_out_dir/inchworm.K25.L25.DS.fa 01_Assembly/
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/New_pipeline/New_pipeline/Assembly/rm_lt100bp.sh 01_Assembly/inchworm.K25.L25.DS.fa > 01_Assembly/Config.fa
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/New_pipeline/New_pipeline/Assembly/Get_Unigene.pl -transcript 01_Assembly/Trinity.fasta -o 01_Assembly/Unigene.fa
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/New_pipeline/New_pipeline/Assembly/Assembly_stat.pl -c 01_Assembly/Config.fa -t 01_Assembly/Trinity.fasta -u 01_Assembly/Unigene.fa -o 01_Assembly
#cp /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/denovo/config.txt ./
