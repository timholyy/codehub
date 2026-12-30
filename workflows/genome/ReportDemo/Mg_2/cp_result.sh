[ -e result_tmp ] && rm -r result_tmp
mkdir -p result_tmp/Reference
mkdir -p result_tmp/Report
ln -s `pwd`/0_Reference/Genome.fasta result_tmp/Reference/
ln -s `pwd`/0_Reference/Genome.summary result_tmp/Reference/
ln -s `pwd`/Report/{pictures,report.html,static,table} result_tmp/Report/

cat map |while read name library
do 
mkdir -p result_tmp/${name}/1_RawData/QC;
mkdir -p result_tmp/${name}/2_HQData;
mkdir -p result_tmp/${name}/TDNA;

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

#TDNA
ln -s `pwd`/TDNA/${name}/{1.TDNA_sort.bam,1.TDNA_sort.bam.bai,5.insertion_sort.bam,5.insertion_sort.bam.bai,5.*_insertion.bed} result_tmp/${name}/TDNA/
ln -s `pwd`/TDNA/TDNA.result.xls result_tmp/


done
