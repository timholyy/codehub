list=$1
pac=$2
cp /PERSONALBIO/work/genome/g00/ReportDemo/BacCompleteGenome_pb_v2/rm_re.sh  .

if [[ $pac == pac ]];then
rm -rf report_stat;python /PERSONALBIO/work/genome/g00/ReportDemo/BacCompleteGenome_pb_v2/report_stat.py project.txt
rm -rf report;python /PERSONALBIO/work/genome/g00/ReportDemo/BacCompleteGenome_pb_v2/report_web.py project.txt report_stat

cd 1_RawData
mkdir pacbio
cd pacbio
ln -s ../../pacbio/{reads_length.pdf,reads_length.png,${list}.summary,${list}.fastq.gz,${list}.bam} .
cd ../..
else

cd 1_RawData
mkdir nanopore
cd nanopore
ln -s ../../nanopore/{reads_length.pdf,reads_length.png,*.summary,*.fastq.gz} .
cd ../..
/PERSONALBIO/Work/Mg/Mg03/software/miniconda2/envs/python3/bin/python3.7  /PERSONALBIO/Work/Mg/ReportDemo/newComplete_genome_bac_ONT/report_stat.py project.txt
/PERSONALBIO/Work/Mg/Mg03/software/miniconda2/envs/python3/bin/python3.7  /PERSONALBIO/Work/Mg/ReportDemo/newComplete_genome_bac_ONT/report_web.py project.txt report_stat


fi

mkdir cunfang
cd cunfang
mv ../annotation/*/6_SubcellularLocations/2_Tmhmm/TMHMM* .
mv ../annotation/chr*/4_FunctionElements/4_Repeats/temp .
mv ../annotation/*/4_FunctionElements/3_CRISPRs/Result_* .

