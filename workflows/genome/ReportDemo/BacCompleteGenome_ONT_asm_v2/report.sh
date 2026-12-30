cp ~/jiangjj/03Complete_Genome/1_bin/report/nano/nano_assembly_new/rm_nano.sh .
cd 1_RawData
mkdir nanopore
cd nanopore
ln -s ../../nanopore/{reads_length.pdf,reads_length.png,*.summary,*.fastq.gz} .
cd ../..
/PERSONALBIO/Work/Mg/Mg03/software/miniconda2/envs/python3/bin/python3.7  ~/jiangjj/03Complete_Genome/1_bin/report/nano/nano_assembly_new/report_stat.py project.txt
/PERSONALBIO/Work/Mg/Mg03/software/miniconda2/envs/python3/bin/python3.7  ~/jiangjj/03Complete_Genome/1_bin/report/nano/nano_assembly_new/report_web.py project.txt report_stat

