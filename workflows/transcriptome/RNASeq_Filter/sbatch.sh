dir=$1
taskID=$2
lib=$3

if [ $lib = "fengxianjianku" ];then
	cat <<eof
#!/bin/bash
#SBATCH -J ${taskID}
#SBATCH -p Batch1,Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1 
#SBATCH -n 8 
#SBATCH -o %j.o
#SBATCH -e %j.e
#SBATCH -t 2-
#SBATCH --mem 25G


hostname && python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/RNASeq_Filter/auto_process.py -j ${dir}/info.json -o ${dir}/
eof
else
	cat <<eof
#!/bin/bash
#SBATCH -J ${taskID}
#SBATCH -p Batch1,Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1 
#SBATCH -n 8 
#SBATCH -o %j.o
#SBATCH -e %j.e
#SBATCH -t 2-
#SBATCH --mem 25G

hostname && python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/RNASeq_Filter/auto_process.py -j ${dir}//info.json -o ${dir}/
eof
fi

