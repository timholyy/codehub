dir=$1
taskID=$2
project_type=$3
species=$4

if [ $project_type = "Ref" ];then
	cat <<eof
#!/bin/bash
#SBATCH -J ${taskID}
#SBATCH -p Batch2
#SBATCH -N 1 
#SBATCH -n 6 
#SBATCH -o %j.o
#SBATCH -e %j.e


hostname && python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/Ref_NoRef_auto/Ref/project_info_process5.py  -j ${dir}/${taskid}.json -x ${dir}/{taskid}fujian.xlsx -o ${dir}/ -s ${species}
/PERSONALBIO/work/transcriptome/t00/software/pipline/RNASeq_Filter/auto_process_no_remove_rRNA.py -j ${dir}/info.json -o ${dir}/
eof
elif [ $project_type = "NoRef" ];then
	cat <<eof
#!/bin/bash
#SBATCH -J ${taskID}
#SBATCH -p Batch2
#SBATCH -N 1 
#SBATCH -n 6 
#SBATCH -o %j.o
#SBATCH -e %j.e


hostname && python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/RNASeq_Filter/auto_process.py -j ${dir}//info.json -o ${dir}/
eof
fi

