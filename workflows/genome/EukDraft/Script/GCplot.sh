ref=$1
r1=$2
r2=$3
#python_dir="/PERSONALBIO/Publicsoftware/miniconda2/envs/py36/bin"
#R_dir="/PERSONALBIO/Publicsoftware/R/R-3.4.4/bin"
#export PATH=${python_dir}:${R_dir}:$PATH
/PERSONALBIO/work/genome/g00/software/local/bin/bwa index -a bwtsw ${ref}
/PERSONALBIO/work/genome/g00/software/local/bin/bwa mem -t 4 -M $ref $r1 $r2 | samtools view -@ 8 -bS > bwa.bam
/PERSONALBIO/work/genome/g00/software/local/bin/samtools sort -@ 8 bwa.bam > bwa.sort.bam
/PERSONALBIO/work/genome/g00/software/local/bin/samtools depth bwa.sort.bam > bwa.depth
python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/GC_depth/depth_base_stat.py -g $ref -d bwa.depth -s depth_base.stat.txt -l 100
Rscript /PERSONALBIO/work/genome/g00/Script_project/EukDraft/GC_depth/depth_GC_plot.r -i depth_base.stat.txt -o depth_GC
