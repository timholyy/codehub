# In 3_Mapping directory
name=$1
ref=../0_Reference/Genome.fasta
threads=16

# BWA Mapping
/PERSONALBIO/work/genome/g00/software/local/bin/bwa mem -t ${threads} -R '@RG\tID:'${name}'\tSM:'${name}'\tPL:illumina\tLB:PE400\tPU:unit' ${ref} ../2_HQData/${name}_HQ_R1.fq.gz ../2_HQData/${name}_HQ_R2.fq.gz |/PERSONALBIO/work/genome/g00/software/local/bin/samtools sort -@ ${threads} > ${name}.sorted.bam
/PERSONALBIO/work/genome/g00/software/local/bin/samtools index -@ ${threads} -b ${name}.sorted.bam ${name}.sorted.bai

# Realign possible indels
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T RealignerTargetCreator -R ${ref} -I ${name}.sorted.bam -o ${name}.intervals 
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T IndelRealigner -targetIntervals ${name}.intervals -R ${ref} -I ${name}.sorted.bam -o ${name}.realigned.bam 
rm -f ${name}.sorted.ba*
/PERSONALBIO/work/genome/g00/software/local/bin/samtools flagstat ${name}.realigned.bam > ${name}.mapping_info
