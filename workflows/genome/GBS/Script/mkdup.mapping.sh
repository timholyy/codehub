# In 3_Mapping directory
name=$1
ref=../0_Reference/Genome.fasta
threads=16

# BWA Mapping
/PERSONALBIO/Publicsoftware/bwa/bwa-0.7.17/bwa mem -t ${threads} -R '@RG\tID:'${name}'\tSM:'${name}'\tPL:illumina\tLB:PE400\tPU:unit' ${ref} ../2_HQData/${name}_HQ_R1.fq.gz ../2_HQData/${name}_HQ_R2.fq.gz | /PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools sort -@ ${threads} > ${name}.sorted.bam
/PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools index -@ ${threads} -b ${name}.sorted.bam ${name}.sorted.bai

# Mark duplicates
# debug deadlock: https://github.com/biod/sambamba/issues/189
#/PERSONALBIO/Publicsoftware/sambamba/sambamba markdup -t ${threads} ${name}.sorted.bam ${name}.dedup_reads.bam
java -jar /PERSONALBIO/Publicsoftware/picard/picard-2.18/picard.jar MarkDuplicates INPUT=${name}.sorted.bam OUTPUT=${name}.dedup_reads.bam METRICS_FILE=${name}.dedup.metrics CREATE_INDEX=true MAX_FILE_HANDLES=1024 TMP_DIR=./temp/picardMarkDuplicates/${name} VALIDATION_STRINGENCY=LENIENT
rm -f ${name}.sorted.ba*

# Realign possible indels
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T RealignerTargetCreator -R ${ref} -I ${name}.dedup_reads.bam -o ${name}.intervals 
java -jar /PERSONALBIO/Publicsoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T IndelRealigner -targetIntervals ${name}.intervals -R ${ref} -I ${name}.dedup_reads.bam -o ${name}.realigned.bam 
rm -f ${name}.dedup_reads.ba*
/PERSONALBIO/Publicsoftware/samtools/samtools-1.8/bin/samtools flagstat ${name}.realigned.bam > ${name}.mapping_info
