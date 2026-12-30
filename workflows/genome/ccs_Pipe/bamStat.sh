bam=$1
name=$2
prefix=$3
samtools fastq $bam > ${name}.${prefix}.fastq
/PERSONALBIO/work/genome/g00/software/biosoftware/julia-1.8.5/bin//julia /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/pacbio_stat_web.jl ${name}.${prefix}.fastq  ${name} ${prefix}
/PERSONALBIO/work/genome/g00/software/local/bin/Rscript /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/ccs_Pipe/plot_length.r ${name}.${prefix}.len ${name} ${prefix}
/PERSONALBIO/work/genome/g00/software/source/pigz-2.7/pigz -p 8 ${name}.${prefix}.fastq

if [ $prefix == "ccs" ];then
        seqtk seq -a ${name}.${prefix}.fastq.gz > ${name}.${prefix}.fasta
	/PERSONALBIO/work/genome/g00/software/source/pigz-2.7/pigz  -p 8 ${name}.${prefix}.fasta
	md5sum ${name}.${prefix}.fasta.gz > ${name}.${prefix}.fasta.gz.md5
fi

md5sum ${name}.${prefix}.fastq.gz > ${name}.${prefix}.fastq.gz.md5
md5sum ${bam} > ${bam}.md5
