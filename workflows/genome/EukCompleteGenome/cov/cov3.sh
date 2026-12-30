name=$1
size=$2
cp ../assembly.fasta .
ln -s ../../${name}.fastq.gz .

/PERSONALBIO/work/genome/g00/software/biosoftware/minimap2/minimap2-2.24_x64-linux/minimap2 -t 16 -N 5 --secondary=no -ax map-pb assembly.fasta ${name}.fastq.gz | /PERSONALBIO/work/genome/g00/software/biosoftware/samtools/samtools-1.16.1/samtools view -@ 16 -bS -F 0x0800 | /PERSONALBIO/work/genome/g00/software/biosoftware/samtools/samtools-1.16.1/samtools sort -@ 16 -o ${name}.bam
samtools depth -a -d 0 ${name}.RawSorted.bam >depth_${name}


/PERSONALBIO/work/genome/g00/software/biosoftware/samtools/samtools-1.16.1/samtools index 01.mapreads.bam
/PERSONALBIO/work/genome/g00/software/local/bin/circlator bam2reads 01.mapreads.bam 02.bam2reads

sed -i "s/\//_/g" 02.bam2reads.fasta
grep '>' 02.bam2reads.fasta |sort|uniq -d>list
for i in `cat list`
do 
sed -i "0,/${i}/s//${i}_1/" 02.bam2reads.fasta
done
/PERSONALBIO/work/genome/g00/software/biosoftware/Flye/bin/flye --nano-raw 02.bam2reads.fasta --out-dir 03.assemble --genome-size ${size}m --threads 16  --meta
/PERSONALBIO/work/genome/g00/software/local/bin/circlator merge assembly.fasta 03.assemble/assembly.fasta 04.merge --threads 16

perl /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/coverage/add_cov_plot_dev.pl  04.merge.fasta  ../../../2_HQData/${name}.SOAP_cor_R1.fq.gz ../../../2_HQData/${name}.SOAP_cor_R2.fq.gz  uni
#sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/coverage/coverage_test.sh 04.merge.fasta  ../../../2_HQData/${name}.SOAP_cor_R1.fq.gz ../../../2_HQData/${name}.SOAP_cor_R2.fq.gz 04.merge
