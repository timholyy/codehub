/PERSONALBIO/Publicsoftware/Trinity/trinityrnaseq-Trinity-v2.5.1/Trinity --jaccard_clip --seqType fq --max_memory 50G --left ../01_Rawdata/m.HQ_R1.fq.gz   --right ../01_Rawdata/m.HQ_R2.fq.gz --output Trinity_Normal --CPU  8 
#bowtie2-build -f FfDan3.scaffolds.fasta FfDan3.scaffolds
#/PERSONALBIO/Publicsoftware/Tophat2/tophat-2.1.1.Linux_x86_64/tophat -p 16 FfDan3.scaffolds HQ_R1.fq.gz HQ_R2.fq.gz -o tophat_out
hisat2-build Genome.fasta Genome.fasta #Genome.fasta基因组组装结果
hisat2 -x Genome.fasta -1 {sample}_clean_R1.fq.gz -2 {sample}_clean_R2.fq.gz -p 4 --summary-file {sample}.hisat2_summary.txt | samtools sort -@ 4 -m 2G -o {sample}.bam -T {sample}
/PERSONALBIO/Publicsoftware/Trinity/trinityrnaseq-Trinity-v2.5.1/Trinity --jaccard_clip --genome_guided_bam ${sample}.bam --max_memory 50G --genome_guided_max_intron 10000 --CPU 8 --output Trinity_GG

cat Trinity_Normal/Trinity.fasta Trinity_GG/Trinity-GG.fasta >transcripts.fasta
perl /PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/misc_utilities/accession_extractor.pl < transcripts.fasta > tdn.accs

#PASA将Trinity组装结果回帖到参考基因组
## 参数
-c <filename> *  比对配置文件
-C  flag, create MYSQL database
-R  flag, run alignment/assembly pipeline
-g <filename> *  参考基因组
-t <filename> *  转录组组装的序列
--ALIGNERS  比对软件，可以只用一个
-- CUP 线程数

#暂时在上海216做
cp /PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/sample_data/mysql.confs/a* .
sed -i 's/sample_mydb_pasa/'"taoJX"'/g' alignAssembly.config
sed -i 's/sample_mydb_pasa/'"taoJX"'/g' annotCompare.config
wget https://ftp.ncbi.nlm.nih.gov/pub/UniVec/UniVec -O UniVec.fa
/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/bin/seqclean transcripts.fasta
/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/Launch_PASA_pipeline.pl -c alignAssembly.config -C -R -g taoJX.fasta -t transcripts.fasta.clean -T -u transcripts.fasta -f tdn.accs --ALIGNERS blat --CPU 2
/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/build_comprehensive_transcriptome.dbi -c alignAssembly.config -t transcripts.fasta -min_perID 95 -min_per_alignd 30
/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/pasa_asmbls_to_training_set.dbi --pasa_transcripts_fasta taoJX.assemblies.fasta --pasa_transcripts_gff3 taoJX.pasa_assemblies.gff3
/usr/bin/perl /PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/pasa_asmbls_to_training_set.extract_reference_orfs.pl taoJX.assemblies.fasta.transdecoder.genome.gff3 100 >best_candidates.gff3
perl /PERSONALBIO/Work/Genome/G01/TIANNIU/Annotation/MAKER/10_Transcript/training/Get_pep_pasa.pl best_candidates.gff3 taoJX.assemblies.fasta.transdecoder.pep >taoJX.assemblies.fasta.transdecoder.genome.pep
perl /PERSONALBIO/Work/Genome/G01/TIANNIU/Annotation/MAKER/10_Transcript/training/Get_complete_pep_pasa.pl taoJX.assemblies.fasta.transdecoder.genome.pep >taoJX.assemblies.fasta.transdecoder.genome.complete.pep
diamond makedb --in taoJX.assemblies.fasta.transdecoder.genome.complete.pep -d taoJX.assemblies.fasta.transdecoder.genome.complete
diamond blastp -q taoJX.assemblies.fasta.transdecoder.genome.complete.pep -d taoJX.assemblies.fasta.transdecoder.genome.complete -e 1e-5 -p 2 -o taoJX.assemblies.fasta.transdecoder.genome.complete.pep.diamond.out -f 6
perl /PERSONALBIO/Work/Genome/G01/TIANNIU/Annotation/MAKER/10_Transcript/training/delete_high_identity_proteins_in_fasta.pl taoJX.assemblies.fasta.transdecoder.genome.complete.pep.diamond.out taoJX.assemblies.fasta.transdecoder.genome.complete.pep taoJX.assemblies.fasta.transdecoder.genome.nr.pep
cat taoJX.assemblies.fasta.transdecoder.genome.nr.pep | sed 's/ GENE.*//'|sed 's/\*//' >trainingSet_CompleteBest.pep

#/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/Launch_PASA_pipeline.pl -c alignAssembly.config -C -R -g chr.fasta.masked.masked -t transcripts.fasta --ALIGNERS blat --TDN tdn.accs --CPU 1
#/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/build_comprehensive_transcriptome.dbi -c alignAssembly.config -t transcripts.fasta -min_perID 95 -min_per_alignd 30
