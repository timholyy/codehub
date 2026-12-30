# run local...
export PATH="/PERSONALBIO/Work/Genome/G07/00software/blatSrc/bin/x86_64":$PATH
name=zj625y
cp /PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/sample_data/mysql.confs/a* .
sed -i 's/sample_mydb_pasa/'"${name}"'/g' alignAssembly.config
sed -i 's/sample_mydb_pasa/'"${name}"'/g' annotCompare.config

#cat rmdecr.Trinity.fasta rmdecr.Trinity-GG.fasta > transcripts.fasta
/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/Launch_PASA_pipeline.pl -c alignAssembly.config -C -R -g chr.fasta.masked.masked -t transcripts.fasta --ALIGNERS blat --TDN list --CPU 1
/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/build_comprehensive_transcriptome.dbi -c alignAssembly.config -t transcripts.fasta -min_perID 95 -min_per_alignd 30
#/PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/pasa_asmbls_to_training_set.dbi --pasa_transcripts_fasta chr.fasta.masked.masked --pasa_transcripts_gff3 ${name}.pasa_assemblies.gff3


# Just for fun....
#/usr/bin/perl /PERSONALBIO/Publicsoftware/pasa/PASApipeline-pasa-v2.3.3/scripts/pasa_asmbls_to_training_set.extract_reference_orfs.pl Emul.assemblies.fasta.transdecoder.genome.gff3 300 >best_candidates.gff3
#perl /PERSONALBIO/Work/Genome/G01/TIANNIU/Annotation/MAKER/10_Transcript/training/Get_pep_pasa.pl best_candidates_300-1000.gff3 Emul.assemblies.fasta.transdecoder.pep >Emul.assemblies.fasta.transdecoder.genome.pep
#perl /PERSONALBIO/Work/Genome/G01/TIANNIU/Annotation/MAKER/10_Transcript/training/Get_complete_pep_pasa.pl Emul.assemblies.fasta.transdecoder.genome.pep >Emul.assemblies.fasta.transdecoder.genome.complete.pep

