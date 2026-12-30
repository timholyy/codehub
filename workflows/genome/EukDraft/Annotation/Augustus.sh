#export PERL5LIB=/PERSONALBIO/Work/Genome/G05/Soft/PfamScan:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1/lib:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1:/PERSONALBIO/Work/Mg/Mg02/perl5/lib/perl5
#source ~Mg02/.bashrc
name=$1
seq=`realpath $2`

export AUGUSTUS_CONFIG_PATH=/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/config
rm -rf /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/config/species/${name}_R[1-9]
# /PERSONALBIO/work/genome/g11/proj_doing/euk_ont/test/Mgnj202212019/MgPL2023011047/2M_ALE/5_FunctionalElements/1_BUSCO/2M_ALE/run_fungi_odb10/busco_sequences/single_copy_busco_sequences
cat ../1_BUSCO/run_${name}/run_*/busco_sequences/single_copy_busco_sequences/*faa |sed '/^>/s/:.*fna:/ /' > BUSCO_single_copy_protein.faa
python2 /PERSONALBIO/work/genome/g11/script/pipe/euk_draft/Augustus/Augustus_Train_timeonlyonce_modify.py ${seq} BUSCO_single_copy_protein.faa ${name} 1
python2 /PERSONALBIO/work/genome/g11/script/pipe/euk_draft/Augustus/Augustus_Train_timeonlyonce_modify.py ${seq} Augustus_Train_times_1/gene_step1.fa ${name} 2
python2 /PERSONALBIO/work/genome/g11/script/pipe/euk_draft/Augustus/Augustus_Train_timeonlyonce_modify.py ${seq} Augustus_Train_times_2/gene_step2.fa ${name} 3
python2 /PERSONALBIO/work/genome/g11/script/pipe/euk_draft/Augustus/Augustus_Train_timeonlyonce_modify.py ${seq} Augustus_Train_times_3/gene_step3.fa ${name} 4

cut -f 1 Augustus_Train_times_4/gene_step4.list > gene.list
perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl Augustus_Train_times_4/gene_predicition_R4.gff3 >augustus.evm.gff3

