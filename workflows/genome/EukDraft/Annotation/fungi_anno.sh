#Anno.sh

logfile=$(realpath run.log)

startlog(){
	echo -e "$(date)>>>>>>>>> $1 Start" >> $logfile
}
endlog(){
	echo -e "$(date)>>>>>>>>> $1 End" >> $logfile
}

name=$1
project_number=$2

startlog 3_RepeatSequence
mkdir 3_RepeatSequence
cd 3_RepeatSequence
source /PERSONALBIO/Work/Genome/G05/local/python2.7/bin/activate
export PERL5LIB=/PERSONALBIO/Work/Genome/G05/Soft/PfamScan:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1/lib:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1:/PERSONALBIO/Work/Mg/Mg02/perl5/lib/perl5
python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/Repeat_detected.py ../../4_Assembly/${name}.scaffolds.fna
source /PERSONALBIO/Work/Genome/G08/.bashrc
endlog 3_RepeatSequence

startlog 1_BUSCO
mkdir ../1_BUSCO
cd ../1_BUSCO
export AUGUSTUS_CONFIG_PATH=/PERSONALBIO/Publicsoftware/augustus/augustus-3.1/config
/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/busco -i ../../4_Assembly/${name}.scaffolds.fna -l /PERSONALBIO/Work/Genome/G08/Database/basidiomycota_odb9 -o ${name} -m geno -c 4
endlog 1_BUSCO

startlog 2_RNA
mkdir ../2_RNA
cd ../2_RNA
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/all_ncRNA_running_euk.py ../../4_Assembly/${name}.scaffolds.fna ${name}
endlog 2_RNA

startlog 4_Augustus
mkdir ../4_Augustus
cd ../4_Augustus
cat ../1_BUSCO/run_${name}/single_copy_busco_sequences/*faa >BUSCO_single_copy_protein.faa
export PERL5LIB=/PERSONALBIO/Work/Genome/G05/Soft/PfamScan:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1/lib:/PERSONALBIO/Work/Mg/Mg01/software/tRNAscan-SE-1.3.1:/PERSONALBIO/Work/Mg/Mg02/perl5/lib/perl5
source /PERSONALBIO/Work/Mg/Mg02/.bashrc
rm -rf /PERSONALBIO/Work/Mg/Mg02/software/augustus-3.1/config/species/${name}_R[1-9]
/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/Augustus_Train_timeonlyonce.py ../3_RepeatSequence/chr.fasta.masked.masked BUSCO_single_copy_protein.faa ${name} 1
/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/Augustus_Train_timeonlyonce.py ../3_RepeatSequence/chr.fasta.masked.masked Augustus_Train_times_1/gene_step1.fa ${name} 2
/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/Augustus_Train_timeonlyonce.py ../3_RepeatSequence/chr.fasta.masked.masked Augustus_Train_times_2/gene_step2.fa ${name} 3
/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/Augustus_Train_timeonlyonce.py ../3_RepeatSequence/chr.fasta.masked.masked Augustus_Train_times_3/gene_step3.fa ${name} 4
source /PERSONALBIO/Work/Genome/G08/.bashrc
endlog 4_Augustus

startlog 5_Exonerate
mkdir ../5_Exonerate
cd ../5_Exonerate
mkdir ref
cp ../../../ref/all.faa ref/
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/exonerate_bash201.py ../3_RepeatSequence/chr.*.masked ${project_number} ${name}
ParaFly  -c  exonerate_perseq.sh -CPU 20
python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/exonerate/exonerate_cat_all_rawgff.py
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/Exonerate_to_evm_gff3.pl Exonerate_output.txt > Exonerate.gff3
endlog 5_Exonerate

startlog 6_SNAP
mkdir ../6_SNAP
cd ../6_SNAP
cut -f 1 ../4_Augustus/Augustus_Train_times_4/gene_step*.list > gene.list
perl /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/snap/SNAP_Train_Prediction.pl ../3_RepeatSequence/chr.*.masked gene.list ../4_Augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 SNAP_${name}
endlog 6_SNAP

startlog 7_Glimmer
mkdir ../7_Glimmer
cd ../7_Glimmer
perl /PERSONALBIO/Work/Genome/G08/Script/Fungi/GlimmerHMM_Train_Prediction.pl ../3_RepeatSequence/chr.*.masked ../6_SNAP/gene.list ../4_Augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 Glimmer_${name}.gff3
endlog 7_Glimmer

startlog 9_EVM
mkdir ../9_EVM
cd ../9_EVM
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/EVM_process_bash.py ${name} ${project_number}
ParaFly  -c  ${name}_command_new.list -CPU 20
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/EVM_to_protein.py ${name}
endlog 9_EVM


startlog 11_Annotation
mkdir ../11_Annotation
cd ../11_Annotation
cp ../10_Final_result/${name}.protein_final.faa .
python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/annotation/201_fungi_annotation_v4.py ${name}.protein_final.faa ${name}
endlog 11_Annotation
