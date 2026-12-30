name=$1
project_number=$2
busco_database=`realpath $3`
logfile=$(realpath run.log)

startlog(){
	echo -e "$(date)>>>>>>>>> $1 Start" >> $logfile
}
endlog(){
	echo -e "$(date)>>>>>>>>> $1 End" >> $logfile
}
log(){
	echo -e "$(date)======= $1" >> $logfile
}

startlog 3_RepeatSequence
mkdir 3_RepeatSequence
cd 3_RepeatSequence
sh /PERSONALBIO/Work/Genome/G08/Script/Fungi/repeat_Mask.sh ${name}
endlog 3_RepeatSequence

startlog 1_BUSCO
mkdir ../1_BUSCO
cd ../1_BUSCO
export AUGUSTUS_CONFIG_PATH=/PERSONALBIO/Publicsoftware/augustus/augustus-3.1/config
/PERSONALBIO/Publicsoftware/python/python2.7.9/python /PERSONALBIO/Work/Genome/G05/Soft/busco-master/scripts/run_BUSCO.py -i ../../4_Assembly/${name}.scaffolds.fna -l ${busco_database} -o ${name} -m geno -c 10

endlog 1_BUSCO




startlog 2_RNA
mkdir ../2_RNA
cd ../2_RNA
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/all_ncRNA_running_euk.py ../../4_Assembly/${name}.scaffolds.fna ${name}
endlog 2_RNA

startlog 4_Augustus
mkdir ../4_Augustus
cd ../4_Augustus
sh /PERSONALBIO/Work/Genome/G08/Script/Fungi/Augustus.sh ${name}
endlog 4_Augustus

startlog 5_Exonerate
mkdir ../5_Exonerate
cd ../5_Exonerate
mkdir ref
cp ../../../ref/all.faa ref/
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/exonerate_bash201.py ../../4_Assembly/${name}.scaffolds.fna ${project_number} ${name}
ParaFly  -c  exonerate_perseq.sh -CPU 20
python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/exonerate/exonerate_cat_all_rawgff.py
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/Exonerate_to_evm_gff3.pl Exonerate_output.txt > Exonerate.gff3
endlog 5_Exonerate


startlog 6_GeneMark
mkdir ../6_GeneMark
cd ../6_GeneMark

sh /PERSONALBIO/Work/Genome/G08/Script/Fungi/Genemark.sh ../../4_Assembly/${name}.scaffolds.fna
endlog 6_GeneMark


startlog 6_SNAP
mkdir ../6_SNAP
cd ../6_SNAP
cut -f 1 ../4_Augustus/Augustus_Train_times_4/gene_step*.list > gene.list
perl /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/snap/SNAP_Train_Prediction.pl ../../4_Assembly/${name}.scaffolds.fna gene.list ../4_Augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 SNAP_${name}
endlog 6_SNAP

startlog 7_Glimmer
mkdir ../7_Glimmer
cd ../7_Glimmer
perl /PERSONALBIO/Work/Genome/G08/Script/Fungi/GlimmerHMM_Train_Prediction.pl ../../4_Assembly/${name}.scaffolds.fna ../6_SNAP/gene.list ../4_Augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 Glimmer_${name}.gff3
endlog 7_Glimmer

startlog 9_EVM
mkdir ../9_EVM
cd ../9_EVM
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/EVM_process_bash.py ${name} ${project_number}
ParaFly  -c  ${name}_command_new.list -CPU 20
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/EVM_to_protein_raw.py ${name}
endlog 9_EVM


startlog 11_Annotation
mkdir ../11_Annotation
cd ../11_Annotation
cp ../10_Final_result/${name}.protein_final.faa .
python /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/annotation/201_fungi_annotation_v4.py ${name}.protein_final.faa ${name}
endlog 11_Annotation





