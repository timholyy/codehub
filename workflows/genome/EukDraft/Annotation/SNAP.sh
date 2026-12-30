asm=`realpath $1`
sample=$2
augutus_path=$3
cut -f 1 ${augutus_path}/Augustus_Train_times_4/gene_step4.list > gene.list
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/SNAP_Train_Prediction.pl $asm gene.list ${augutus_path}/Augustus_Train_times_4/gene_predicition_R4.gff3 SNAP_${sample}

perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/SNAP_to_GFF3.pl  SNAP_${sample}.gff3 >snap.evm.gff3

