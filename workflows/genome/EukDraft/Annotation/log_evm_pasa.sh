sample="Xe1"
asm="/PERSONALBIO/Work/Mg/Mg03/jiangjj/04Draft_Genome/fugi/YF20213257/MgPA2022101335/Xe1/4_Assembly/Xe1.scaffolds.fna"
#denovo
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl ../4_Augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 > augustus.evm.gff3
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/SNAP_to_GFF3.pl ../6_SNAP/SNAP_${sample}.gff3 >snap.evm.gff3
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/glimmerHMM_to_GFF3.pl ../7_Glimmer/Glimmer_${sample}.gff3 > glimmerHMM.evm.gff3
cp ../8_GeneMark/genemark.gff3 .
cat augustus.evm.gff3 genemark.gff3 glimmerHMM.evm.gff3 snap.evm.gff3 > gene_predictions.gff3

#protein_alignments
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/Exonerate_to_evm_gff3.pl ../5_Exonerate/Exonerate_output.txt > exonerate.evm.gff3

#transcript_alignments
cp ../9_Pasa/compreh_init_build/compreh_init_build.gff3  transcript_alignments.gff3

#assembly
cp ${asm} .

#生成weight
#参考 /PERSONALBIO/Work/Mg/Mg04/dylan/4_Fungi/Mgnj202208018/MgPA2022081265/A8/5_FunctionalElements/10_evm/weight.txt

#生成evm命令
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/partition_EVM_inputs.pl --genome ${sample}.scaffolds.fna --gene_predictions gene_predictions.gff3 --protein_alignments exonerate.evm.gff3 --transcript_alignments transcript_alignments.gff3  --segmentSize 10000000 --overlapSize 10000 --partition_listing ${sample}_evm.list
perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/write_EVM_commands.pl --genome ${sample}.scaffolds.fna --gene_predictions gene_predictions.gff3 --protein_alignments exonerate.evm.gff3 --transcript_alignments transcript_alignments.gff3 --weight /PERSONALBIO/Work/Mg/Mg04/dylan/4_Fungi/Mgnj202208018/MgPA2022081265/A8/5_FunctionalElements/10_evm/weight.txt  --output_file_name ${sample}.EVM.out --partitions ${sample}_evm.list > ${sample}_command.list

#运行命令

echo "/PERSONALBIO/Work/Genome/G08/software/bin/ParaFly -c  ${sample}_command.list -CPU 10 "  | qsub -N  EVM -d $(pwd) -l nodes=1:ppn=10 -q Batch1


#提取EVM结果
python /PERSONALBIO/Work/Genome/G08/Script/Fungi/EVM_to_protein_raw.py ${sample} ${asm}
