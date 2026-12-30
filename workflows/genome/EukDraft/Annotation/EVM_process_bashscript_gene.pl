my $sample=$ARGV[0];
my $asm=get_realpath($ARGV[1]);
my $weight=get_realpath("weight.txt");
my $pwd=$ENV{'PWD'};

`perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl ../4_Augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 > augustus.evm.gff3`;
`perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/SNAP_to_GFF3.pl ../6_SNAP/SNAP_${sample}.gff3 >snap.evm.gff3`;
`perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/glimmerHMM_to_GFF3.pl ../7_Glimmer/Glimmer_${sample}.gff3 > glimmerHMM.evm.gff3`;
`perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/Exonerate_to_evm_gff3.pl ../5_Exonerate/Exonerate_output.txt > exonerate.evm.gff3`;
`cp ../8_GeneMark/genemark.gff3 .`;
`cp ${asm} .`;
`cat augustus.evm.gff3 genemark.gff3 glimmerHMM.evm.gff3 snap.evm.gff3 GeMoMa.gff > gene_predictions.gff3`;
`perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/partition_EVM_inputs.pl --genome $asm --partition_dir ./ --gene_predictions gene_predictions.gff3 --protein_alignments exonerate.evm.gff3 --segmentSize 10000000 --overlapSize 10000 --partition_listing ${sample}_evm.list`;
`perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/write_EVM_commands.pl --genome $asm --gene_predictions gene_predictions.gff3 --protein_alignments exonerate.evm.gff3 --weight $weight --output_file_name ${sample}.EVM.out --partitions ${sample}_evm.list > ${sample}_command.list`;



############SUB#########################

sub get_realpath {
	my $realpath=`realpath $_[0]`;
	chomp($realpath);
	return $realpath;
}
