#!/usr/bin/perl
use strict;
use warnings;

if($#ARGV ne 0){
    print "perl Fungi_file_tree.pl Samplename\n";
    exit;
}

my $name=$ARGV[0];

my @list;

my $outdir="Result_scp";
mkdir $outdir unless -d $outdir;
chomp(my $dir=`pwd`);
push (@list,$name);

foreach my $x (@list) {

	`mkdir -p $outdir/$x/1_RawData/nanopore`;
	`mkdir -p $outdir/$x/1_RawData/illumina/QC`;
	`mkdir -p $outdir/$x/1_RawData/illumina`;
	`mkdir -p $outdir/$x/2_HQData`;
	`mkdir -p $outdir/$x/3_Survey`;
	`mkdir -p $outdir/$x/4_Assembly/1_AssemblyResult`;
	`mkdir -p $outdir/$x/4_Assembly/2_BUSCO`;
	`mkdir -p $outdir/$x/5_FunctionalElements/1_RepeatSequence/RepeatMasker`;
	`mkdir -p $outdir/$x/5_FunctionalElements/2_RNA`;
	`mkdir -p $outdir/$x/5_FunctionalElements/3_Gene`;
 
	`mkdir -p $outdir/$x/6_SubSystem/1_CAZy`;
	`mkdir -p $outdir/$x/6_SubSystem/2_CARD`;
	`mkdir -p $outdir/$x/6_SubSystem/3_DFVF`;

	`mkdir -p $outdir/$x/7_SubcellularLocations/1_Signal`;
	`mkdir -p $outdir/$x/7_SubcellularLocations/2_Tmhmm`;
	`mkdir -p $outdir/$x/7_SubcellularLocations/3_Secretory_Protein`;
	`mkdir -p $outdir/$x/7_SubcellularLocations/4_TargetP`;
	`mkdir -p $outdir/$x/7_SubcellularLocations/5_antiSMASH`;
	`mkdir -p $outdir/$x/7_SubcellularLocations/6_T3SS`;
	`mkdir -p $outdir/$x/7_SubcellularLocations/7_EffectorP`;

	`mkdir -p $outdir/$x/8_Annotation/1_NR`;
	`mkdir -p $outdir/$x/8_Annotation/2_eggNOG`;
	`mkdir -p $outdir/$x/8_Annotation/3_KEGG`;
	`mkdir -p $outdir/$x/8_Annotation/4_SwissProt`;
	`mkdir -p $outdir/$x/8_Annotation/5_GO`;
	`mkdir -p $outdir/$x/8_Annotation/6_P450`;
	`mkdir -p $outdir/$x/8_Annotation/7_TCDB`;
	`mkdir -p $outdir/$x/8_Annotation/8_Pfam`;
	`mkdir -p $outdir/$x/8_Annotation/9_PHI`;
	`mkdir -p $outdir/$x/8_Annotation/10_MEROPS`;

	`mkdir -p $outdir/$x/9_Circos`;
	`mkdir -p ${outdir}/$x/Report/`;


	`ln -s $dir/1_RawData/*PE400_R[12]*q.gz ${outdir}/$x/1_RawData/illumina/`;
	`ln -s $dir/1_RawData/*.summary ${outdir}/$x/1_RawData/illumina/`;
	`ln -s $dir/1_RawData/QC/* ${outdir}/$x/1_RawData/illumina/QC/`;
	#`ln -s $dir/1_RawData/fastQC ${outdir}/$x/1_RawData/illumina/`;
	`ln -s $dir/1_RawData/*md5* ${outdir}/$x/1_RawData/illumina/`;

	#`ln -s $dir/nanopore/*bam ${outdir}/$x/1_RawData/nanopore/`;
	#`ln -s $dir/nanopore/*.fasta.gz ${outdir}/$x/1_RawData/nanopore/`;
        `ln -s $dir/nanopore/*.fastq.gz ${outdir}/$x/1_RawData/nanopore/`;
	`ln -s $dir/nanopore/${x}.summary ${outdir}/$x/1_RawData/nanopore/`;
	`ln -s $dir/nanopore/reads_length.png ${outdir}/$x/1_RawData/nanopore/`;
	`ln -s $dir/nanopore/reads_length.pdf ${outdir}/$x/1_RawData/nanopore/`;
	`ln -s $dir/nanopore/*md5* ${outdir}/$x/1_RawData/nanopore/`;
	
	`ln -s $dir/2_HQData/*q.gz ${outdir}/$x/2_HQData/`;
	`ln -s $dir/2_HQData/*summary ${outdir}/$x/2_HQData/`;
	`ln -s $dir/2_HQData/*md5* ${outdir}/$x/2_HQData/`;


	`ln -s $dir/3_Survey/19_kmer.histo ${outdir}/$x/3_Survey/19_kmer.histo `;
        `ln -s $dir/3_Survey/kmer_summary.xls ${outdir}/$x/3_Survey/kmer_summary.xls `;
        `ln -s $dir/3_Survey/plot.png ${outdir}/$x/3_Survey/plot.png `;
	`ln -s $dir/3_Survey/summary.txt ${outdir}/$x/3_Survey/summary.txt `;

	`ln -s $dir/4_Assembly/*fna  ${outdir}/$x/4_Assembly/1_AssemblyResult/ `;
	`ln -s $dir/4_Assembly/*summary  ${outdir}/$x/4_Assembly/1_AssemblyResult/ `;
	`ln -s $dir/4_Assembly/*agp  ${outdir}/$x/4_Assembly/1_AssemblyResult/ `;

	`ln -s $dir/5_FunctionalElements/1_BUSCO/run_*/run_*/full_table*.tsv  ${outdir}/$x/4_Assembly/2_BUSCO/`;
	`ln -s $dir/5_FunctionalElements/1_BUSCO/run_*/run_*/missing_busco*.tsv ${outdir}/$x/4_Assembly/2_BUSCO/`;
	`ln -s $dir/5_FunctionalElements/1_BUSCO/run_*/run_*/short_summary*txt ${outdir}/$x/4_Assembly/2_BUSCO/`;
	`ln -s $dir/5_FunctionalElements/1_BUSCO/run_*/run_*/busco_sequences/single_copy_busco_sequences ${outdir}/$x/4_Assembly/2_BUSCO/`;

	#`ln -s $dir/5_FunctionalElements/3_RepeatSequence/RepeatModler  ${outdir}/$x/5_FunctionalElements/1_RepeatSequence/ `;
	`ln -s $dir/5_FunctionalElements/3_RepeatSequence/RepeatMasker/{scaffold.fasta.out,scaffold.fasta.out.gff,scaffold.fasta.tbl,scaffold.fasta.masked,total.fa}  ${outdir}/$x/5_FunctionalElements/1_RepeatSequence/RepeatMasker/ `;
	`ln -s $dir/5_FunctionalElements/3_RepeatSequence/TRF  ${outdir}/$x/5_FunctionalElements/1_RepeatSequence/ `;

	
	`ln -s $dir/5_FunctionalElements/2_RNA/*gff3  ${outdir}/$x/5_FunctionalElements/2_RNA/ `;
	`ln -s $dir/5_FunctionalElements/2_RNA/*fas  ${outdir}/$x/5_FunctionalElements/2_RNA/`;
	`ln -s $dir/5_FunctionalElements/2_RNA/*summary  ${outdir}/$x/5_FunctionalElements/2_RNA/ `;

	`ln -s $dir/5_FunctionalElements/10_Final_result/*fas ${outdir}/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/5_FunctionalElements/10_Final_result/*faa ${outdir}/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/5_FunctionalElements/10_Final_result/*xls ${outdir}/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/5_FunctionalElements/10_Final_result/*gff3 ${outdir}/$x/5_FunctionalElements/3_Gene/ `;
	`ln -s $dir/5_FunctionalElements/10_Final_result/*.final.genelength* ${outdir}/$x/5_FunctionalElements/3_Gene/ `;
	
	`ln -s $dir/6_SubSystem/1_CAZy/CAZy.pdf  ${outdir}/$x/6_SubSystem/1_CAZy/`;
	`ln -s $dir/6_SubSystem/1_CAZy/CAZy.png  ${outdir}/$x/6_SubSystem/1_CAZy/ `;
	`ln -s $dir/6_SubSystem/1_CAZy/*cazy.class.stat.xls  ${outdir}/$x/6_SubSystem/1_CAZy/ `;
	`ln -s $dir/6_SubSystem/1_CAZy/*.parse.anno.xls  ${outdir}/$x/6_SubSystem/1_CAZy/`;
	
	`ln -s $dir/6_SubSystem/2_CARD/${x}.stat.xls  ${outdir}/$x/6_SubSystem/2_CARD/`;
	`ln -s $dir/6_SubSystem/2_CARD/${x}.results  ${outdir}/$x/6_SubSystem/2_CARD/`;
	
	`ln -s $dir/6_SubSystem/3_DFVF/dfvf.xls  ${outdir}/$x/6_SubSystem/3_DFVF/`;

	`ln -s $dir/7_SubcellularLocations/1_Signal/signalp.xls  ${outdir}/$x/7_SubcellularLocations/1_Signal/`;
	`ln -s $dir/7_SubcellularLocations/2_Tmhmm/tmhmm_final.txt  ${outdir}/$x/7_SubcellularLocations/2_Tmhmm/`;
	`ln -s $dir/7_SubcellularLocations/2_Tmhmm/tmhmm.xls  ${outdir}/$x/7_SubcellularLocations/2_Tmhmm/`;
	`ln -s $dir/7_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls  ${outdir}/$x/7_SubcellularLocations/3_Secretory_Protein/`;

	`ln -s $dir/7_SubcellularLocations/4_TargetP/*.protein_final_summary.targetp2  ${outdir}/$x/7_SubcellularLocations/4_TargetP/$x.targetp2.xls`;
	`ln -s $dir/7_SubcellularLocations/5_antiSMASH/antismash.xls  ${outdir}/$x/7_SubcellularLocations/5_antiSMASH/`;
	`ln -s $dir/7_SubcellularLocations/5_antiSMASH/antismash  ${outdir}/$x/7_SubcellularLocations/5_antiSMASH/`;
	`ln -s $dir/7_SubcellularLocations/6_T3SS/T3SS.txt  ${outdir}/$x/7_SubcellularLocations/6_T3SS/`;
	`ln -s $dir/7_SubcellularLocations/7_EffectorP/EffectorP.xls  ${outdir}/$x/7_SubcellularLocations/7_EffectorP/`;

	
	`ln -s $dir/8_Annotation/1_NR/*.blastnr_fmt0.result.xls   ${outdir}/$x/8_Annotation/1_NR/ `;
	`ln -s $dir/8_Annotation/1_NR/nr.species.p*   ${outdir}/$x/8_Annotation/1_NR/ `;

	`ln -s $dir/8_Annotation/2_eggNOG/KOG.pdf   ${outdir}/$x/8_Annotation/2_eggNOG/ `;
	`ln -s $dir/8_Annotation/2_eggNOG/KOG.png   ${outdir}/$x/8_Annotation/2_eggNOG/ `;
	`ln -s $dir/8_Annotation/2_eggNOG/*.KOG_annotations.xls   ${outdir}/$x/8_Annotation/2_eggNOG/ `;
	`ln -s $dir/8_Annotation/2_eggNOG/*.KOG_summary.xls   ${outdir}/$x/8_Annotation/2_eggNOG/ `;

	`ln -s $dir/8_Annotation/3_KEGG/KEGG.pdf   ${outdir}/$x/8_Annotation/3_KEGG/ `;
	`ln -s $dir/8_Annotation/3_KEGG/KEGG.png   ${outdir}/$x/8_Annotation/3_KEGG/ `;
	`ln -s $dir/8_Annotation/3_KEGG/map   ${outdir}/$x/8_Annotation/3_KEGG/ `;
	`ln -s $dir/8_Annotation/3_KEGG/*.kegg.summary.xls   ${outdir}/$x/8_Annotation/3_KEGG/ `;
	`ln -s $dir/8_Annotation/3_KEGG/*.kegg.xls   ${outdir}/$x/8_Annotation/3_KEGG/ `;

	`ln -s $dir/8_Annotation/4_SwissProt/*.swiss_fmt0.result.xls   ${outdir}/$x/8_Annotation/4_SwissProt/ `;

	`ln -s $dir/8_Annotation/5_GO/GO.pdf   ${outdir}/$x/8_Annotation/5_GO/ `;
	`ln -s $dir/8_Annotation/5_GO/GO.png   ${outdir}/$x/8_Annotation/5_GO/ `;
	`ln -s $dir/8_Annotation/5_GO/*.GO_annotation.xls   ${outdir}/$x/8_Annotation/5_GO/ `;
	`ln -s $dir/8_Annotation/5_GO/*.GO_summary.xls   ${outdir}/$x/8_Annotation/5_GO/ `;
	
	`ln -s $dir/8_Annotation/6_P450/${x}.p450.result.xls   ${outdir}/$x/8_Annotation/6_P450/ `;

	`ln -s $dir/8_Annotation/7_TCDB/tcdb*.pdf   ${outdir}/$x/8_Annotation/7_TCDB/ `;
	`ln -s $dir/8_Annotation/7_TCDB/tcdb*.png   ${outdir}/$x/8_Annotation/7_TCDB/ `;
	`ln -s $dir/8_Annotation/7_TCDB/tcdb.xls   ${outdir}/$x/8_Annotation/7_TCDB/ `;
	`ln -s $dir/8_Annotation/7_TCDB/tcdb*summary   ${outdir}/$x/8_Annotation/7_TCDB/ `;

	`ln -s $dir/8_Annotation/8_Pfam/pfam.xls   ${outdir}/$x/8_Annotation/8_Pfam// `;

	`ln -s $dir/8_Annotation/9_PHI/phi.png   ${outdir}/$x/8_Annotation/9_PHI/ `;
	`ln -s $dir/8_Annotation/9_PHI/phi.pdf   ${outdir}/$x/8_Annotation/9_PHI/ `;
	`ln -s $dir/8_Annotation/9_PHI/phi.xls   ${outdir}/$x/8_Annotation/9_PHI/ `;
	`ln -s $dir/8_Annotation/10_MEROPS/*.MEROPS.*   ${outdir}/$x/8_Annotation/10_MEROPS/ `;
	`ln -s $dir/9_Circos/circos.*   ${outdir}/$x/9_Circos `;

	`ln -s $dir/*.summary.* ${outdir}/$x/`;

	`ln -s $dir/Report/Report.html ${outdir}/$x/Report/`;
	`ln -s $dir/Report/pictures ${outdir}/$x/Report/`;
	`ln -s $dir/Report/table ${outdir}/$x/Report/`;
	`ln -s $dir/Report/static ${outdir}/$x/Report/`;
	`ln -s $dir/8_Annotation/summary.xls ${outdir}/$x/${x}.summary`;
}
