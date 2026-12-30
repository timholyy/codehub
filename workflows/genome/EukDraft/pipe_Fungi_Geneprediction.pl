#!/usr/bin/perl -w
#use strict;
use Getopt::Long;


my ($asm,$project,$sample,%hash)= &parse_Params();
my $script_dir="/PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/";
open(OUT,">log_predict_${project}");
print OUT "\n>>>>>>>>>>>New Record\n";


`mkdir -p PBS_log`;

#dir
my $pwd=$ENV{'PWD'};
my $dir_survey="$pwd/3_Survey";
my $dir_Func="5_FunctionalElements";
my $dir_busco="$pwd/$dir_Func/1_BUSCO/";
my $dir_RNA="$pwd/$dir_Func/2_RNA/";
my $dir_repeat="$pwd/$dir_Func/3_RepeatSequence/";
my $dir_augustus="$pwd/$dir_Func/4_Augustus/";
my $dir_exonerate="$pwd/$dir_Func/5_Exonerate/";
my $dir_snap="$pwd/$dir_Func/6_SNAP/";
my $dir_glimmer="$pwd/$dir_Func/7_Glimmer/";
my $dir_genemark="$pwd/$dir_Func/8_GeneMark/";
my $dir_pasa="$pwd/$dir_Func/9_PASA/";
my $dir_evm="$pwd/$dir_Func/10_evm/";
my $dir_final="$pwd/$dir_Func/10_Final_result/";



#survey
if ($hash{"survey"} eq "T") {
	`mkdir -p $dir_survey`;
	my $cmd_survey="echo -e \"#!/bin/bash\ncd  $dir_survey\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Survey/survey.sh ${sample} && touch survey.Done\" |sbatch --job-name=survey-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_survey.e -o \$(pwd)/PBS_log/${sample}_survey.o -n 1 -c 6 --mem 40G -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_survey");
	&LOG(OUT,$cmd_survey);
}


#2_RNA
if ($hash{"2_RNA"} eq "T") {
	`mkdir -p $dir_RNA`;
	#python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/all_ncRNA_running_euk.py $asm ${sample}
	my $cmd_RNA="echo -e \"#!/bin/bash\ncd  $dir_RNA\;/usr/bin/python2.7  /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/ncRNA/rRNA_run_v2.py $asm ${sample} euk ;/usr/bin/python2.7  /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/ncRNA/tRNA_run_v3.py $asm ${sample} euk;/usr/bin/python2.7  /PERSONALBIO/work/genome/g00/Script_project/EukDraft/ncRNA_run_v2.py $asm ${sample}  && touch RNA.Done\" |sbatch --job-name=RNA-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_rRNA.e -o \$(pwd)/PBS_log/${sample}_rRNA.o -n 1 -c 6 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_RNA");
	&LOG(OUT,$cmd_RNA);
}

#3_RepeatSequence
if ($hash{"3_RepeatSequence"} eq "T") {
	`mkdir -p $dir_repeat`;
	my $cmd_repeat="echo -e \"#!/bin/bash\ncd  $dir_repeat\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/repeat_Mask.sh $asm && touch RepeatSequence.Done\" | sbatch --job-name=RepeatSequence-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_Repeat.e -o \$(pwd)/PBS_log/${sample}_Repeat.o -n 1  -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_repeat");
	&LOG(OUT,$cmd_repeat);
}

#5_Exonerate
if ($hash{"5_Exonerate"} eq "T") {
	`mkdir -p $dir_exonerate`;
	`mkdir -p $dir_exonerate/ref/`;
	my $all_ref=$hash{"exonerate_ref"};
	my $cmd_exonerate="echo -e \"#!/bin/bash\ncd  $dir_exonerate\;cp $all_ref $dir_exonerate/ref/all.faa \;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Exonerate.sh ${asm} ${project} ${sample} && touch Exonerate.Done\" |sbatch --job-name=Exonerate-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_exonerate.e -o \$(pwd)/PBS_log/${sample}_exonerate.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_exonerate");
	&LOG(OUT,$cmd_exonerate);


}
#8_GeneMark
if ($hash{"8_GeneMark"} eq "T") {
	`mkdir -p $dir_genemark`;
	my $cmd_genemark="echo -e \"#!/bin/bash\ncd  $dir_genemark\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Genemark.sh $asm && touch GeneMark.Done\" |sbatch --job-name=GeneMark-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_genemark.e -o \$(pwd)/PBS_log/${sample}_genemark.o -n 1  -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_genemark");
	&LOG(OUT,$cmd_genemark);
}



#1_BUSCO

if ($hash{"1_BUSCO"} eq "T") {
	`mkdir -p $dir_busco`;
	my $buscodb=$hash{'buscoDB'};
	my $cmd_busco="echo -e \"#!/bin/bash\ncd  $dir_busco\;export AUGUSTUS_CONFIG_PATH=/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/Augustus-3.3.2/config;/PERSONALBIO/work/genome/g00/software/biosoftware/busco/busco-5.4.5/src/busco/run_BUSCO.py -i $asm -m geno -l $buscodb -o run_$sample --offline --augustus && touch Busco.Done\" |sbatch --job-name=Busco-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_busco.e -o \$(pwd)/PBS_log/${sample}_busco.o -n 1  -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_busco");
	&LOG(OUT,$cmd_busco);

	#wait busco
	&wait("$dir_busco/Busco.Done",30);
}


#4_Augustus (after busco)
if ($hash{"4_Augustus"} eq "T" && -e "$dir_busco/Busco.Done" ) {
	`mkdir -p $dir_augustus`;
	my $cmd_augustus="echo -e \"#!/bin/bash\ncd  $dir_augustus\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Augustus.sh $sample $asm && touch Augustus.Done\" |sbatch --job-name=Augustus-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_augustus.e -o \$(pwd)/PBS_log/${sample}_augustus.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_augustus");
	&LOG(OUT,$cmd_augustus);

	#wait Augustus
	&wait("$dir_augustus/Augustus.Done",30);
}


#6_SNAP (after Augustus)
if ($hash{"6_SNAP"} eq "T" && -e "$dir_augustus/Augustus.Done" && -e "$dir_augustus/Augustus_Train_times_4/gene_predicition_R4.gff3" ) {
	`mkdir -p $dir_snap`;
	my $cmd_snap="echo -e \"#!/bin/bash\ncd  $dir_snap\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/SNAP.sh $asm $sample $dir_augustus && touch Snap.Done\" |sbatch --job-name=Snap-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_snap.e -o \$(pwd)/PBS_log/${sample}_snap.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_snap");
	&LOG(OUT,$cmd_snap);
	&wait("$dir_snap/Snap.Done",60);
}

#7_Glimmer (after Augustus && Snap)
if ($hash{"7_Glimmer"} eq "T" && -e "$dir_augustus/Augustus.Done" && -e "$dir_augustus/Augustus_Train_times_4/gene_predicition_R4.gff3" ) {
	`mkdir -p $dir_glimmer`;
	my $cmd_glimmer="echo -e \"#!/bin/bash\ncd  $dir_glimmer\;perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/GlimmerHMM_Train_Prediction.pl $asm $dir_augustus/gene.list $dir_augustus/Augustus_Train_times_4/gene_predicition_R4.gff3 Glimmer_${sample}.gff3 \;perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/misc/glimmerHMM_to_GFF3.pl Glimmer_${sample}.gff3>glimmerHMM.evm.gff3 && touch Glimmer.Done\" |sbatch --job-name=Glimmer-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_glimmerHMM.e -o \$(pwd)/PBS_log/${sample}_glimmerHMM.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_glimmer");
	&LOG(OUT,$cmd_glimmer);
}

#10_evm (after all)
if($hash{"10_evm"} eq "T"){
	&wait("$dir_augustus/Augustus.Done",30);
	&wait("$dir_genemark/GeneMark.Done",30);	
	&wait("$dir_snap/Snap.Done",30);
	&wait("$dir_glimmer/Glimmer.Done",30);
	&wait("$dir_exonerate/Exonerate.Done",30);

	`mkdir -p ${dir_evm}_1 ${dir_evm}_2 ${dir_evm}_3`;
	`cp /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/weight/weight1.txt ${dir_evm}_1`;
	`cp /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/weight/weight2.txt ${dir_evm}_2`;
	`cp /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/weight/weight3.txt ${dir_evm}_3`;
	#open(WEIGHT,">$dir_evm/weight.txt");
	#需要改进，暂时这样 
	#print WEIGHT "ABINITIO_PREDICTION\tAugustus\t$hash{'Augustus'}\n";
	#print WEIGHT "ABINITIO_PREDICTION\tGeneMark.hmm3\t$hash{'GeneMark.hmm'}\n";
	#print WEIGHT "ABINITIO_PREDICTION\tGlimmerHMM\t$hash{'GlimmerHMM'}\n";
	#print WEIGHT "ABINITIO_PREDICTION\tSNAP\t$hash{'snap'}\n";
	#print WEIGHT "PROTEIN\texonerate\t$hash{'exonerate'}\n";
	#script_gen 需要改进
	my $cmd_evm_1="echo -e \"#!/bin/bash\ncd  ${dir_evm}_1\;perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_process_bashscript_gene.pl ${sample} ${asm}\;/PERSONALBIO/work/genome/g00/software/local/bin/ParaFly -c  ${sample}_command.list -CPU 10\;python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_to_protein_raw.py ${sample} ${asm} && touch EVM.Done\" |sbatch --job-name=EVM-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_evm.e -o \$(pwd)/PBS_log/${sample}_evm.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_evm_1");
	&LOG(OUT,$cmd_evm_1);
	my $cmd_evm_1="echo -e \"#!/bin/bash\ncd  ${dir_evm}_1\;perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_process_bashscript_gene.pl ${sample} ${asm}\;/PERSONALBIO/work/genome/g00/software/local/bin/ParaFly -c  ${sample}_command.list -CPU 10\;python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_to_protein_raw.py ${sample} ${asm} && touch EVM.Done\" |sbatch --job-name=EVM-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_evm.e -o \$(pwd)/PBS_log/${sample}_evm.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_evm_1");
	&LOG(OUT,$cmd_evm_1);
	my $cmd_evm_1="echo -e \"#!/bin/bash\ncd  ${dir_evm}_1\;perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_process_bashscript_gene.pl ${sample} ${asm}\;/PERSONALBIO/work/genome/g00/software/local/bin/ParaFly -c  ${sample}_command.list -CPU 10\;python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_to_protein_raw.py ${sample} ${asm} && touch EVM.Done\" |sbatch --job-name=EVM-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_evm.e -o \$(pwd)/PBS_log/${sample}_evm.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_evm_1");
	&LOG(OUT,$cmd_evm_1);

	&wait("${dir_evm}_1/EVM.Done",60);

	my $cmd_protein="echo -e \"#!/bin/bash\ncd  ${dir_evm}_1\;cp *_final.fa* ../10_Final_result/;cp *.summary.xls ../10_Final_result/;cp *.final.gff3 ../10_Final_result/ && touch protein.Done\" |sbatch --job-name=EVM-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_evm.e -o \$(pwd)/PBS_log/${sample}_evm.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";

	&wait("$dir_protein/protein.Done",60);

}

#Annotation

if($hash{"anno"} eq "T" && -e "$dir_final/${sample}.protein_final.faa" ){
	my $protein_file="$dir_final/${sample}.protein_final.faa";
	my $cmd_anno="echo -e \"#!/bin/bash\nperl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Fungi_Annotation.pl -i $protein_file -p $project -s ${sample}\" |sbatch --job-name=Anno-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_anno.e -o \$(pwd)/PBS_log/${sample}_anno.o -n 1 -c 8 -p Batch1,Batch2,Batch3,Batch5,Batch6";
	system("$cmd_anno");
	&LOG(OUT,$cmd_anno);
}

close(OUT);
###########################SUB####################################
sub parse_Params {
	my($config,$asm,$project,%hash,%switch,$sample);
	GetOptions(
		"c=s"=>\$config,
		"a=s"=>\$asm,
		#"b=s"=>\$buscoDB,
		#"e=s"=>\$refprotein,
		"i=s"=>\$project,
		"s=s"=>\$sample,
		);
	my $usage=<<"USAGE";
Usage:
	perl pipe_Fungi_geneprediction.pl -c config.txt -a asm.fasta  -i Mg202101011 -s Sample 
	-c    <file>    	 config 
	-a    <file>         Assembly  [fasta format]
	-i    <string>       projectID
	-s    <string>       Sample name

USAGE
	unless ( $config && -f $config && $asm && -e $asm && $project && $sample){
	print $usage;
	exit;
	}
	open(CONFIG,$config);
	while(<CONFIG>){
		chomp;
		if(/^$/ or /^#/){next;}
		$_=~s/[\s\t]//g;
		my ($key,$value)=$_=~/(\S+)=(\S+)/;
		if($key eq "exonerate_ref" || $key eq "buscoDB" ){
			$value=get_realpath($value);		
		}
		$hash{$key}=$value;		
	}
	$asm=get_realpath($asm);
	if( (! -e $hash{"exonerate_ref"} ) && $hash{"5_Exonerate"} eq "T"){
		print "exonerate_ref in config file deos not exists! please check.";
		exit;
	}
	if(! -e $hash{"buscoDB"}){
		print "buscoDB in config file deos not exists! please check.";
		exit;
	}
	return($asm,$project,$sample,%hash);
}



sub get_realpath {
	my $realpath=`realpath $_[0]`;
	chomp($realpath);
	return $realpath;
}

sub LOG {
	my $OUT=$_[0];
	my $info=$_[1];
	my $nowtime=&GetTime();
	print $OUT "[$nowtime]\t$info\n";
}


sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d:%02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

sub wait {
	my $file=$_[0];
	my $time=$_[1];
	$time||=60;
	$file=get_realpath($file);
	while( ! -e $file){
		sleep ($time);
	}
}
