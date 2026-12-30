#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;
use Getopt::Long;

my $BEGIN_TIME=time();

my ($out_dir,$item_id,$log,$command_file,
	$nr,$egg,$swiss,$kegg,$cds,$species,
	$b2g,$nr_xml,
	$merge,$nr_result,$egg_result,$swiss_result,$ko,$noann,$b2g_result);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$cds,
				"item:s"=>\$item_id,
				"s:s"=>\$species,
				"nr"=>\$nr,
				"egg"=>\$egg,
				"kegg"=>\$kegg,
				"swiss"=>\$swiss,
				"o:s"=>\$out_dir,
				) or &USAGE;
&USAGE unless ($cds);

mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);

my $db_nr;
my $db_egg;
my $db_swiss;
my $db_kegg;


if ($species eq "fungi") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_NR/Fungi.fa.dmnd";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_eggNOG/fugi.fa.dmnd";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Swissport/uniprot_sprot.fasta.dmnd";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_KEGG/Fungi.pep.fasta.dmnd";
}elsif ($species eq "animal") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_NR/Metazoa.fa.dmnd";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_eggNOG/animal.fa.dmnd";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Swissport/uniprot_sprot.fasta.dmnd";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_KEGG/Animal.pep.fasta.dmnd";
}elsif ($species eq "plant") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_NR/Viridiplantae.fa.dmnd";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_eggNOG/vir.fa.dmnd";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Swissport/uniprot_sprot.fasta.dmnd";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Split_KEGG/Plant.pep.fasta.dmnd";
}elsif ($species eq "protist") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/database/NR/Bac.dmnd";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/database/eggNOG/eggnogv4.dmnd";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/DB_Diamond/Swissport/uniprot_sprot.fasta.dmnd";
}

if($nr){
	mkdir "$out_dir/NR" unless -d "$out_dir/NR";
	open (NR,">$out_dir/NR/diamond.sh") or die $!;
	my $nr_command = "diamond blastx -q $cds -d $db_nr -o $out_dir/NR/blast.nr.xml -e 0.00001 -f 5 -p 20 --more-sensitive --max-target-seqs 5"
					." && perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $out_dir/NR/blast.nr.xml $out_dir/NR/table"
					." && awk \'{if(!a[\$1]){print;a[\$1]=1}}\' $out_dir/NR/table |cut -f 1,7|sed \'s/ \\&gt.*//g\' | sed \'s/\\t.*[|]/\\t/g\'|less -S >$out_dir/NR/nr.tophit";
	print NR "$nr_command\n";
	`bsub.sh $item_id.nr \"sh $out_dir/NR/diamond.sh\"`;
}

if($kegg){
	mkdir "$out_dir/KEGG" unless -d "$out_dir/KEGG";
	open (KEGG,">$out_dir/KEGG/diamond.sh") or die $!;
	my $KEGG_command="diamond blastx -q $cds -d $db_kegg -o $out_dir/KEGG/blast.KEGG.result -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5"
					." && source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/activate kobas"
					." && kobas-annotate -k /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/kobas-3.0/ -i $out_dir/KEGG/blast.KEGG.result -t blastout:tab -s ko -o $out_dir/KEGG/ko.txt "
					." && source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/deactivate kobas";
	print KEGG "$KEGG_command\n";
	`bsub.sh $item_id.kegg \"sh $out_dir/KEGG/diamond.sh\"`;
}


if($egg){
	mkdir "$out_dir/eggNOG" unless -d "$out_dir/eggNOG";
	open (EGG,">$out_dir/eggNOG/diamond.sh") or die $!;
	my $eggNOG_command="diamond blastx -q $cds -d $db_egg -o $out_dir/eggNOG/blast.eggNOG.result -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5"
						." && perl $SCRIPT_PATH->{'Annotation-eggNOG_summary'} -i $out_dir/eggNOG/blast.eggNOG.result -o $out_dir/eggNOG";
	print EGG "$eggNOG_command\n";
	`bsub.sh $item_id.egg \"sh $out_dir/eggNOG/diamond.sh\"`;
}


if($swiss){
	mkdir "$out_dir/Swissprot" unless -d "$out_dir/Swissprot";
	open (SWISS,">$out_dir/Swissprot/diamond.sh") or die $!;
	my $swissprot_command="diamond blastx -q $cds -d $db_swiss -o $out_dir/Swissprot/blast.swissprot.xml -e 0.00001 -f 5 -p 20 --more-sensitive --max-target-seqs 5"
		." && perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $out_dir/Swissprot/blast.swissprot.xml $out_dir/Swissprot/swissprot.table"
		." && awk '{if(!a[\$1]){print;a[\$1]=1}}' $out_dir/Swissprot/swissprot.table > $out_dir/Swissprot/swissprot.tophit";
	print SWISS "$swissprot_command\n";
	`bsub.sh $item_id.swiss \"sh $out_dir/Swissprot/diamond.sh\"`;
}


print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
################################################
##sub
################################################

sub USAGE {
	my $usage=<<"USAGE";
ProgramName:
     Version:
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input fa file,
		-item
		-s <speceis>	animal,plant,fungi,protist,
		-nr
		-egg
		-kegg
		-swiss
		-o <output>	output dir,
		-h		help

USAGE
	print $usage;
	exit;
}


