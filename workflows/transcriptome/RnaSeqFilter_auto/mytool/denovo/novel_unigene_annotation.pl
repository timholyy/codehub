#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;

my $BEGIN_TIME=time();

my ($out_dir,$item_id,$log,$command_file,
	$nr,$egg,$swiss,$kegg,$unigene,$species,
	$b2g,$nr_xml,
	$merge,$nr_result,$egg_result,$swiss_result,$ko,$noann,$b2g_result);
&getopt;
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);

my $db_nr;
my $db_egg;
my $db_swiss;
my $db_kegg;

$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/Split_NR/Metazoa.fa";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/eggNOG/animal.fa";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/swissprot/uniprot_sprot.fasta";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/KEGG/Animal.pep.fasta";

if ($species eq "fungi") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/Split_NR/Fungi.fa";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/eggNOG/fugi.fa";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/swissprot/uniprot_sprot.fasta";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/KEGG/Fungi.pep.fasta";
}elsif ($species eq "animal") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/Split_NR/Metazoa.fa";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/eggNOG/animal.fa";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/swissprot/uniprot_sprot.fasta";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/KEGG/Animal.pep.fasta";
}elsif ($species eq "plant") {
	$db_nr="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/Split_NR/Viridiplantae.fa";
	$db_egg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/eggNOG/vir.fa";
	$db_swiss="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/swissprot/uniprot_sprot.fasta";
	$db_kegg="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/KEGG/Plant.pep.fasta";
}


if($nr){
	mkdir "$out_dir/NR" unless -d "$out_dir/NR";
	my $command ="blastx -query $unigene -db $db_nr -out $out_dir/NR/blast.nr.xml -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads 16"
		." && perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $out_dir/NR/blast.nr.xml $out_dir/NR/table"
		." && awk \'{if(!a[\$1]){print;a[\$1]=1}}\' NR/table |cut -f 1,7|sed \'s/ \\&gt.*//g\' | sed \'s/\\t.*[|]/\\t/g\'|less -S >NR/nr.tophit";
	`bsub.sh $item_id.nr \"$command\"`;
}

if($egg){
	mkdir "$out_dir/eggNOG" unless -d "$out_dir/eggNOG";
	my $command ="blastx -query $unigene -db $db_egg -out $out_dir/eggNOG/blast.eggNOG.result -outfmt 6 -evalue 1e-5 -max_target_seqs 5 -num_threads 16 && perl $SCRIPT_PATH->{'Annotation-eggNOG_summary'} -i $out_dir/eggNOG/blast.eggNOG.result -o $out_dir/eggNOG";
	`bsub.sh $item_id.egg \"$command\"`;
}

if($swiss){
	mkdir "$out_dir/Swissprot" unless -d "$out_dir/Swissprot";
	my $command ="blastx -query $unigene -db $db_swiss -out $out_dir/Swissprot/blast.swissprot.xml -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads 16 && perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $out_dir/Swissprot/blast.swissprot.xml $out_dir/Swissprot/swissprot.table && awk '{if(!a[\$1]){print;a[\$1]=1}}' $out_dir/Swissprot/swissprot.table > $out_dir/Swissprot/swissprot.tophit";
	`bsub.sh $item_id.swiss \"$command\"`;
}

if ($kegg) {

	mkdir "$out_dir/KEGG" unless -d "$out_dir/KEGG";
	my $command="blastx -query $unigene -db $db_kegg -out $out_dir/KEGG/blast.KEGG.result -outfmt 6 -evalue 1e-5 -max_target_seqs 5 -num_threads 16"
				." && source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/activate kobas"
				." && kobas-annotate -k /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/kobas-3.0/ -i $out_dir/KEGG/blast.KEGG.result -t blastout:tab -s ko -o $out_dir/KEGG/ko.txt ";
	`bsub.sh $item_id.kegg \"$command\"`;
}



print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
################################################
##sub
################################################

sub getopt{
        my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 -o outputdir -item_id R2017XXXX -unigene novel_unigene.fasta -nr -egg -swiss -kegg");
        $opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id, optional, default submit time");
        $opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");

        $opt->add_opt("unigene:s"=>\$unigene, type_tip=>"file",help_text=>"novel_unigene.fasta", group =>["NR","eggNOG","Swissprot","KEGG"]);
        $opt->add_opt("nr"=>\$nr, help_text=>"use this option to run blast with NR database",group => "NR");
        $opt->add_opt("egg"=>\$egg, help_text=>"use this option to run blast with eggNOG database",group => "eggNOG");
        $opt->add_opt("swiss"=>\$swiss, help_text=>"use this option to run blast with Swissprot database",group =>"Swissprot");
        $opt->add_opt("kegg"=>\$kegg, help_text=>"use this option to run blast with KEGG database",group =>"KEGG");
        $opt->add_opt("species"=>\$species,help_text=>"animal plant fungi",group =>["NR","eggNOG","Swissprot","KEGG"]);
        $opt->accept_opt();
}

