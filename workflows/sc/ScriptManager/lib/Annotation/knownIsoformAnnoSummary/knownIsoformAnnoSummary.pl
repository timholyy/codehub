#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);

my $BEGIN_TIME=time();

my ($anno,$out_dir);
GetOptions(
        "help|?" =>\&USAGE,
        "anno:s"=>\$anno,
        "o:s"=>\$out_dir,
);
&USAGE unless (@ARGV and $anno);
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);

my %gene;
foreach my $argv (@ARGV){
	open IN,$argv or die $!;
	while(<IN>){
		chomp;
		my $gene=(split /\t/)[2];
		$gene{$gene}=1;
	}
	close IN;
}

open ANNO,$anno or die $!;
my %stat;
open OUT,">$out_dir/Annotation.known.xls";
my $head=<ANNO>;
print OUT $head;
while(<ANNO>){
	chomp;
	my ($gene,$go,$kegg,$ec,$egg,$ncbi,$uniprot)=(split /\t/)[0,7,8,9,11,13,14];
	if($gene{$gene}){
		print OUT $_."\n";
		$stat{"GO"}++ if $go && $go ne "-";
		$stat{"KEGG"}++ if $kegg && $kegg ne "-";
		$stat{"EC"}++ if $ec && $ec ne "-";
		$stat{"eggNOG"}++ if $egg && $egg ne "-";
		$stat{"NCBI"}++ if $ncbi && $ncbi ne "-";
		$stat{"Uniprot"}++ if $uniprot && $uniprot ne "-";
		$stat{"all"}++ if(($go && $go ne "-") && 
				($kegg && $kegg ne "-") &&
				($ec && $ec ne "-") && 
				($egg && $egg ne "-") && 
				($ncbi && $ncbi ne "-")&& 
				($uniprot && $uniprot ne "-"));
		$stat{"none"}++ if((!$go || $go eq "-") && 
				(!$kegg || $kegg eq "-") && 
				(!$ec || $ec eq "-") && 
				(!$egg || $egg eq "-") && 
				(!$ncbi || $ncbi eq "-") && 
				(!$uniprot || $uniprot eq "-"));
		$stat{"total"}++;
	}
}
close ANNO;
close OUT;

open STAT,">$out_dir/annotation.summary.xls";
print STAT "Database\tNumber\tPercentage\n";
map { print STAT join("\t",$_,$stat{$_},int($stat{$_}/$stat{"total"}*10000)/100),"\n" if $stat{$_} } ("GO","KEGG","EC","eggNOG","NCBI","Uniprot");
$stat{"all"}||=0;
print STAT join("\t","In all database",$stat{"all"},int($stat{"all"}/$stat{"total"}*10000)/100),"\n";
print STAT join("\t","In no database",$stat{"none"},int($stat{"none"}/$stat{"total"}*10000)/100),"\n";
close STAT;

mkdir "$out_dir/GO" unless (-d "$out_dir/GO");
`perl $SCRIPT_PATH->{'Enrichment-creat_gaf'} -annotation $out_dir/Annotation.known.xls -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $out_dir/GO/annotation.gaf`;
`perl $SCRIPT_PATH->{'Annotation-GO_level2'} -gaf $out_dir/GO/annotation.gaf -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $out_dir/GO/`;

`perl $SCRIPT_PATH->{'Annotation-kegg_level2'} -Annotation $out_dir/Annotation.known.xls -out_dir $out_dir/KEGG`;

`perl $SCRIPT_PATH->{'Annotation-eggNOG_stat'} $out_dir/Annotation.known.xls $out_dir/eggNOG`;

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0  03_Map/A/matchAnnot_result 03_Map/B/03_Map/AmatchAnnot_result ... -anno Annotation.xls [-o outputdir]
Options:
        -o <dir>        output directory, optional, default "./"
        -anno <file>    Annotation file,forced
        -h|help         help
USAGE
        print $usage;
        exit;
}
