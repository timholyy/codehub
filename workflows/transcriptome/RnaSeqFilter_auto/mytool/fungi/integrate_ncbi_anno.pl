#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
use PerlPackage::gtf_parser::gtf_parser;
use ScriptManager;
use Bio::SeqIO;

my ($infile,$GO,$KEGG,$EGG,$GTF,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"GO:s"=>\$GO,
				"KEGG:s"=>\$KEGG,
				"EGG:s"=>\$EGG,
				"GTF:s"=>\$GTF,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
#&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################

mkdir $outdir unless (-d $outdir);

my %result;


open (my $go,$GO) or die $!;
while (<$go>) {
	chomp;
	my ($gene_id,$go_id)=split/\t/;
	$result{$gene_id}{'GO'}=$go_id;
}

open (my $kegg,$KEGG) or die $!;
local $/="///";

while (<$kegg>) {
	chomp;
	next if /^$/;

	my @lines=split /\n/;
	my ($ens_id) = $_=~ /ENTRY\s+(\w+?)\s+/;
	if ($ens_id) {
		($result{$ens_id}{"KEGG"}) = $_=~/ORTHOLOGY\s+(K\d+)\s+/;
		($result{$ens_id}{"EC"}) = $_=~/ORTHOLOGY.+\[(EC:[0-9\-\.]+)\]/;
		($result{$ens_id}{"Entrez_geneID"}) = $_=~/NCBI-GeneID: (\w+)/;
		($result{$ens_id}{"UniProtAC"}) = $_=~/UniProt: ([0-9A-Za-z ]+)/;
		$result{$ens_id}{"UniProtAC"}=~s/ /;/g if $result{$ens_id}{"UniProtAC"};
	}
}


my %eggnog;
open my $egg, $EGG or die $!;
local $/="\n";
while(<$egg>){
	chomp;
	my @c = split /\t/;
	$result{$c[0]}{"eggNOG"} = $c[1];
	$result{$c[0]}{"eggNOG Class"} = $c[2];
}
close $egg;

open OUT,">$outdir/Annotation.xls";
my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "EC", "eggNOG Class", "eggNOG", "Description", "Entrez_geneID", "UniProtAC");
print OUT join("\t", @head)."\n";

my %sum;
my $gene_id;


open (my $gtf,$GTF) or die $!;
while (<$gtf>) {
	next if (/^$/ || /^#/);
	my @list=split/\t/;
	($gene_id)=$list[8]=~/gene_id\s+\"(.*?)\"/;
	if ($result{$gene_id}) {
		if ($list[2] eq "gene") {
			$result{$gene_id}{"Gene ID"}=$gene_id;
			$result{$gene_id}{"Chromosome"}=$list[0];
			$result{$gene_id}{"Start Site"}=$list[3];
			$result{$gene_id}{"End Site"}=$list[4];
			$result{$gene_id}{"Direction"}=$list[6];
		}
		if ($list[2] eq "exon") {
			my $exon_len=$list[4]-$list[3]+1;
			$result{$gene_id}{"Length"}+=$exon_len;
		}
	}
}

for my $gene (sort {$a cmp $b} keys %result) {
	print OUT join("\t", map { $result{$gene}{$_} || "-" } @head ),"\n";
	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "EC", "eggNOG", "UniProtAC", "Entrez_geneID");
}

open SUM,">$outdir/Annotation.stat";
print SUM "Database\tAnnotated\tPercent\n";
$sum{"Ensembl"}=$sum{"Gene ID"};
map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
	("Ensembl", "GO", "KEGG", "EC", "eggNOG", "UniProtAC", "Entrez_geneID");
close SUM;



#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input file,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
