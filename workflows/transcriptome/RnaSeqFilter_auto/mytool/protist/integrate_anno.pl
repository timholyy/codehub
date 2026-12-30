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

my ($infile,$GO,$KEGG,$EGG,$NR,$GTF,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"GO:s"=>\$GO,
				"KEGG:s"=>\$KEGG,
				"EGG:s"=>\$EGG,
				"NR:s"=>\$NR,
				"GTF:s"=>\$GTF,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($GO);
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

#open (my $kegg,$KEGG) or die $!;
#local $/="///";
#
#while (<$kegg>) {
#	chomp;
#	next if /^$/;
#
#	my @lines=split /\n/;
#	my ($ens_id) = $_=~ /ENTRY\s+(\w+?)\s+/;
#	if ($ens_id) {
#		($result{$ens_id}{"KEGG"}) = $_=~/ORTHOLOGY\s+(K\d+)\s+/;
#		($result{$ens_id}{"EC"}) = $_=~/ORTHOLOGY.+\[(EC:[0-9\-\.]+)\]/;
#		($result{$ens_id}{"Entrez_geneID"}) = $_=~/NCBI-GeneID: (\w+)/;
#		($result{$ens_id}{"UniProtAC"}) = $_=~/UniProt: ([0-9A-Za-z ]+)/;
#		$result{$ens_id}{"UniProtAC"}=~s/ /;/g if $result{$ens_id}{"UniProtAC"};
#	}
#}

open (my $kegg,$KEGG) or die $!;
local $/="\n";
while (<$kegg>) {
	chomp;
	last if (/^-------/);
	next if (/^#/);
	next if (/^$/);
	my ($gene,$info)=split/\t/,$_,2;
	if (!$info) {
		print "$_\n";die;
	}
	next if ($info=~/None/);
	my ($ko)=$info=~/(K\d+)/;
	$result{$gene}{'KEGG'}=$ko;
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

if ($NR) {
	open my $nr, $NR or die $!;
	local $/="\n";
	<$nr>;
	while(<$nr>){
		chomp;
		my ($gene,$ncbi)=(split/\t/)[0,6];
		$result{$gene}{"NR"} = $ncbi;
	}
	close $nr;
}

open OUT,">$outdir/Annotation.xls";
#my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "EC", "eggNOG Class", "eggNOG", "Description", "Entrez_geneID", "UniProtAC");
my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "eggNOG Class", "eggNOG", "NR");

print OUT join("\t", @head)."\n";

my %sum;
my $gene_id;
my %gene_all;


open (my $gtf,$GTF) or die $!;
local $/="\n";
while (<$gtf>) {
	next if (/^$/ || /^#/);
	my @list=split/\t/;
	my ($gene_id)=$list[8]=~/gene_id\s+\"(.*?)\"/;
	my ($gene_name)=$list[8]=~/gene\s+\"(.*?)\"/;

	if ($list[2]=~/gene/) {
		$result{$gene_id}{"Gene ID"}=$gene_id;
		$result{$gene_id}{"Chromosome"}=$list[0];
		$result{$gene_id}{"Start Site"}=$list[3];
		$result{$gene_id}{"End Site"}=$list[4];
		$result{$gene_id}{"Direction"}=$list[6];
	}

	if ($gene_name) {
		$result{$gene_id}{"Name"}=$gene_name;
	}

	if ($list[2] eq "CDS" && $result{$gene_id}) {
		my $exon_len=$list[4]-$list[3]+1;
		map {$result{$gene_id}{"Len"}{$_}=1} ($list[3]..$list[4]);
	}

	if ($list[2] eq "CDS" && $result{$gene_id}{"Gene ID"}) {
		$gene_all{$gene_id}=1;
	}
}

for my $gene (sort {$a cmp $b} keys %result) {
	next if (!$gene_all{$gene});

	if ($result{$gene}{'Len'}) {
		my $length=scalar(keys %{$result{$gene}{'Len'}});
		$result{$gene}{'Length'}=$length;
	}else{
		next;
	}

	print OUT join("\t", map { $result{$gene}{$_} || "-" } @head ),"\n";
#	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "EC", "eggNOG", "UniProtAC", "Entrez_geneID");
	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "eggNOG", "NR");
}

open SUM,">$outdir/Annotation.stat";
print SUM "Database\tAnnotated\tPercent\n";
map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
#	("GO", "KEGG", "EC", "eggNOG", "UniProtAC", "Entrez_geneID");
	("GO", "KEGG", "eggNOG", "NR");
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
		-GO <input>	input GO.txt,
		-KEGG <input>	input KEGG.flat
		-EGG <input>	input eggNOG.result
		-NR <input>	input NR
		-GTf <input>	input GTF
		-o <output>	output dir,
		-h		help

USAGE
	print $usage;
	exit;
}
