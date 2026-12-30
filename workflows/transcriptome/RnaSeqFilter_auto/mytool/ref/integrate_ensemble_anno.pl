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

my ($GTF,$GFF,@GO,$GO_add,$KEGG,$EGG,$NR,$SWISS,$cds,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$GTF,
				"GO:s{,}"=>\@GO,
				"KEGG:s"=>\$KEGG,
				"EGG:s"=>\$EGG,
				"NR:s"=>\$NR,
				"SWISS:s"=>\$SWISS,
				"GO_add:s"=>\$GO_add,
				"cds:s"=>\$cds,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($GTF);
#######################################################################################
#Main
#######################################################################################

mkdir $outdir unless (-d $outdir);

my %result;
my %gene_id2name;

##dat文件含GO号
foreach my $ensembl (@GO){
	my $seqin;
	if($ensembl=~/.gz$/){
		open ENSEMBL, "gunzip -c $ensembl |" or die $!;
		$seqin = Bio::SeqIO->new( 
			-fh => \*ENSEMBL,
			-format => "Genbank"
		);
	}else{
		$seqin = Bio::SeqIO->new( 
			-file => $ensembl,
			-format => "Genbank"
		);
	}

	while(my $seq_obj = $seqin->next_seq()){
		for my $feat_obj ($seq_obj->get_SeqFeatures) {
			if($feat_obj->primary_tag eq "gene"){
				my $gene_id=($feat_obj->get_tag_values("gene"))[0];
				$gene_id=~s/\.[0-9]+//g;
				$result{$gene_id}{"Gene ID"}=$gene_id;

				if ($feat_obj->has_tag('locus_tag')) {
					my ($name)=$feat_obj->get_tag_values('locus_tag');
					$gene_id2name{$name}=$gene_id;
				}

				$result{$gene_id}{"Name"}=($feat_obj->get_tag_values("locus_tag"))[0] if $feat_obj->has_tag('locus_tag');
				$result{$gene_id}{"Description"}=($feat_obj->get_tag_values("note"))[0] if $feat_obj->has_tag('note');
			}else{
				if($feat_obj->has_tag('gene')){
					my $gene_id=($feat_obj->get_tag_values("gene"))[0];
					$gene_id=~s/\.[0-9]+//g;
					if($result{$gene_id} && $feat_obj->has_tag('db_xref')){
						for my $val ($feat_obj->get_tag_values('db_xref')) {
#							$result{$gene_id}{"GO"} .= $val.";" if $val=~/GO:\d{7}/;
							push @{$result{$gene_id}{"GO"}},$val if $val=~/GO:\d{7}/;
						}
					}
				}
			}
		}
	}
}
#------------------------------------------------------------------------------

##比对注释
if ($GO_add) {
	open (my $GO_ADD,$GO_add) or die $!;
	local $/="\n";
	while (<$GO_ADD>) {
		chomp;
		my ($gene,$goinfo)=(split/\t/)[0,1];
		my (@GO)=$goinfo=~/(GO:\d+)/g;
		next if (!@GO);
		push @{$result{$gene}{'GO'}},@GO;
	}
}



#------------------------------------------------------------------------------

##比对注释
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

##注释信息含有
#open (my $kegg,$KEGG) or die $!;
#local $/="\n";
#<$kegg>;
#while (<$kegg>) {
#	chomp;
#	next if (/^#/);
#	next if (/^$/);
#	my ($gene,$info)=(split/\t/)[0,8];
#	my ($k_id)=$info=~/(K\d\d\d+)/;
#	next if (!$k_id);
#	$result{$gene}{'KEGG'}=$k_id;
#}



##网站下载

#open (my $kegg,$KEGG) or die $!;
#local $/="///";
#
#while(<KEGG>){
#	chomp;
#	next if /^$/;
#
#	my @lines=split /\n/;
#	my ($ens_id) = $_=~ /Ensembl:\s+(\w+)/;
#	if ($ens_id && $result{$ens_id}) {
#		($result{$ens_id}{"KEGG"}) = $_=~/ORTHOLOGY\s+(K\d+)\s+/;
#		($result{$ens_id}{"EC"}) = $_=~/ORTHOLOGY.+\[(EC:[0-9\-\.]+)\]/;
#		($result{$ens_id}{"Entrez_geneID"}) = $_=~/NCBI-GeneID: (\w+)/;
#		($result{$ens_id}{"UniProtAC"}) = $_=~/UniProt: ([0-9A-Za-z ]+)/;
#		$result{$ens_id}{"UniProtAC"}=~s/ /;/g if $result{$ens_id}{"UniProtAC"};
#	}
#}

#------------------------------------------------------------------------------


my %eggnog;
open my $egg, $EGG or die $!;
local $/="\n";
while(<$egg>){
	chomp;
	my ($gene,$egg,$class) = split /\t/;
	$result{$gene}{"eggNOG"} = $egg;
	$result{$gene}{"eggNOG Class"} = $class;
}
close $egg;

#------------------------------------------------------------------------------

#比对注释
if ($SWISS) {
	open (my $swiss,"$SWISS") or die $!;
	local $/="\n";
	<$swiss>;
	while (<$swiss>) {
		chomp;
		my ($gene,$anno_swiss)=(split/\t/)[0,6];
		$result{$gene}{'Swissprot'}=$anno_swiss;
	}
}
#------------------------------------------------------------------------------


open OUT,">$outdir/Annotation.xls";
my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "eggNOG Class", "eggNOG","Description");
#my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "EC",
#		 "eggNOG Class", "eggNOG", "Description", "UniProtAC", "NCBI_GI");
print OUT join("\t", @head)."\n";

my %sum;
my %gene_all;

open (my $gtf,$GTF) or die $!;
local $/="\n";
while (<$gtf>) {
	next if (/^$/ || /^#/);
	my @list=split/\t/;
	my ($gene_id)=$list[8]=~/gene_id\s+\"(.*?)\"/;

	if ($list[2]=~/gene/) {
		$result{$gene_id}{"Chromosome"}=$list[0];
		$result{$gene_id}{"Start Site"}=$list[3];
		$result{$gene_id}{"End Site"}=$list[4];
		$result{$gene_id}{"Direction"}=$list[6];
	}

	if ($list[2] eq "exon" && $result{$gene_id}) {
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
	if ($result{$gene}{'GO'}) {
		$result{$gene}{'GO'}=join(";",@{$result{$gene}{'GO'}});
	}

	print OUT join("\t", map { $result{$gene}{$_} || "-" } @head ),"\n";
	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "eggNOG", "Description");
#	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "EC", "eggNOG", "UniProtAC", "NCBI_GI");
}

open SUM,">$outdir/Annotation.stat";
print SUM "Database\tAnnotated\tPercent\n";
$sum{"Ensembl"}=$sum{"Gene ID"};
map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
	("GO", "KEGG", "eggNOG", "Description");
#map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
#	("GO", "KEGG", "EC", "eggNOG", "UniProtAC", "NCBI_GI");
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
		-i  <GTF>	input GTF file
		-GO  <GO>	emsemble dat file
		-GO_add  <GO>	blast2go result
		-KEGG  <KEGG>
		-EGG  <EGG>
		-SWISS  <SWISS>
		-o <outdir>	output dir
		-h		help

USAGE
	print $usage;
	exit;
}
