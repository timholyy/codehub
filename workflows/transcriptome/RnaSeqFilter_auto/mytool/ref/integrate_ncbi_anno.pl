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

my ($GTF,$GFF,$GO,$KEGG,$EGG,$NR,$SWISS,$cds,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i1:s"=>\$GTF,
				"i2:s"=>\$GFF,
				"GO:s"=>\$GO,
				"KEGG:s"=>\$KEGG,
				"EGG:s"=>\$EGG,
				"NR:s"=>\$NR,
				"SWISS:s"=>\$SWISS,
				"cds:s"=>\$cds,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($GTF);
#######################################################################################
#Main
#######################################################################################

mkdir $outdir unless (-d $outdir);

my %result;

##比对注释
open (my $go,$GO) or die $!;
<$go>;
while (<$go>) {
	chomp;
	my ($gene,$goinfo)=(split/\t/)[0,1];
	my (@GO)=$goinfo=~/(GO:\d+)/g;
	next if (!@GO);
	push @{$result{$gene}{'GO'}},@GO;
}


=pod
open (my $go,$GO) or die $!;
while (<$go>) {
	chomp;
	next if (/^#/);
	next if (/^$/);
	my @list=split/\t/;
	if ($list[2]=~/CDS/) {
		my ($gene)=$list[8]=~/Parent=(.*?);/;
		my ($EC)=$list[8]=~/EC_number=(.*?);/;
		my @go=$list[8]=~/(GO:\d+)/g;

		$result{$gene}{'EC'}=$EC;
		push @{$result{$gene}{'GO'}},@go;
	}
}
=cut




##比对注释或下载，若为下载，需要name转换为ID

#open (my $go,$GO) or die $!;
#local $/="\n";
#while (<$go>) {
#	chomp;
#	my ($gene,$go_id)=split/\t/;
#
#	push @{$result{$gene}{'GO'}},$go_id;
#}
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
#	my ($gene,$info)=(split/\t/)[0,1];
#	next if (!$info);
#	my ($k_id)=$info=~/(K\d\d\d+)/;
#	next if (!$k_id);
#	$result{$gene}{'KEGG'}=$k_id;
#}



##网站下载

#open (my $kegg,$KEGG) or die $!;
#local $/="///";
#
#while (<$kegg>) {
#	chomp;
#	next if /^$/;
#
#	my @lines=split /\n/;
#	next unless ($_=~/ORTHOLOGY\s+(K\d+)\s+/);
#
#	my ($NCBI_GI) = $_=~/NCBI-GeneID: (\d+)/;
#	my ($entry)=$_=~/ENTRY\s+(.*?)\s+/;
#
#	if ($NCBI_GI) {
#		my ($ko)=$_=~/ORTHOLOGY\s+(K\d+)\s+/;
##		print "$NCBI_GI\t$ko\n";
#		($result{$NCBI_GI}{"KEGG"}) = $_=~/ORTHOLOGY\s+(K\d+)\s+/;
#		($result{$NCBI_GI}{"EC"}) = $_=~/ORTHOLOGY.+\[(EC:[0-9\-\.]+)\]/;
#		($result{$NCBI_GI}{"UniProtAC"}) = $_=~/UniProt: ([0-9A-Za-z ]+)/;
#		$result{$NCBI_GI}{"UniProtAC"}=~s/ /;/g if $result{$NCBI_GI}{"UniProtAC"};
#	}
#}


#------------------------------------------------------------------------------


my %eggnog;
if ($EGG) {
	open my $egg, $EGG or die $!;
	local $/="\n";
	while(<$egg>){
		chomp;
		my ($gene,$egg,$class) = split /\t/;
		$result{$gene}{"eggNOG"} = $egg;
		$result{$gene}{"eggNOG Class"} = $class;
	}
	close $egg;
}
#------------------------------------------------------------------------------

##客户注释过NR
#open my $nr, $NR or die $!;
#local $/="\n";
#while(<$nr>){
#	chomp;
#	my ($gene,$ncbi)=(split/\t/)[0,2];
#	$result{$gene}{"NR"} = $ncbi;
#}
#close $nr;


#比对注释
if ($NR) {
	open my $nr, $NR or die $!;
	local $/="\n";
	<$nr>;
	while(<$nr>){
		chomp;
		my ($gene,$ncbi)=(split/\t/)[0,1];
		$result{$gene}{"Description"} = $ncbi;
	}
	close $nr;
}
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

#description
if ($cds) {
	open (my $fcds,"$cds") or die $!;
	local $/=">";
	<$fcds>;
	while (<$fcds>) {
		chomp;
		my ($nameline,$seqline)=split/\n/,$_,2;
		my ($gene,$protein)=$nameline=~/gene=(.*?)].*protein=(.*?)]/;

		if ($gene && $protein) {
			$result{$gene}{'Description'}=$protein;
		}
	}
}
#------------------------------------------------------------------------------


open OUT,">$outdir/Annotation.xls";
#my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "Swissprot");
my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "Swissprot", "eggNOG Class", "eggNOG","Description");
#my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "EC",
#		 "eggNOG Class", "eggNOG", "NR", "UniProtAC", "NCBI_GI");
#my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "EC",
#		 "eggNOG Class", "eggNOG", "Description", "UniProtAC");
print OUT join("\t", @head)."\n";

my %sum;
my %gene_all;

if ($GFF) {
	open (my $gff,$GFF) or die $!;
	local $/="\n";
	while (<$gff>) {
		next if (/^$/ || /^#/);
		my @list=split/\t/;
		if ($list[2]=~/gene/) {
			my ($gene_id,$db_geneid,$gene_name,$protein_id);
			($gene_id)=$list[8]=~/ID=(.*?);/;
			($db_geneid)=$list[8]=~/Dbxref=GeneID:(\d+)/;
			($gene_name)=$list[8]=~/Name=(.*?);/;
			($protein_id)=$list[8]=~/proteinId=(.*?);/;
			$gene_id=~s/gene-//g;
			if ($protein_id) {
	#			$result{$gene_id}{'Name'}=$gene_name;
				if ($result{$protein_id}{'GO'}) {
					@{$result{$gene_id}{"GO"}}=@{$result{$protein_id}{"GO"}};
				}
			}
			if ($db_geneid) {
				$result{$gene_id}{"NCBI_GI"}=$db_geneid;
				if ($result{$db_geneid}) {
					$result{$gene_id}{"KEGG"}=$result{$db_geneid}{"KEGG"};
					$result{$gene_id}{"EC"}=$result{$db_geneid}{"EC"};
					$result{$gene_id}{"UniProtAC"}=$result{$db_geneid}{"UniProtAC"};
				}
			}
		}
	}
}

open (my $gtf,$GTF) or die $!;
local $/="\n";
while (<$gtf>) {
	next if (/^$/ || /^#/);
	my @list=split/\t/;
	my ($gene_id)=$list[8]=~/gene_id\s+\"(.*?)\"/;
	my ($gene_name)=$list[8]=~/gene\s+\"(.*?)\"/;

	if ($list[2]=~/gene/) {
		my ($db_geneid)=$list[8]=~/db_xref\s+\"GeneID:(\d+)\"/;
		if ($db_geneid) {
			$result{$gene_id}{"NCBI_GI"}=$db_geneid;
			if ($result{$db_geneid}) {
				$result{$gene_id}{"KEGG"}=$result{$db_geneid}{"KEGG"};
				$result{$gene_id}{"EC"}=$result{$db_geneid}{"EC"};
				$result{$gene_id}{"UniProtAC"}=$result{$db_geneid}{"UniProtAC"};
			}
		}

		$result{$gene_id}{"Gene ID"}=$gene_id;
		$result{$gene_id}{"Chromosome"}=$list[0];
		$result{$gene_id}{"Start Site"}=$list[3];
		$result{$gene_id}{"End Site"}=$list[4];
		$result{$gene_id}{"Direction"}=$list[6];
		if ($list[8]=~/gene_biotype \"protein_coding\"/) {
			$gene_all{$gene_id}=1;
		}
	}

	if ($gene_name) {
		$result{$gene_id}{"Name"}=$gene_name;
	}

	if ($list[2] eq "exon" && $result{$gene_id}) {
		my $exon_len=$list[4]-$list[3]+1;
		map {$result{$gene_id}{"Len"}{$_}=1} ($list[3]..$list[4]);
	}

	if ($list[2] eq "CDS" && $result{$gene_id}) {
		my $exon_len=$list[4]-$list[3]+1;
		map {$result{$gene_id}{"Len"}{$_}=1} ($list[3]..$list[4]);
	}

#	if ($list[2] eq "CDS" && $result{$gene_id}{"Gene ID"}) {
#		$gene_all{$gene_id}=1;
#	}
}


for my $gene (sort {$a cmp $b} keys %result) {
#	next if (!$gene_all{$gene});

	if ($result{$gene}{'GO'}) {
		$result{$gene}{'GO'}=join(";",@{$result{$gene}{'GO'}});
	}
	if ($result{$gene}{'Len'}) {
		my $length=scalar(keys %{$result{$gene}{'Len'}});
		$result{$gene}{'Length'}=$length;
	}else{
		print "NO length: $gene\n";
		next;
	}

	print OUT join("\t", map { $result{$gene}{$_} || "-" } @head ),"\n";
#	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "Swissprot");
	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "eggNOG", "Swissprot","Description");
#	map { $sum{$_}++ if $result{$gene}{$_} && $result{$gene}{$_} ne "-" } ("Gene ID", "GO", "KEGG", "EC", "eggNOG", "Description", "UniProtAC", "NCBI_GI");
}


open SUM,">$outdir/Annotation.stat";
print SUM "Database\tAnnotated\tPercent\n";
$sum{"Ensembl"}=$sum{"Gene ID"};
#map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
#	("GO", "KEGG", "Swissprot");
map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
	("GO", "KEGG", "eggNOG", "Swissprot","Description");
#map { print SUM join("\t", $_, $sum{$_} || 0, 100*substr($sum{$_}/$sum{"Gene ID"},0,6) ),"\n" } 
#	("GO", "KEGG", "EC", "eggNOG", "Description", "UniProtAC", "NCBI_GI");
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
		-i1  <anno_pre>	input GTF file
		-i2  <anno_pre>	input GFF file
		-GO  <GO>
		-KEGG  <KEGG>
		-EGG  <EGG>
		-NR  <NR>	nr.tophit
		-SWISS  <SWISS>
		-cds  <CDS>
		-o <outdir>	output dir
		-h		help

USAGE
	print $usage;
	exit;
}
