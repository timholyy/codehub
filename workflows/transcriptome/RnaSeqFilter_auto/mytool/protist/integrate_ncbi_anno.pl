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

my ($GO,$KEGG,$EGG,$NR,$SWISS,$ANNO_PRE,$outdir,$cds);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"GO:s"=>\$GO,
				"KEGG:s"=>\$KEGG,
				"EGG:s"=>\$EGG,
				"NR:s"=>\$NR,
				"SWISS:s"=>\$SWISS,
				"anno:s"=>\$ANNO_PRE,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($ANNO_PRE);
#######################################################################################
#Main
#######################################################################################

mkdir $outdir unless (-d $outdir);

my %result;

##注释文件含GO号
open (my $go,$GO) or die $!;
<$go>;
while (<$go>) {
	chomp;
	my ($gene,$goinfo)=(split/\t/)[0,1];
	my (@GO)=$goinfo=~/(GO:\d+)/g;
#	print "@GO\n";die;
	next if (!$GO);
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
#	my ($gene,$info)=(split/\t/)[0,8];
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
#
#	my ($NCBI_GI) = $_=~/NCBI-GeneID: (\w+)/;
#	my ($name)=$_=~/ENTRY\s+(.*?)\s+/;
#	$name=~s/HP/HP_/;
#	$name="gene-".$name;
#	print "$name\n";die;
#	if ($NCBI_GI) {
#		($result{$name}{"KEGG"}) = $_=~/ORTHOLOGY\s+(K\d+)\s+/;
#		($result{$name}{"EC"}) = $_=~/ORTHOLOGY.+\[(EC:[0-9\-\.]+)\]/;
#		($result{$name}{"UniProtAC"}) = $_=~/UniProt: ([0-9A-Za-z ]+)/;
#		$result{$name}{"UniProtAC"}=~s/ /;/g if $result{$name}{"UniProtAC"};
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
		$result{$gene}{"NR"} = $ncbi;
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
#my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "EC", "eggNOG Class", "eggNOG", "NR", "Swissprot");
my @head=("Gene ID", "Chromosome", "Start Site","End Site", "Direction", "Length", "Name", "GO", "KEGG", "eggNOG Class", "eggNOG", "NR", "Swissprot");
print OUT join("\t", @head)."\n";


open (my $anno_pre,"$ANNO_PRE") or die $!;
while (<$anno_pre>) {
	chomp;
	my @list=split/\t/;
	if ($result{$list[0]}{'GO'}) {
		$result{$list[0]}{'GO'}=join(";",@{$result{$list[0]}{'GO'}});
	}
	print OUT join("\t",$_, map { $result{$list[0]}{$_} || "-" } @head[7..$#head]),"\n";
}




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
		-anno  <anno_pre>	input anno_pre file
		-GO  <GO>
		-KEGG  <KEGG>
		-EGG  <EGG>
		-NR  <NR>
		-SWISS  <SWISS>
		-o <outdir>	output dir
		-h		help

USAGE
	print $usage;
	exit;
}
