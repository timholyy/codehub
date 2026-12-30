#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$dOut,$member,$funccat);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				"m:s"=>\$member,
				"f:s"=>\$funccat,
				) or &USAGE;
&USAGE unless ($fIn and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my $eggDB="/YZGROUP/personalbio/transcriptome/work/wanglp/Database/eggNOG/";
$member||="$eggDB/all.members.txt";
$funccat||="$eggDB/all.funccat.txt";
mkdir $dOut unless(-d $dOut);

if (!-f $member) {
	print "can not find all.member.txt ,please check the eggNOG database dir \n";
	return;
}
if (!-f $funccat) {
	print "can not find all.funccat.txt ,please check the eggNOG database dir \n";
	return;
}
open ME,$member or die $!;
my %mem;
while (<ME>) {
	chomp;
	next if(/^$/);
	my @lines=split /\s+/,$_;
	$mem{$lines[1]}=$lines[0];
}
close ME;
open FUN,$funccat or die $!;
my %fun;
while (<FUN>) {
	chomp;
	next if(/^$/);
	my @lines=split /\s+/,$_;
	$fun{$lines[0]}=$lines[1];
}
close FUN;
open (IN,$fIn) or die $!;
my %nog;
while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\s+/,$_;
	if (! exists $mem{$lines[1]}) {
		next;
	}
	#if(! $mem{$lines[1]} =~ /COG/){
	#	print "$mem{$lines[1]}\n";
	#	next;
	#}
	foreach my $temp(split(";",$mem{$lines[1]})){
	#	if($mem{$lines[1]}=~/COG/){
			$nog{$lines[0]}{"mem"}{$temp}=1;
	#	}else{
	#		print "$mem{$lines[1]}\n";
	#		next;
	#	}
	}
#	$nog{$lines[0]}{"mem"}{$mem{$lines[1]}}=1;
	next unless(exists $fun{$mem{$lines[1]}});
	#print $mem{$lines[1]},"\n",$fun{$mem{$lines[1]}},"\n";
	my @cc=split '',$fun{$mem{$lines[1]}};
	map {$nog{$lines[0]}{"fun"}{$_}=1;}@cc;
}
close IN;
open NOG,">$dOut/eggNOG.result";
my %categore;
map{$categore{$_}=0}("A".."Z");
foreach my $key (keys %nog) {
	print NOG $key,"\t",join(";",keys %{$nog{$key}{"mem"}}),"\t",join("",keys %{$nog{$key}{"fun"}}),"\n";
	map{$categore{$_}++}(keys %{$nog{$key}{"fun"}});
}
my $categore_stat=<<"STAT";
Description	number	category
A:RNA processing and modification	$categore{"A"}	A
B:Chromatin structure and dynamics	$categore{"B"}	B
C:Energy production and conversion	$categore{"C"}	C
D:Cell cycle control, cell division, chromosome partitioning	$categore{"D"}	D
E:Amino acid transport and metabolism	$categore{"E"}	E
F:Nucleotide transport and metabolism	$categore{"F"}	F
G:Carbohydrate transport and metabolism	$categore{"G"}	G
H:Coenzyme transport and metabolism	$categore{"H"}	H
I:Lipid transport and metabolism	$categore{"I"}	I
J:Translation, ribosomal structure and biogenesis	$categore{"J"}	J
K:Transcription	$categore{"K"}	K
L:Replication, recombination and repair	$categore{"L"}	L
M:Cell wall/membrane/envelope biogenesis	$categore{"M"}	M
N:Cell motility	$categore{"N"}	N
O:Posttranslational modification, protein turnover, chaperones	$categore{"O"}	O
P:Inorganic ion transport and metabolism	$categore{"P"}	P
Q:Secondary metabolites biosynthesis, transport and catabolism	$categore{"Q"}	Q
R:General function prediction only	$categore{"R"}	R
S:Function unknown	$categore{"S"}	S
T:Signal transduction mechanisms	$categore{"T"}	T
U:Intracellular trafficking, secretion, and vesicular transport	$categore{"U"}	U
V:Defense mechanisms	$categore{"V"}	V
W:Extracellular structures	$categore{"W"}	W
X:Undetermined	$categore{"X"}	X
Y:Nuclear structure	$categore{"Y"}	Y
Z:Cytoskeleton	$categore{"Z"}	Z
STAT

close NOG;
open STAT,">$dOut/eggNOG.catogery.txt";
print STAT $categore_stat,"\n";
close STAT;
`Rscript --vanilla $Bin/eggnog.r $dOut/eggNOG.catogery.txt $dOut/eggNOG.catogery.pdf`;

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
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-o <dir>	output directory,optional

		-h		help

USAGE
	print $usage;
	exit;
}
