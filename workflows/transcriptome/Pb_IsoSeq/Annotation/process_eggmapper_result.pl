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
my ($fIn,$dOut,$database,$cut,$fmt,$cpu);

GetOptions(
				"help|?" =>\&USAGE,
				"od:s"=>\$dOut,
				"i:s"=>\$fIn,
				) or &USAGE;
&USAGE unless ($fIn and $dOut ) ;
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
mkdir $dOut."/GO" unless(-d $dOut."/GO");
mkdir $dOut."/eggNOG" unless(-d $dOut."/eggNOG");

open GO,">$dOut/GO/b2g_result" ;
open NOG,">$dOut/eggNOG/eggNOG.result" ;

my %eggnog_count;
map{$eggnog_count{$_}=0}("A".."Z");

open IN,$fIn or die $!;
while (<IN>) {
	chomp $_;
	next if(/^\#/||/^$/);
	my @lines=split "\t",$_;
	if ($lines[5]=~/\S/) {
		$lines[5]=~s/,//;
		print GO $lines[0],"\t",$lines[5],"\n";
	}
	if ($lines[9]=~/\S/) {
		if (!defined $lines[11]){
			$lines[11]="S";
#			die;

		}
		$lines[11]=~s/\W//g;
		print NOG $lines[0],"\t",$lines[9],"\t",$lines[11]||"-","\n";
		map{$eggnog_count{$_}++}(split "",$lines[11]);
	}
	


}
close IN;
my $categore_stat=<<"STAT";
Description	number	category
A:RNA processing and modification	$eggnog_count{"A"}	A
B:Chromatin structure and dynamics	$eggnog_count{"B"}	B
C:Energy production and conversion	$eggnog_count{"C"}	C
D:Cell cycle control, cell division, chromosome partitioning	$eggnog_count{"D"}	D
E:Amino acid transport and metabolism	$eggnog_count{"E"}	E
F:Nucleotide transport and metabolism	$eggnog_count{"F"}	F
G:Carbohydrate transport and metabolism	$eggnog_count{"G"}	G
H:Coenzyme transport and metabolism	$eggnog_count{"H"}	H
I:Lipid transport and metabolism	$eggnog_count{"I"}	I
J:Translation, ribosomal structure and biogenesis	$eggnog_count{"J"}	J
K:Transcription	$eggnog_count{"K"}	K
L:Replication, recombination and repair	$eggnog_count{"L"}	L
M:Cell wall/membrane/envelope biogenesis	$eggnog_count{"M"}	M
N:Cell motility	$eggnog_count{"N"}	N
O:Posttranslational modification, protein turnover, chaperones	$eggnog_count{"O"}	O
P:Inorganic ion transport and metabolism	$eggnog_count{"P"}	P
Q:Secondary metabolites biosynthesis, transport and catabolism	$eggnog_count{"Q"}	Q
R:General function prediction only	$eggnog_count{"R"}	R
S:Function unknown	$eggnog_count{"S"}	S
T:Signal transduction mechanisms	$eggnog_count{"T"}	T
U:Intracellular trafficking, secretion, and vesicular transport	$eggnog_count{"U"}	U
V:Defense mechanisms	$eggnog_count{"V"}	V
W:Extracellular structures	$eggnog_count{"W"}	W
X:Undetermined	$eggnog_count{"X"}	X
Y:Nuclear structure	$eggnog_count{"Y"}	Y
Z:Cytoskeleton	$eggnog_count{"Z"}	Z
STAT

close NOG;
open STAT,">$dOut/eggNOG/eggNOG.catogery.txt";
print STAT $categore_stat,"\n";
close STAT;
`Rscript $Bin/eggNOG/eggnog.r $dOut/eggNOG/eggNOG.catogery.txt $dOut/eggNOG/eggNOG.catogery.pdf`;
`Rscript $Bin/eggNOG/eggnog.r $dOut/eggNOG/eggNOG.catogery.txt $dOut/eggNOG/eggNOG.catogery.png`;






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

sub max{#&max(lists or arry);
	#求列表中的最大值
	my $max=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$max=$max>$temp?$max:$temp;
	}
	return $max;
}

################################################################################################################

sub min{#&min(lists or arry);
	#求列表中的最小值
	my $min=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$min=$min<$temp?$min:$temp;
	}
	return $min;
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
      Modify:	
 Description:	This program is used to ......
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-od <file>	output directory,optional

		-db <> 

		-fmt
		
		-cut <string>

		-h		help

USAGE
	print $usage;
	exit;
}
