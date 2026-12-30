#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$dOut,$n);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				"n:s"=>\$n
				) or &USAGE;
&USAGE unless ($fIn and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
open (IN,$fIn) or die $!;
$/=">";
my %hash;
my %length;
my $total=0;
while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\n/,$_;
	my $name=shift @lines;
	$name=~s/(\S+).*/$1/;
	my $seq=join("",@lines);
	my $len=length $seq;
	$hash{$len}{$name}=$seq;
	$total++;
}
close IN;

$n||=int($total/10000)+1;

my @files;

for (my $i=0;$i<$n ;$i++) {
	my $f;
	open $f,">$dOut/$i.fa";
	push @files,$f;
	$f="";
}

my $count=0;

foreach my $len (sort{$b<=> $a} keys %hash) {
	foreach my $seq (keys %{$hash{$len}}) {
		my $t=$count % $n;
		my $file=$files[$t];
		print $file ">",$seq,"\n",$hash{$len}{$seq},"\n";
		$count++;
	}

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
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-n <interge> split file number

		-h		help

USAGE
	print $usage;
	exit;
}
