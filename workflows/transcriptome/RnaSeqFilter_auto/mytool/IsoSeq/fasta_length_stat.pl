#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use POSIX;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($input,$min_limit,$max_limit,$out_dir);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out_dir,
	"min_limit:s"=>\$min_limit,
	"max_limit:s"=>\$max_limit,
	"i:s"=>\$input,
) or &USAGE;
$out_dir||=".";
mkdir $out_dir unless -d $out_dir;
$min_limit||=0;
$max_limit||=10000;
&USAGE unless ($input);
# ------------------------------------------------------------------
# Main
# ------------------------------------------------------------------

my %stat;
open FA,$input or die $!;
$/=">";
my @len;
my $gc;
while (<FA>) {
	chomp;
	next if (/^$/);
	my @lines=split /\n/,$_;
	my $seqname=shift @lines;
	my $seq=join('',@lines);
	$stat{"Total Length (bp)"}+=length($seq);
	push @len,length($seq);
	$gc+=()=$seq=~/g|c/gi;
	if (floor(length($seq)/1000) >= 10) {
		$stat{"Dis"}{">10000"}++;
	}else{
		$stat{"Dis"}{floor(length($seq)/200)}++;
	}
}
($stat{"N50 (bp)"},$stat{"N50 Sequence No."},$stat{"Max. Length (bp)"})=&N50($stat{"Total Length (bp)"},@len);
($stat{"N90 (bp)"},$stat{"N90 Sequence No."})=&N90($stat{"Total Length (bp)"},@len);
$stat{"GC%"}=sprintf("%.2f",$gc*100/$stat{"Total Length (bp)"});
$stat{"Mean Length (bp)"}=$stat{"Total Length (bp)"}/scalar(@len);
$stat{"Sequence Number"}=scalar(@len);
close FA;

mkdir $out_dir unless(-d $out_dir);
open STAT,">$out_dir/summary.xls";
print STAT "\tNumber\n";
foreach my $base ("Total Length (bp)","Sequence Number","Max. Length (bp)","Mean Length (bp)","N50 (bp)","N50 Sequence No.","N90 (bp)","N90 Sequence No.","GC%") {
	print STAT $base."\t".$stat{$base}."\n";
}
close STAT;
open DIS,">$out_dir/Length.Distribution.xls";
print DIS "Length\tNumber\n";
for (my $i=1;$i < 50; $i++) {
	print DIS $i*200,":",$i*200+199,"\t",$stat{"Dis"}{$i}||0,"\n";
}
print DIS ">10000\t",$stat{"Dis"}{">10000"}||0,"\n";
close DIS;

`Rscript $Bin/length.r $out_dir/Length.Distribution.xls $out_dir`;


######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
sub N50{     #&N50(\@len,$total_len)
	my @len=sort{$b<=>$a}@_[1..$#_];
	my $len_t;
	for (my $i=0;$i<@len ;$i++) {
		$len_t+=$len[$i];
		if ($len_t > $_[0]*0.5 ) {
			return ($len[$i],$i,$len[0]);
		}
	}
}
sub N90{     #&N50(\@len,$total_len)
	my @len=sort{$b<=>$a}@_[1..$#_];
	my $len_t;
	for (my $i=0;$i<@len ;$i++) {
		$len_t+=$len[$i];
		if ($len_t > $_[0]*0.9) {
			return ($len[$i],$i);
			
		}
	}
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
Description: stat sequence length distribution of DNA fasta file	
Usage:perl $0 -i input.fa [-o out_dir]
Options:
	-i <file>	fasta format,forced
	-o <dir>	output directory,optional
	-h		help
USAGE
	print $usage;
	exit;
}
