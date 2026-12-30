#!perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($out, $in, $chr_list);
GetOptions(
	"help|?" =>\&USAGE,
	"i:s" =>\$in,
	"c:s" =>\$chr_list,
	"o:s"=>\$out,
);
&USAGE unless ( $in && $chr_list && $out);

my %chr_list;
open CHR, $chr_list or die $!;
while (<CHR>) {
	chomp;
	next if /^$/;
	$chr_list{$_}=1;
}
close CHR;


if($in =~ /gz$/){
	open IN,"gunzip -dc $in|" or die $!;
}else{
	 open IN, $in or die $!;
}
open OUT, ">$out";
 while (<IN>) {
 	chomp;
 	next if /^$/;

	 if(/^>/){ # if a line starts with >, $in must be hrds, else cytoband download from UCSC
		my ($chr, $end)=(split /\t/)[0,1];
		$chr =~s/>//g;
		next unless $chr_list{$chr};
		$end=~s/\/len=//;

		my $start=int($end/20); # wanglingping said that this line is to split a chromosome into 2 parts, and assign them different color
		print OUT join("\t", $chr, 0, $start, "start", "gpos25"), "\n"; 
		print OUT join("\t", $chr, $start, $end, "end", "stalk"), "\n";
	 }else{
		my ($chr, $end)=(split /\t/)[0, 2];
		$chr =~s/^chr//;
		next unless $chr_list{$chr};
		print OUT $_."\n";
	 }
 }
 close IN;
 close OUT;

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -i cytoband.txt -c chr_list -o out
Options:
	-o <file>	output file, forced
	-i <file>	cytoband.txt or hrds.txt, forced
	-c <file>	chr_list, one chromosome per line, forced
	-h|help         help
USAGE
        print $usage;
        exit;
}
