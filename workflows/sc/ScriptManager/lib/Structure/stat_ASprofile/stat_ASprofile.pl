#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();
my ($out_dir,$input);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        ) ;
&USAGE unless (@ARGV);
$out_dir||=".";
my @in=@ARGV;

my %summary;
my %type;
open R,">$out_dir/AS.summary";
foreach my $in (@in) {
	my $name=$in;
	$name=~s/.*\///sg;
	$name=~s/(\.as.nr)$//g;
	
	open IN,$in or die $!;
	while (<IN>) {
		chomp $_;
		next if(/^$/ || /event_id/);
		my @lines=split "\t",$_;
		$lines[1]=~s/_ON|_OFF//;
		$summary{$name}{$lines[1]}++;
		$type{$lines[1]}=1;
	}
	close IN;
}
print R join("\t","Sample","AS_type","num"),"\n";
foreach my $sample (sort keys %summary) {
	foreach my $type (sort keys %type) {
		print R join("\t",$sample,$type,$summary{$sample}{$type}||0),"\n";
	}
}
close R;

`Rscript $Bin/ASprofile.plot.r $out_dir/AS.summary $out_dir`;
#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################
sub USAGE {
	my $usage=<<"USAGE";
Usage: perl $0 sample1.as.nr sample2.as.nr sample3.as.nr ... [ -o outdir ]
Options:
	-o <file>	output dir, optional,default ./
	-h		help
USAGE
	print $usage;
	exit;
}
