#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($out_dir,$Annotation);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out_dir,
	"Annotation:s"=>\$Annotation,
) or &USAGE;
&USAGE unless ($Annotation and @ARGV);
$out_dir ||=".";
mkdir $out_dir unless(-d $out_dir);

open ANNO,$Annotation or die $!; 
my %gene;
while (<ANNO>) {
	chomp;
	my @c=(split /\t/)[0,5];
	$gene{$c[0]}=$c[1];
}
close ANNO;

my %read_count;
my %total;
my @samples;
foreach my $file (@ARGV){
	my $sample=basename($file);
	$sample=~s/\.read_count//;
	push @samples,$sample;
	open FILE,$file or die $!;
	while (<FILE>) {
		chomp;
		my @c=split /\t/;
		if( $gene{$c[0]}){
			$read_count{$c[0]}{$sample}=$c[1];
			$total{$sample}+=$c[1]/$gene{$c[0]};
		}
	}
	close FILE;
}

open READ_COUNT,">$out_dir/geneRead_count";
print READ_COUNT join("\t","Gene_ID",@samples)."\n";

open RPKM,">$out_dir/geneTPM";
print RPKM join("\t","Gene_ID",@samples)."\n";

open EXPR,">$out_dir/geneExpression.xls";
print EXPR join("\t","Gene_ID","Length",map {$_.":Read count\t".$_.":TPM"} @samples)."\n";

foreach my $gene (sort {$a cmp $b} keys %read_count) {
	my @tpm=map { my $tpm=eval{ $read_count{$gene}{$_}*(10**6)/$gene{$gene}/$total{$_}};
		die "read count of gene $gene in sample $_ is $read_count{$gene}{$_}, total read count of $_ is $total{$_}, gene length is $gene{$gene}, please check!\n" if $@;
		$tpm
	 } @samples;
	my @expr=map {join("\t",$read_count{$gene}{$_} , $read_count{$gene}{$_}*(10**6)/$gene{$gene}/$total{$_})} @samples;
	print READ_COUNT join("\t",$gene,map{$read_count{$gene}{$_}} @samples)."\n";
	print RPKM join("\t",$gene,@tpm)."\n";
	print EXPR join("\t",$gene,$gene{$gene},@expr)."\n";
}
close READ_COUNT;
close RPKM;
close EXPR;


sub USAGE {
        my $usage=<<"USAGE";
Usage:perl $0 -Annotation Annotation.txt sampleA.read_count sampleB.read_count [-o out_dir]
Description:Calculate fpkm of samples using read count from htseq-count
Options:
        -Annotation <file>	Annotation,with column 1 is gene name and column 6 is gene length,forced
        -o <dir>	output directory,optional,default "./"
        -h              help

USAGE
        print $usage;
        exit;
}
################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
