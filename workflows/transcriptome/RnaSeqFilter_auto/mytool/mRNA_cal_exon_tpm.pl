#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($out_dir,$exonGFF);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out_dir,
	"exonGFF:s"=>\$exonGFF,
) or &USAGE;
&USAGE unless ($exonGFF and @ARGV);
$out_dir ||=".";
mkdir $out_dir unless(-d $out_dir);

open GFF,$exonGFF or die $!; 
my %exon;
while (<GFF>) {
	chomp;
	next if (/^#|^\n/);
	my @list=split/\t/,$_;
	if ($list[2] eq "exonic_part") {
		my ($exon_id,$gene_id)=$list[8]=~/exonic_part_number\s+\"(.*?)\".*gene_id\s+\"(.*?)\"/;
		my $length=$list[4]-$list[3]+1;
		$exon{$gene_id.":".$exon_id}=$length;
	}
}
close GFF;

my %read_count;
my %total;
my @samples;

foreach my $file (@ARGV){
	my $sample=basename($file);
	$sample=~s/\.counts//;
	push @samples,$sample;
	open FILE,$file or die $!;
	while (<FILE>) {
		chomp;
		my @c=split /\t/;
		if( $exon{$c[0]}){
			$read_count{$c[0]}{$sample}=$c[1];
			$total{$sample}+=$c[1]/$exon{$c[0]};
		}
	}
	close FILE;
}

open READ_COUNT,">$out_dir/exonRead_count";
print READ_COUNT join("\t","Exon_ID",@samples)."\n";

open TPM,">$out_dir/exonTPM";
print TPM join("\t","Exon_ID",@samples)."\n";

open EXPR,">$out_dir/exonExpression.xls";
print EXPR join("\t","Exon_ID","Length",map {$_.":Read count\t".$_.":TPM"} @samples)."\n";

foreach my $exon (sort {$a cmp $b} keys %read_count) {
	my @tpm=map { my $tpm=eval{ $read_count{$exon}{$_}*(10**6)/$exon{$exon}/$total{$_}};
		die "read count of exon $exon in sample $_ is $read_count{$exon}{$_}, total read count of $_ is $total{$_}, exon length is $exon{$exon}, please check!\n" if $@;
		$tpm
	 } @samples;
	my @expr=map {join("\t",$read_count{$exon}{$_} , $read_count{$exon}{$_}*(10**6)/$exon{$exon}/$total{$_})} @samples;
	print READ_COUNT join("\t",$exon,map{$read_count{$exon}{$_}} @samples)."\n";
	print TPM join("\t",$exon,@tpm)."\n";
	print EXPR join("\t",$exon,$exon{$exon},@expr)."\n";
}
close READ_COUNT;
close TPM;
close EXPR;

sub USAGE {
        my $usage=<<"USAGE";
Usage:perl $0 -Annotation Annotation.txt sampleA.read_count sampleB.read_count [-o out_dir]
Description:Calculate fpkm of samples using read count from htseq-count
Options:
        -exonGFF <file>	DEXSeq.gff,forced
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
