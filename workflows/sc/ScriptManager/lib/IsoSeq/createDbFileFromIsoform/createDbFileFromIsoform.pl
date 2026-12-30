#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Getopt::Long;

my ($ref, $gtf, $matchAnnot_result, $novel_anno, $known_anno, $out_dir);
GetOptions(
        "help|?" =>\&USAGE,
	"ref:s"=>\$ref,
        "gtf:s"=>\$gtf,
	"m:s"=>\$matchAnnot_result,
	"novel_anno:s"=>\$novel_anno,
	"known_anno:s"=>\$known_anno,
	"o:s"=>\$out_dir,
);
&USAGE unless ($ref and $gtf and $novel_anno and $known_anno);
$out_dir ||=".";
mkdir $out_dir unless -d $out_dir;

#merge gtf
`perl $Bin/merge_isoform_ref_gtf.pl -ref $ref -gtf $gtf -matchAnnot $matchAnnot_result -o $out_dir/merged.gtf`;

#GTF.bed
`$PATH_IN_ENV->{'gtfToGenePred'} $out_dir/merged.gtf $out_dir/genePred`;
`$PATH_IN_ENV->{'genePredToBed'} $out_dir/genePred $out_dir/GTF.bed`;

#merge annotation
`awk -F "\t" '{print \$1"\t"\$2"\t"\$3"\t"\$4"\t"\$5"\t"\$6"\t-\t"\$7"\t"\$8"\t-\t"\$9"\t"\$10"\t-\t"\$11"\t"\$12 }' $novel_anno | grep -v "Gene ID" > $out_dir/tmp`;
`cat $known_anno $out_dir/tmp > $out_dir/Annotation.merge.xls`;

#stat annotation
open IN,"$out_dir/Annotation.merge.xls" or die $!;
my %stat;
my $head=<IN>;
die "ERROR:There is no head in $known_anno\n" unless $head=~/Gene ID/;
chomp $head;
my @heads=split "\t",$head;
while (<IN>) {
        chomp;
	my @c=split "\t",$_;
	for (my $i=7;$i < @heads;$i++) {
		next if $heads[$i] eq "eggNOG Class" or $heads[$i] eq "Description";
		$stat{$heads[$i]}++ unless($c[$i] eq '-' );
        }
	$stat{"Ensembl"}++;
}

open OUT,">$out_dir/annotation.stat";
print OUT join("\t","Database","Number","Percentage"),"\n";
foreach my $h (keys %stat){
	print OUT join("\t",$h,$stat{$h},int($stat{$h}/$stat{"Ensembl"}*10000)/100),"\n" if $stat{$h}!=0;
}
close OUT;

sub USAGE {
        my $usage=<<"USAGE";
Description: generate mereged gtf/annotation/GTF.bed from isoform and known genes for download analysis
Usage:perl $0 [-options]
Options:
        -ref <file>	reference.gtf, forced
	-gtf <file>	isoform.gtf, forced
	-m <file>	matchAnnot_result, forced
	-novel_anno <file>	Annotation.novel.xls, forced
	-known_anno <file>	Annotation.xls, forced
	-o <dir>	out directory, optional
        -h              help
USAGE
        print $usage;
        exit;
}
