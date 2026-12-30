#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Data::Dumper;

my ($novel_anno,$noann,$out);
GetOptions(
        "help|h" =>\&USAGE,
        "out:s"=>\$out,
        "novel_anno:s"=>\$novel_anno,
        "noann=s"=>\$noann,
);
&USAGE unless ($novel_anno && $out && $noann);

open NOANN,$noann or die $!;
my %noann;
while(<NOANN>){
        chomp;
        next if /^Isoform/;
        my @c=split /\t/;
        $noann{$c[0]}{"chr"}=$c[1];
        $noann{$c[0]}{"start"}=$c[2];
        $noann{$c[0]}{"strand"}=$c[3];
        $noann{$c[0]}{"end"}= $noann{$c[0]}{"start"}-1;
        my @CIGAR =$c[4]=~/(\d+)[MND]/g;
        map {$noann{$c[0]}{"end"}+=$_}@CIGAR;
}

open NO,$novel_anno or die $!;
open OUT,">$out";
print OUT "Gene ID\tChromosome\tStart Site\tEnd Site\tDirection\tLength\tGO\tKEGG\teggNOG Class\teggNOG\tNCBI_GI\tUniProtID\n";
while(<NO>){
        chomp;
        next if /Unigene ID/;
        my @c=split /\t/;
        print OUT join("\t",$c[0],$noann{$c[0]}{"chr"}||"-",
                                $noann{$c[0]}{"start"}||"-",
                                $noann{$c[0]}{"end"}||"-",
                                $noann{$c[0]}{"strand"}||"-",
                                $c[1],$c[2],$c[3],$c[5],$c[4],$c[7],$c[6])."\n";
}
close OUT;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -novel_anno Annotation.result.xls -noann mapped_isoforms_without_annotation.txt -out Annotation.xls
Description:merge reference gtf and novel annotation
Options:
        -novel_anno <file>      novel Annotation, forced
        -noann <file>   mapped_isoforms_without_annotation.txt,forced
        -out <file>     out file, forced
        -h|help help
USAGE
        print$usage;
        exit;
}
