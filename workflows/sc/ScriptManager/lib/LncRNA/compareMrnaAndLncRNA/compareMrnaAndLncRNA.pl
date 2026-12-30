#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use PerlPackage::gtf_parser::gtf_parser;

use FindBin qw($Bin $Script);
use POSIX;
use Getopt::Long;
use Data::Dumper;
my $BEGIN_TIME=time();

my ($ref, $outdir, $lnc);
GetOptions(
	"help|?" =>\&USAGE,
	"ref:s"=>\$ref,
	"lnc:s"=>\$lnc,
	"o:s"=>\$outdir,
);
&USAGE unless ( $ref && $lnc);
$outdir ||=".";
mkdir $outdir unless -d $outdir;

my %stat;

#stat lncRNA
my $parser = PerlPackage::gtf_parser::gtf_parser->new(file=>$lnc);
while( my $gene=$parser->next_gene() ){
	#print Dumper($gene);
	my $transNum = scalar $gene->children();
	$stat{"transNum"}{$transNum > 10 ? ">10" : $transNum }{"lncRNA"} ++;
	foreach my $transcript ($gene->children()) {
		my $exonNum = scalar $transcript->children(type => "exon");
		$stat{"exonNum"}{$exonNum > 10 ? ">10" : $exonNum }{"lncRNA"} ++;	

		my $transLen;
		map { $transLen += $_->{"end"} - $_->{"start"} + 1 } ($transcript->children(type => "exon") );
		$stat{"transLen"}{ $transLen >= 5000 ? ">=5000" : floor($transLen/200)*200 }{"lncRNA"} ++;			
	}	
}

#stat mRNA
$parser = PerlPackage::gtf_parser::gtf_parser->new(file=>$ref);
while( my $gene=$parser->next_gene() ){
	# skip if gtf has gene_biotype attribute and gene_biotype is not equal to "protein_coding"
	next if $gene->{"attrs"}{"gene_biotype"} && ( $gene->{"attrs"}{"gene_biotype"} ne "protein_coding" );

	my $transNum = scalar $gene->children();
	$stat{"transNum"}{$transNum > 10 ? ">10" : $transNum }{"mRNA"} ++;
	foreach my $transcript ($gene->children()) {
		my $exonNum = scalar $transcript->children(type => "exon");
		$stat{"exonNum"}{$exonNum > 10 ? ">10" : $exonNum }{"mRNA"} ++;	

		my $transLen;
		map { $transLen += $_->{"end"} - $_->{"start"} + 1 } ($transcript->children(type => "exon") );
		$stat{"transLen"}{ $transLen >= 5000 ? ">=5000" : floor($transLen/200)*200 }{"mRNA"} ++;			
	}	
}

foreach my $type ("transNum", "transLen", "exonNum"){
	open OUT,">$outdir/$type.stat.txt";
	print OUT join("\t", "Scale", "mRNA", "lncRNA" ), "\n";
	foreach my $scale (sort { $a=~/>/ ? return 1 :
				  $b=~/>/ ? return -1 : $a<=>$b } keys %{$stat{$type}}){
		print OUT join("\t", $scale, map { $stat{$type}{ $scale }{$_} || 0 } ("mRNA", "lncRNA") ),"\n";	
	}
	close OUT;	
}

`Rscript $Bin/compareMrnaAndLncRNA.r -i $outdir/transNum.stat.txt -p $outdir/transNum --x_title Transcript_Number`;
`Rscript $Bin/compareMrnaAndLncRNA.r -i $outdir/transLen.stat.txt -p $outdir/transLen --x_title Transcript_Length --x_break_vjust 0.5 --x_break_angle 90`;
`Rscript $Bin/compareMrnaAndLncRNA.r -i $outdir/exonNum.stat.txt -p $outdir/exonNum --x_title Exon_Number`;

print STDOUT "\nDone. Total elapsed time : ", time()-$BEGIN_TIME,"s\n";

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  -ref reference.gtf -lnc lncRNA.gtf  -o outdir
Description:compare transcript length, transcript number per gene and exon number per transcript of lncRNA in lncRNA.gtf and mRNA in reference.gtf 
Options:
	-ref <file>	reference.gtf , forced
	-lnc <file>	lncRNA.gtf, forced
	-o <file>       output file, optional, default ./
	-h|help help

USAGE
        print$usage;
        exit;
}
