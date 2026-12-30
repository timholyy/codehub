#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use PerlPackage::gtf_parser::gtf_parser;
use Data::Dumper;
use Getopt::Long;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($ref, $lnc, $out, $anno);

GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out,
	"r:s"=>\$ref,
	"lnc:s"=>\$lnc,
	"a:s"=>\$anno,
) or &USAGE;
&USAGE unless ($ref and $out and $lnc and $anno);

my %anno;
open ANNO, $anno or die $!;
my $head =<ANNO>;
chomp $head;
my @head = split /\t/,$head;
@head = map { s/\s//g; $_ = ucfirst($_); s/^/mRNAGene/; $_ } @head[6..$#head];
while(<ANNO>){
	chomp;
	my ($gene, undef, undef, undef, undef, undef, @c) = split /\t/;
	$anno{$gene} = join("\t", @c);
}
close ANNO;

my $parser=PerlPackage::gtf_parser::gtf_parser->new(file=>$ref);
my %mRNA;
#my %limit;
while( my $gene=$parser->next_gene() ){
	next unless $gene->{"attrs"}{"gene_biotype"} eq "protein_coding";
	#$limit{$gene->{"seqname"}}{"min"} = !$limit{$gene->{"seqname"}}{"min"} || $limit{$gene->{"seqname"}}{"min"} > $gene->{"start"} ? 
	#					$gene->{"start"} : $limit{$gene->{"seqname"}}{"min"};
	#$limit{$gene->{"seqname"}}{"max"} = !$limit{$gene->{"seqname"}}{"max"} || $limit{$gene->{"seqname"}}{"max"} < $gene->{"end"} ?
        #                                        $gene->{"end"} : $limit{$gene->{"seqname"}}{"max"};

        $mRNA{$gene->{"seqname"}}{$gene->{"gene_id"}}{"start"} = $gene->{"start"};
	$mRNA{$gene->{"seqname"}}{$gene->{"gene_id"}}{"end"} = $gene->{"end"};
	$mRNA{$gene->{"seqname"}}{$gene->{"gene_id"}}{"anno"} = $anno{$gene->{"gene_id"}};
	$mRNA{$gene->{"seqname"}}{$gene->{"gene_id"}}{"pos"} = "$gene->{'seqname'}\[$gene->{'strand'}\]$gene->{'start'}-$gene->{'end'}";
}

=pod
my %scale;
foreach my $chr (keys %limit){
	if($limit{$chr}{"max"} - $limit{$chr}{"min"} >10*10000){
		if($limit{$chr}{"max"} - $limit{$chr}{"min"} >10*10000){
			map { $scale{$chr}{  } }
		}
		map { $scale{$chr}{  } }
	}
}
=cut

open OUT, ">$out";
print OUT join("\t", "lncRNAGeneID", "mRNAGeneID", "lncRNATranscriptID", "Distance", "lncRNAGenePos", "mRNAGenePos", @head),"\n";
$parser=PerlPackage::gtf_parser::gtf_parser->new(file=>$lnc);
while( my $lncGene=$parser->next_gene() ){
        foreach my $mRNAGene (keys %{$mRNA{$lncGene->{"seqname"}}}) {
		my $mRNA_start = $mRNA{$lncGene->{"seqname"}}{$mRNAGene}{"start"};
		my $mRNA_end = $mRNA{$lncGene->{"seqname"}}{$mRNAGene}{"end"};
#		if( ($lncGene->{"start"}-10000 <= $mRNA_start and $lncGene->{"end"}+10000 >= $mRNA_start) or
#		 ( $lncGene->{"end"}+10000 <= $mRNA_end and $lncGene->{"end"}+10000 >= $mRNA_end )){

                	my @site = sort {$a<=>$b} ( $mRNA_start, $mRNA_end, $lncGene->{"start"}, $lncGene->{"end"} );
			my $dis = $site[-1]-$site[0]-(0-$lncGene->{"start"}+$lncGene->{"end"})-(0-$mRNA_start+$mRNA_end);
			next if($dis > 100000);
			my @transcripts = map { $_->{"transcript_id"} } @{$lncGene->{"children"}};
			print OUT join("\t", $lncGene->{"gene_id"},
					$mRNAGene,
					join (",", @transcripts),
					$dis >= 0 ? $dis : 0,
					"$lncGene->{'seqname'}\[$lncGene->{'strand'}\]$lncGene->{'start'}-$lncGene->{'end'}",
					$mRNA{$lncGene->{"seqname"}}{$mRNAGene}{"pos"},
					$mRNA{$lncGene->{"seqname"}}{$mRNAGene}{"anno"}),"\n";
#		}
	}
}
close OUT;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

sub USAGE {
	my $usage=<<"USAGE";
Usage: perl $0 -r reference.gtf -lnc lncRNA.gtf -a Annotation.xls -o mRNA_lncRNA_cis_target.xls
Options:
	-r <file>	reference.gtf, forced
	-lnc <file>	lncRNA.gtf, forced
	-a <file>	Annotation.xls, forced
	-o <file>	output file,optional
	-h		help

USAGE
	print $usage;
	exit;
}
