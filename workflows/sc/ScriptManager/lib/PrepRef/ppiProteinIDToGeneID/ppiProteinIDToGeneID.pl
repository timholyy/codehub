#!perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($out, $in, $gtf, $type);
GetOptions(
	"help|?" =>\&USAGE,
	"i:s" =>\$in,
	"g:s" =>\$gtf,
	"t:s" =>\$type,
	"o:s"=>\$out,
);
&USAGE unless ( $in && $gtf && $out);
$type ||="geneID";

# get reflection between gene id/gene name and protein id
my %reflection;
open GTF, $gtf or die $!;
while (<GTF>) {
	chomp;
	next unless(/\tCDS\t/);

	my ($gene_name) = $_ =~ /gene_name "([^"]+)"/;
	my ($gene_id) = $_ =~ /gene_id "([^"]+)"/;
	my ($protein_id) = $_ =~ /protein_id "([^"]+)"/;
	if( $type eq "geneID" && $protein_id && $gene_id){
		$reflection{$protein_id} = $gene_id;
	}elsif($type eq "geneName" && $protein_id && $gene_name){
		$reflection{$protein_id} = $gene_name;
	}
}
close GTF;

my %ppi;
$in =~/\.gz$/ ? (open IN, "gunzip -dc $in|" or die $!) : (open IN, $in or die $!);
while (<IN>) {
	chomp;
	next if(/^protein1/);

	my @c = split /\s+/;
	# remove the number and dot before protein id, because it seems like "10116.ENSRNOP00000000006"
	$c[0] =~s/^\d+\.//g;
	$c[1] =~s/^\d+\.//g;

	if($reflection{$c[0]} && $reflection{$c[1]}){
		# remove duplication like "gene1\tgene2\tscore" vs "gene2\tgene1\tscore" 
		my $pair = $reflection{$c[0]} lt $reflection{$c[1]} ? $reflection{$c[0]}."\t".$reflection{$c[1]} : $reflection{$c[1]}."\t".$reflection{$c[0]};
		$ppi{$pair} = ($ppi{$pair} && $ppi{$pair}<$c[2]/1000) || !$ppi{$pair} ? $c[2]/1000 : $ppi{$pair};
	}
}
close IN;

open OUT,">$out";
print OUT join("\t", "Node1", "Node2", "Score"), "\n";
foreach my $pair (keys %ppi) {
	print OUT join("\t", $pair, $ppi{$pair}), "\n";
}
close OUT;

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -i 4081.protein.links.v10.5.txt.gz -g reference.gtf -o ppi.txt [ -t geneID]
Options:
	-o <file>	outfile, forced
	-i <file>	ppi data from string database, forced
	-g <file>	reference.gtf, forced
	-t <str>	geneID or geneName, convert protein id to which type, optional 
	-h|help         help
USAGE
        print $usage;
        exit;
}
