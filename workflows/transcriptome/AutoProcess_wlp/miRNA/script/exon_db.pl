#!perl -w
use strict;

my $usage=<<"USAGE";
	Usage:
	perl $0 <GTF> <exon_db>

USAGE
die $usage if(@ARGV==0);
my ($GTF,$outdir)=@ARGV;

my %gene;
my (%gene_out,%exon_out);
open F,$GTF;
while (<F>) {
	next if(/^\#/);
	next unless(/\S/);
	chomp;
	my ($chr,$source,$type,$start,$end,$flag1,$strand,$rgb,$att)=split("\t",$_);
	my ($gene_biotype,$gene_id);
	if($att=~/gene_biotype \"([^\"]+)\"/){
		$gene_biotype=$1;
	}
	if($att=~/gene_id \"([^\"]+)\"/){
		$gene_id=$1;
	}
	#next if($gene_biotype eq "miRNA");
	next if($gene_biotype eq "miRNA");

	if($type eq "gene"){
		$gene{$gene_id}{start}=$start;
		$gene{$gene_id}{end}=$end;
		$gene_out{$chr}{$start}{$end}{"$strand\t$att"}=1;
		#print G "$chr	$start	$end	$strand	$gene_id\n";
	}elsif($type eq "exon"){
		#my $tmp_start=$start-$gene{$gene_id}{start};
		#my $tmp_end=$end-$gene{$gene_id}{start};
		my ($tmp_start,$tmp_end)=($start,$end);
		next if($exon_out{$chr}{$tmp_start}{$tmp_end});
		$exon_out{$chr}{$tmp_start}{$tmp_end}{"$strand\t$att"}=1;
		#print E "$gene_id	$tmp_start	$end	+	$att\n";
	}
}
close F;

open G,">$outdir/gene.db";
foreach my $chr (sort(keys %gene_out)) {
	foreach my $start (sort{$a<=>$b}(keys %{$gene_out{$chr}})) {
		foreach my $end (sort{$a<=>$b}(keys %{$gene_out{$chr}{$start}})) {
			foreach my $info (keys %{$gene_out{$chr}{$start}{$end}}) {
				print G "$chr	$start	$end	$info\n";
			}
		}
	}
}
close G;

open E,">$outdir/exon.db";
foreach my $gene_id (sort(keys %exon_out)) {
	foreach my $start (sort{$a<=>$b}(keys %{$exon_out{$gene_id}})) {
		foreach my $end (sort{$a<=>$b}(keys %{$exon_out{$gene_id}{$start}})) {
			foreach my $info (keys %{$exon_out{$gene_id}{$start}{$end}}) {
				print E "$gene_id	$start	$end	$info\n";
			}
		}
	}
}
close E;
