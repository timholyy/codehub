#!/usr/bin/perl
use strict;
use warnings;

#######################################################################################
# 此程序用于从ncbi下载的featrue_table中提取ptt信息。
#准备文件 ：
#   
#       GCF_000756205.1_ASM75620v1_feature_table.txt
#
#
#
#######################################################################################


if(@ARGV < 1)  {
							print "perl get_ptt_from_featuretable.pl  <gene_across> feature_table.txt out_dir\n";
							exit;
						  }
my ($gene_across,$feature,$outdir)=@ARGV;

my %gene_across;
open F,$gene_across;
while (<F>) {
	next unless(/\S/);
	chomp;
	my @d=split(/\t/,$_);
	$gene_across{$d[3]}{s}=$d[1];
	$gene_across{$d[3]}{e}=$d[2];
}
close F;


if($feature=~/gz$/){
	open TABLE, "gunzip -dc $feature|";
}else{
	open TABLE,"<$feature" or die $!;
}

my %ptt;
my %rna;
while (<TABLE>) {
		chomp $_;
		next if(/^#/);
		my @line=split(/\t/,$_);
		my $line2=<TABLE>;
		chomp($line2);
		#print "$line2\n";
		my @array=split(/\t/,$line2);
		my $name;
		if ($array[14]=~/\s?/) {
			$name="-";
		}else{
			$name=$array[14];
		}
		if(exists $gene_across{$array[16]}){
			$array[7]=$gene_across{$array[16]}{s};
			$array[8]=$gene_across{$array[16]}{e};
		}
		
		if ($line[1] eq "protein_coding") {
			$ptt{$line[6]}{$array[7]}{"$array[7]..$array[8]\t$array[9]\t$array[18]\t-\t$name\t$array[16]\t-\t-\t$array[13]\n"}=1;
		#	print OUTPUT1 "$array[7]..$array[8]\t$array[9]\t$array[18]\t-\t$name\t$array[16]\t-\t-\t$array[13]\n";
		}elsif($line[1] =~ /[rt]RNA/) {
			my $length=$array[8]-$array[7]+1;
			$rna{$line[6]}{$array[7]}{"$array[7]..$array[8]\t$array[9]\t$length\t-\t$name\t$array[16]\t-\t-\t$array[13]\n"}=1;
		#	print OUTPUT2 "$array[7]..$array[8]\t$array[9]\t$length\t-\t$name\t$array[16]\t-\t-\t$array[13]\n";
		}elsif($line[1] eq "pseudogene") {
			next;
		}else{
		}
}
close TABLE;

foreach my $chr (keys %ptt) {
	print "$chr\n";
	if(! -d "$outdir/$chr"){`mkdir $outdir/$chr`};
	open R1,">$outdir/$chr/$chr.rnt" ;
	my $count=(exists $rna{$chr})?scalar(keys %{$rna{$chr}}):(0);
	print R1 "genome\n";
	print R1 "$count RNAs\n";
	print R1 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $site (sort{$a<=>$b}(keys %{$rna{$chr}})) {
		foreach my $line (keys %{$rna{$chr}{$site}}){
			print R1 "$line";
		}
	}
	close R1;


	open R2,">$outdir/$chr/$chr.ptt" ;
	my $count2=(exists $ptt{$chr})?scalar(keys %{$ptt{$chr}}):0;
	print R2 "genome\n";
	print R2 "$count2 proteins\n";
	print R2 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $site (sort{$a<=>$b}(keys %{$ptt{$chr}})) {
		foreach my $line (keys %{$ptt{$chr}{$site}}) {
			print R2 "$line";
		}
	}
	close R2;

}
=cut
foreach my $chr (keys %ptt) {
	my $count=scalar(keys %{$rna{$chr}});
	open R1,">$outdir/$chr.ptt" ;
	print R1 "genome\n";
	print R1 "$count proteins\n";
	print R1 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $line (keys %{$ptt{$chr}}) {
		print R1 "$line";
	}
	close R1;
}

