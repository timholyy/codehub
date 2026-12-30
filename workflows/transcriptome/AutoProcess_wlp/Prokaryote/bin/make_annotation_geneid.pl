#!/usr/bin/perl 
use strict;
use warnings;
use Getopt::Long;

my ($ptt,$kegg,$idmap)=&Parameter();
my %hash;
my %hash2;
my @proteing_coding;

#=====================PTT====================================
open(PTT,$ptt);

while (<PTT>) {
	chomp;
	next if($.<4);  #$.为内置变量  记录当前行号  类似awk的FNR
	my @array=split(/\t/,$_);
	my @array2=split(/\.\./,$array[0]);
	my $length=$array2[1]-$array2[0]+1;
	push (@proteing_coding,$array[5]);
	$hash{$array[5]}{"basis"}="$array[5]\tchr\t$array2[0]\t$array2[1]\t$array[1]\t$length\t$array[4]";
	my($cog,$class)=$array[7]=~/(\S+\d)([a-zA-Z]+)/;
	$cog||="-";
	$class||="-";
	$hash{$array[5]}{"COG"}=$cog;
	$hash{$array[5]}{"class"}=$class;
	$hash{$array[5]}{"description"}=$array[8];
	$hash{$array[5]}{"uniprot"}="-";
	$hash{$array[5]}{"koec"}="-\t-";
}
close PTT;
#=====================r1=====================================
open(KEGG,$kegg);
open (NCBIID,">ncbiid");
while (<KEGG>) {
	chomp;
	next if(/^-/);
	my @array=split(/\t/,$_);
	my ($ncbiid,$uniprot)=$_=~/NCBI-GeneID: (\d+).*UniProt: (\S+)/;
	$hash{$array[0]}{"koec"}="$array[4]\t$array[5]";
	$hash{$array[0]}{"ncbi"}=$ncbiid;
	$hash{$array[0]}{"uniprot"}=$uniprot;
	if ($hash{$array[0]}{ncbi}=~/^\d+$/) {
		print NCBIID "\\<$hash{$array[0]}{ncbi}\\>\n";
	}
}
close KEGG;

#===================idmapping  GO===============================
`grep -r -f ncbiid $idmap > result_ncbiid_GO `;
open(GO,"result_ncbiid_GO");
while (<GO>) {
	chomp;
	my @array=split(/\t/,$_);
	$array[2]||="-";
	$array[2]=~s/\s//g;
	foreach my $x (split(/\; /,$array[1])) {
		$hash2{$x}=$array[2];
	}
}
close GO;

#=================Merge===============================
open(OUT,">annotation");
foreach my $x (sort @proteing_coding) {
	$hash2{ $hash{$x}{"ncbi"} }  ||="-";
	print OUT "$hash{$x}{basis}\t$hash2{$hash{$x}{ncbi}}\t$hash{$x}{koec}\t$hash{$x}{COG}\t$hash{$x}{class}\t$hash{$x}{description}\t$hash{$x}{uniprot}\t$hash{$x}{ncbi}\n";
}
close OUT;
#===================Sub=============================
sub Parameter {
	my($ptt,$kegg,$idmap);
	GetOptions(
		"ptt=s"=>\$ptt,
		"kegg=s"=>\$kegg,
		"idmap=s"=>\$idmap
		);
	my $usage=<<"USAGE";
Usage:
	-ptt		<file>		ptt file 
	-kegg		<file>		r1, include info of kegg,EC number,ncbiid,uniprot
	-idmap		<file>		idmapping
USAGE
	unless ( -f $ptt && -f $kegg && -f $idmap ){
	print $usage;
	exit;
	}
	return($ptt,$kegg,$idmap);
}
