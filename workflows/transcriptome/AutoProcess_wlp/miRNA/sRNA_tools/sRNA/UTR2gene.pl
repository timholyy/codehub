#!perl -w

my $usage=<<"USAGE";
	Usage:
	perl $0 <RNA.fa> <gene2RNA> <gene_out.fa>
USAGE

die $usage if(@ARGV==0);;

my ($fa,$gene2RNA,$out)=@ARGV;

my %RNA2gene;
open F,$gene2RNA;
while (<F>) {
	next unless(/\S/);;
	chomp;
	my ($gene,$RNA)=split("\t",$_);
	print "[WARNING] $RNA exists once more in different genes\n" if((exists $RNA2gene{$RNA})and($RNA2gene{$RNA} ne $gene));
	$RNA2gene{$RNA}=$gene;
}
close F;

$/=">";
my %RNA;
if($fa=~/gz$/){
	open F,"gunzip -dc $fa|";
}else{
	open F,$fa;
}
while (<F>) {
	next unless(/\S/);;
	next unless(/[A-Za-z0-9]/);
	chomp;
	s/>//g;
	my @data=split(/\n/,$_);
	my $RNA=shift @data;
	$RNA=~s/\s.*//g;
	my $seq=join("\n",@data);
	my $length=length($seq);
	if(exists $RNA2gene{$RNA}){

		$gene=$RNA2gene{$RNA};
		if($RNA{$gene} and $RNA{$gene}{length}<$length){
			$RNA{$gene}{length}=$length;
			$RNA{$gene}{RNA}=$RNA;
			$RNA{$gene}{seq}=$seq;
			print "$gene	$RNA\n";
		}else{
			$RNA{$gene}{length}=$length;
			$RNA{$gene}{RNA}=$RNA;
			$RNA{$gene}{seq}=$seq;
		}
	}else{
		next;
	}
}
close F;

$/="\n";

open R,">$out";
foreach my $gene (keys %RNA) {
	print R ">$gene $RNA{$gene}{RNA} length=$RNA{$gene}{length}\n$RNA{$gene}{seq}\n";
}
close R;
