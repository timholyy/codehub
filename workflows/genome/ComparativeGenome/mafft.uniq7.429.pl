#!/usr/bin/perl
use strict;
use warnings;

my %hash;
my %hash2;
my $id;

#faa.list  id+file+name
open(LIST,$ARGV[0]);
while(<LIST>){
	chomp;
	my @arr=split(/\t/,$_);
	$hash2{$arr[0]}=$arr[2];
	open(FA,$arr[1]);
	while(<FA>){
		chomp;
		if (/^>/){
			($id)=$_=~/^>(\S+)/;
			$hash{$arr[0]}{$id}{des}=$_;
			$hash{$arr[0]}{$id}{seq}="";
		} else {
			my $uc=uc($_);
			$hash{$arr[0]}{$id}{seq}.=$_;
		}
	}
	close FA;
}

#ortho2species.xls + MSA

open(ORTH,$ARGV[1]);
my @arr_ortho;
my $taxa_num=$ARGV[2];
my $header=<ORTH>;
chomp($header);
my @sample=split(/\t/,$header);
system("mkdir -p orthomcl_SEQ orthomcl_MSA");
while(<ORTH>){
	chomp;
	if(/^SINGLE/){
		next;
	}
	my @line=split(/\t/,$_);
	my ($orthid,$gene_count,$taxa_count)=$line[0]=~/(OG\d+)\((\d+) genes,(\d+) taxa\):/;
	
	if( $gene_count eq $taxa_count && $taxa_count eq $taxa_num){
		push (@arr_ortho,$orthid);
		open(OUT,">orthomcl_SEQ/${orthid}.faa");
		foreach my $x (1..$#sample) {
			my ($seqid)=$line[$x]=~/([^\;]+)\;/;
			print OUT ">$sample[$x]($seqid)\n$hash{$sample[$x]}{$seqid}{seq}\n";
		}
		close OUT;
#		system("/PERSONALBIO/work/genome/g00/software/biosoftware/mafft/mafft-7.505-with-extensions/scripts/mafft --thread 6 orthomcl_SEQ/${orthid}.faa  > orthomcl_MSA/${orthid}.align");
		system("/PERSONALBIO/work/genome/g00/software/biosoftware/mafft/mafft-7.429-with-extensions/scripts/mafft --thread 6 orthomcl_SEQ/${orthid}.faa  > orthomcl_MSA/${orthid}.align");
	}else{
	}

}

#MSA merge 
my %hash3;
my $id2;
open(FF,">loglog");
foreach my $y (@arr_ortho) {
	#print FF "$y\n";
	my $CK=`perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/fa_oneline.pl orthomcl_MSA/${y}.align |grep -v "^>" |sort -u |wc -l`;
	chomp($CK);
	if($CK==1){
		next;
	}
	print FF "$y\n";	
	open(MSA,"orthomcl_MSA/$y.align");
	while(<MSA>){
		chomp;
		if (/^>/){
			($id2)=$_=~/^>(\S+)\(/;
			$hash3{$id2}{des}=$_;
			if(! exists $hash3{$id2}{seq} ){
				$hash3{$id2}{seq}="";
			}			
		} else {
			#my $uc=uc($_);
			$hash3{$id2}{seq}.=$_;
		}
	}
	close MSA;
}

open(MERGE,">msa_merge_uniq.fa");
foreach my $z (1..$#sample) {
	print MERGE ">$hash2{$sample[$z]}($sample[$z])\n$hash3{$sample[$z]}{seq}\n";
}
