#!/usr/bin/perl
use strict;
use warnings;

if($#ARGV != 9){
	print ">>> $#ARGV\n";
	print "perl /PERSONALBIO/Work/Mg/Mg03/jiangjj/binn/make_annotation_fugi.pl 1_NR/*.blastnr_fmt0.result.xls 2_eggNOG/*.KOG_annotations.xls 3_KEGG/*.kegg.xls 4_SwissProt/*.swiss_fmt0.result.xls 5_GO/*.GO_annotation.xls 7_TCDB/tcdb.xls 8_Pfam/pfam.xls 9_PHI/phi.xls 6_P450/*.p450.result.xls ../5_FunctionalElements/10_Final_result/*.protein_final.faa >summary.xls\n";
	exit;
}
`cat $ARGV[9]  |sed "s/(/ /g" |sed "s/)//g" |awk -F "[ :]" '{if ( \$0 ~/^>/){print \$1" "\$4" "\$5}else{print \$0}}' >protein.daa `;
my $faa="protein.daa";
my %hash;
#NR
open(NR,$ARGV[0]);
while(<NR>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{NR}=$a[6];
}

#KOG
open(KOG,$ARGV[1]);
while(<KOG>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{KOGID}=$a[1];
	$hash{$a[0]}{KOG_CATE}=$a[2];
	$hash{$a[0]}{KOG_FUN}=$a[3];
}

#KEGG
open(KEGG,$ARGV[2]);
while(<KEGG>){
	chomp;
	my @a=split(/\t/,$_);
	$a[1]=~s/ .*//;
	$hash{$a[0]}{KO}=$a[1];
}

#SWISSPROT
open(SWISS,$ARGV[3]);
while(<SWISS>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{SWISSID}=$a[5];
	$hash{$a[0]}{SWISS_DES}=$a[6];
	($hash{$a[0]}{SYMBOL})=$a[6]=~/GN=(\S+)/;
	$hash{$a[0]}{SYMBOL}||="-";
}

#GO
open(GO,$ARGV[4]);
while(<GO>){
	chomp;
	my @a=split(/\t/,$_);
	if(exists $hash{$a[0]}{GO}){
		$hash{$a[0]}{GO}=$hash{$a[0]}{GO}."\;".$a[1];
	}else{
		$hash{$a[0]}{GO}=$a[1];
	}
}


#TCDB
open(TCDB,$ARGV[5]);
while(<TCDB>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{TCDB}=$a[5];
	$hash{$a[0]}{TCDB_DES}=$a[6];
}

#Pfam
open(PFAM,$ARGV[6]);
while(<PFAM>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{Pfam}=$a[1];
}

#PHI
open(PHI,$ARGV[7]);
while(<PHI>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{phi}=$a[6];
}

#6_P450
open(VFDB,$ARGV[8]);
while(<VFDB>){
        chomp;
        my @a=split(/\t/,$_);
        $hash{$a[0]}{p450}=$a[5];
}
#protein
open(PROTEIN,$faa);

my $header="GeneID\tChr\tStart\tEnd\tnucleotideLength\tStrand\tGenesymbol\tKEGG\tGO\tENOG_number\tCOG_categories\tCOG_function\tSWISSID\tSWISS_Description\tNR\tTCDB\tTCDB_description\tPfam\tPHI\tP450";
print "$header\n";
$"="\t";
#>chr_2 1398-2498 + length=366 aa
while(<PROTEIN>){
	chomp;
	my $line=$_;
	if(/^>/){
		my ($geneid,$start,$end,$strand)=$line=~/>(\S+) (\d+)-(\d+) ([+-])/;
		my ($chr)=$geneid=~/(\S+).t\d+/;
		my $length=$end-$start+1;
		if(! exists $hash{$geneid}{NR} ){
			$hash{$geneid}{NR}="-";
		}
		if(! exists $hash{$geneid}{SWISSID} ){
			$hash{$geneid}{SWISSID}="-";
			$hash{$geneid}{SWISS_DES}="-";
			$hash{$geneid}{SYMBOL}="-";
		}
		if(! exists $hash{$geneid}{KOGID} ){
			$hash{$geneid}{KOGID}="-";
			$hash{$geneid}{KOG_CATE}="-";
			$hash{$geneid}{KOG_FUN}="-";
		}
		if(! exists $hash{$geneid}{KO} ){
			$hash{$geneid}{KO}="-";
		}
		if(! exists $hash{$geneid}{GO} ){
			$hash{$geneid}{GO}="-";
		}
		if(! exists $hash{$geneid}{TCDB} ){
			$hash{$geneid}{TCDB}="-";
			$hash{$geneid}{TCDB_DES}="-";
		}
		if(! exists $hash{$geneid}{Pfam} ){
			$hash{$geneid}{Pfam}="-";
		}
		if(! exists $hash{$geneid}{phi} ){
			$hash{$geneid}{phi}="-";
		}
		if(! exists $hash{$geneid}{p450} ){
			$hash{$geneid}{p450}="-";
		}
		print "$geneid\t$chr\t$start\t$end\t$length\t$strand\t$hash{$geneid}{SYMBOL}\t$hash{$geneid}{KO}\t$hash{$geneid}{GO}\t$hash{$geneid}{KOGID}\t$hash{$geneid}{KOG_CATE}\t$hash{$geneid}{KOG_FUN}\t$hash{$geneid}{SWISSID}\t$hash{$geneid}{SWISS_DES}\t$hash{$geneid}{NR}\t$hash{$geneid}{TCDB}\t$hash{$geneid}{TCDB_DES}\t$hash{$geneid}{Pfam}\t$hash{$geneid}{phi}\t$hash{$geneid}{p450}\n";
	}
}





