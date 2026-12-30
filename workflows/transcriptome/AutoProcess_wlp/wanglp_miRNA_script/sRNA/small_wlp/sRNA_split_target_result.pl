#!/usr/bin/perl
use strict;
use warnings;
my $usage=<<"USAGE";
	USAGE:
	perl $0 <miRNA_id> <mirnada_target> <out_dir> <gene_mRNA>\n";
		<miRNA_id>:file containning miRNA list 
		<mirnada_target>: file which top 2 column is miRNA and mRNA(or gene)
		<out_dir>:output directory, out out_dir/gene_list/*.miRNA_mRNA and  out_dir/miRNA_mRNA/*.txt
		<gene_mRNA>: (optional) file which top 2 column is gene_id and mRNA id(which is sample with the second column of mirnada_target)


USAGE
die $usage if(@ARGV<2);
my $mir_id=$ARGV[0];
my $psRNA=$ARGV[1];
my $out=$ARGV[2];

my %gene_mRNA;
unless (-e "$out/miRNA_mRNA"){`mkdir "$out/miRNA_mRNA"`};
unless (-e "$out/gene_list"){`mkdir "$out/gene_list"`};
my $file_spe=$mir_id;
$file_spe=~s/.*\///g;
my $out_list="$out/gene_list/$file_spe";
my $out_pair="$out/miRNA_mRNA/$file_spe.txt";

#print "Input ".scalar(@ARGV)." paras\n\n";
if((scalar(@ARGV)==4)and($ARGV[3] ne "none")){
	my $gene_mRNA=$ARGV[3];
	open F,$gene_mRNA;
	while (<F>){
		next unless(/\S/);
		chomp;
		my @d=split(/\t/,$_);
		$gene_mRNA{$d[1]}=$d[0];
	#	print ">>>$d[1]\n";
	}
	close F;
}

#my($mir_id, $psRNA) = @ARGV;
my %h;
open IN, "$mir_id"||die $!;
while(<IN>){
	chomp;
	next if(/^#/);
	#my @d=split(/\t/,$_);
	#$d[1]=~s/\.[0-9]+$//g;
	#my $term=join("\t",$_);
	$h{$_} = 1;
}
close IN;

my %miRNA_mRNA;
my %miRNA_mRNA_list;
open R0,">".$out_list;
open R,">".$out_pair;
print R "miRNA	mRNA\n";
if($psRNA=~/gz$/){
	open IN, "gunzip -dc $psRNA|"||die $!;
}else{
        open IN, "$psRNA"||die $!;
}
while(<IN>){
	chomp;
	my @d = split(/\t/);
#	$d[1]=~s/\.[0-9]+$//g;
	next unless(exists $h{$d[0]});
	if((@ARGV==4)and($ARGV[3] ne "none")){
		my $temp=$d[1];
		#$temp=~s/\.[0-9]+//g;
		if(exists $gene_mRNA{$temp}){
			$d[1]=$temp;
		}
		if(exists $gene_mRNA{$temp}){

			$d[1]=$gene_mRNA{$d[1]};
			unless(exists $miRNA_mRNA{$d[0]}{$d[1]}){
	        	        print R "$d[0]\t$d[1]\n";
	        	        $miRNA_mRNA{$d[0]}{$d[1]}=1;
	       		 }
			unless(exists $miRNA_mRNA_list{$d[1]}){
        		        print R0 "$d[1]\n";
		                $miRNA_mRNA_list{$d[1]}=1;
		        }

		}
	}else{
			unless(exists $miRNA_mRNA{$d[0]}{$d[1]}){
                                print R "$d[0]\t$d[1]\n";
                                $miRNA_mRNA{$d[0]}{$d[1]}=1;
                         }
                        unless(exists $miRNA_mRNA_list{$d[1]}){
                                print R0 "$d[1]\n";
                                $miRNA_mRNA_list{$d[1]}=1;
                        }

	
	}
	#my $term=join("\t",@d);
	#if(exists $h{$d[0]}){
	#	print $term."\n";
	#}




}
close IN;
close R;
