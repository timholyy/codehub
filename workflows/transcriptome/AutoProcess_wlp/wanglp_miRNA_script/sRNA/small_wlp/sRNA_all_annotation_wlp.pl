#!/usr/bin/perl
use strict;
use warnings;

my ($arf, $known_miR, $piR, $ncR, $novel, $output) = @ARGV;
my %all;
open IN, $arf||die $!;
while(1){
	my $id = <IN>;
	my $seq = <IN>;
	last unless(defined $id);
	chomp $id;
	chomp $seq;
	$id =~ s/>//;
	$all{$id}{"seq"} = $seq;
}
close IN;
open IN, $known_miR||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	if(exists $all{$t[0]}){
		$all{$t[0]}{"known_miR"} = 1;
	}
}
close IN;
unless($piR eq "none"){
	open IN, $piR||die $!;
	while(<IN>){
		chomp;
		my @t = split(/\t/);
		if(exists $all{$t[0]}){
			$all{$t[0]}{"piR"} = 1;
		}
	}	
	close IN;
}
open IN, $ncR||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	my $nc;
	if ($t[-1] =~ /gene_biotype .*(tRNA)/){
		$nc = $1;
	}elsif($t[-1] =~ /gene_biotype .*(rRNA)/){
		$nc=$1;
	}elsif($t[-1] =~ /gene_biotype .*(snRNA)/){
		$nc=$1;
	}elsif($t[-1] =~ /gene_biotype .*(snoRNA)/){
		$nc=$1;
	}elsif($t[-1] =~ /(tRNA)/){
		$nc=$1;
	}
	if(exists $all{$t[0]}){
		$all{$t[0]}{$nc} = 1;
	}
}
close IN;
open IN, $novel||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	if(exists $all{$t[0]}){
		$all{$t[0]}{"Novel miRNA"} = 1;
	}
}
open OUT, ">$output"||die $!;
unless($piR eq "none"){
	print OUT "ID\treads\tKnown miRNA\tpiRNA\trRNA\ttRNA\tsnRNA\tsnoRNA\tNovel miRNA\tconclusion\n";
}else{
	print OUT "ID\treads\tKnown miRNA\trRNA\ttRNA\tsnRNA\tsnoRNA\tNovel miRNA\tconclusion\n";
}
for my $k (keys %all){
	if(exists $all{$k}{"known_miR"}){
		$all{$k}{"result"} = "Known miRNA";
	}elsif(exists $all{$k}{"piR"}){
		$all{$k}{"result"} = "piRNA";
	}elsif(/rRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "rRNA";
	}elsif(/tRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "tRNA";
	}elsif(/snRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "snRNA";
	}elsif(/snoRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "snoRNA";
	}elsif(exists $all{$k}{"Novel miRNA"}){
		$all{$k}{"result"} = "Novel miRNA";
	}else{
		$all{$k}{"result"} = "unknown";

	}
	if(exists $all{$k}{"result"}){
		print OUT "$k\t$all{$k}{'seq'}\t";
		if (exists $all{$k}{"known_miR"}){
			print OUT "1\t";
		}else{
			print OUT "0\t";
		}
		unless($piR eq "none"){
			if (exists $all{$k}{"piR"}){
				print OUT "1\t";
			}else {
				print OUT "0\t";
			}
		}
		if (/rRNA/ ~~ $all{$k}){
			print OUT "1\t";
		}else {
			print OUT "0\t";
		}
		if (/tRNA/ ~~ $all{$k}){
			print OUT "1\t";
		}else {
			print OUT "0\t";
		}
		if (/snRNA/ ~~ $all{$k}){
			print OUT "1\t";
		}else {
			print OUT "0\t";
		}
		if (/snoRNA/ ~~ $all{$k}){
			print OUT "1\t";
		}else {
			print OUT "0\t";
		}
		if (exists $all{$k}{"Novel miRNA"}){
			print OUT "1\t";
		}else {
			print OUT "0\t";
		}
		print OUT "$all{$k}{'result'}\n";
	}
}
close OUT;
