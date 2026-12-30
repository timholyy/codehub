#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

my ($loci,$gtf,$out);
GetOptions(
	"help|?" =>\&USAGE,
	"loci:s"=>\$loci,
	"gtf:s"=>\$gtf,
	"o:s"=>\$out,
);
&USAGE unless ($loci and $gtf and $out);

open LOCI,$loci or die $!;
open OUT,">$out" or die $!;
my %loci;
while(<LOCI>){
	chomp;
	my $pos=(split /\t/)[1];
	my($chr,$strand,$start,$end)=$pos=~/(\S+)\[([+-\.])\](\d+)-(\d+)/;
	next if $strand eq ".";
	$loci{$chr}{join("\t",$start,$end,$strand)}++;
}
close OUT;
close LOCI;

open GTF,$gtf or die $!;
open OUT,">$out";
my ($gene_id,$gene_name,$chr,$gene_left,$gene_right,$strand,$ext_5,$ext_3);
print OUT join("\t","Gene_ID","Gene_Name","Position","5'UTR","3'UTR"),"\n";
while(<GTF>){
	chomp;
	next if /^#/;
	my @c=split /\t/;
	next unless($loci{$c[0]});
	if($c[2] eq "gene"){
		($gene_id)=$c[8] =~/gene_id \"(\S+)\"/;
                ($gene_name)=$c[8] =~/gene_name \"(\S+)\"/;
		$gene_name||="-";
                $chr=$c[0];
		$gene_left=$c[3];
                $gene_right=$c[4];
                $strand=$c[6];
		($ext_5,$ext_3)=&search_utr($chr,$gene_left,$gene_right,$strand);
		unless($ext_5 eq "-" and $ext_3 eq "-"){
			print OUT join("\t",$gene_id,$gene_name,$chr."[".$strand."]".$gene_left."-".$gene_right,$ext_5,$ext_3),"\n";
		}
	}
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

##########################################
## sub 
##########################################
sub search_utr{
	my($Chr,$Gene_left,$Gene_right,$Strand)= @_;
	my @lines=keys %{$loci{$Chr}};
	my $Ext_5=($Strand eq "+")?$Gene_left:$Gene_right;
	my $Ext_3=($Strand eq "+")?$Gene_right:$Gene_left;
	foreach my $line (@lines){
		my @c=split /\t/,$line;
		next if ( $Strand ne $c[2] or $Gene_left > $c[1] or $Gene_right < $c[0] or ($Gene_left > $c[0] and $Gene_right < $c[1]));
		if($Strand eq "+"){
			$Ext_5=($Ext_5 > $c[0])?$c[0]:$Ext_5;
			$Ext_3=($Ext_3 < $c[1])?$c[1]:$Ext_3;
		}elsif($Strand eq "-"){
			$Ext_5=($Ext_5 < $c[1])?$c[1]:$Ext_5;
                        $Ext_3=($Ext_3 > $c[0])?$c[0]:$Ext_3;
		}
	}
	if($Strand eq "+"){
		$Ext_5=($Ext_5 eq $Gene_left)?"-":$Ext_5."-".$Gene_left;
		$Ext_3=($Ext_3 eq $Gene_right)?"-":$Gene_right."-".$Ext_3;
	}elsif($Strand eq "-"){
		$Ext_5=($Ext_5 eq $Gene_right)?"-":$Gene_right."-".$Ext_5;
                $Ext_3=($Ext_3 eq $Gene_left)?"-":$Ext_3."-".$Gene_left;
	}

	return($Ext_5,$Ext_3);
}

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -loci gffcmp.loci -gtf reference.gtf -o outfile
Description:Search known or novel UTR Region 
Options:
        -loci <file>	gffcmp.loci, forecd
	-gtf <file>	reference.gtf,forecd, with type of CDS
        -o <file>	output file,forecd
        -h|help help

USAGE
        print$usage;
        exit;
}
