#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Data::Dumper;

my ($egg_species, $og_annotation, $out);
GetOptions(
	"help|h" =>\&USAGE,
	"o:s"=>\$out,
	"e:s"=>\$egg_species,
	"a:s"=>\$og_annotation,
);
&USAGE unless ($egg_species && $og_annotation && $out);

#$egg_species ||= "/home/Public/Database/eggnog4.5/eggnog4.species_list.txt"; 
#$og_annotation ||= "/home/Public/Database/eggnog4.5/all_OG_annotations.tsv.gz"; 

#get tax id of species from ensembl in eggnogv4.species.txt
#target: eggNOG species tax id and source
my %egg_source = (
	"Ensembl" => "Ensembl",
	"Ensembl Fungi" => "Ensembl",
	"Ensembl Metazoa" => "Ensembl",
	"Ensembl Plants" => "Ensembl",
	"Ensembl Protists" => "Ensembl",
	#JGI
	#Refseq => "Refseq",
	#Uniprot => "Uniprot",
	#unknown
);
my %egg_taxid;
open SPECIES, $egg_species or die $!;
while(<SPECIES>){
	chomp;
	next if /^#/;
	my @c = split /\t/;
	next unless $egg_source{$c[3]};
	$egg_taxid{$c[1]} = $egg_source{$c[3]};
}
close SPECIES;


#all_OG_annotations.tsv.gz
#target: eggNOG protein id, functional class, 
my %eggnog;
open OGANN, "gunzip -c $og_annotation|" or die $!;
while(<OGANN>){
	chomp;
	my @c = split /\t/;
	next unless $c[1] ne "NOG"; # only use NOG level OG
	foreach my $protein (split /,/, $c[8]){
		my ($tax_id, $pro_id) = split /\./, $protein;
		if($egg_taxid{$tax_id}){
			$eggnog{$pro_id}{"eggNOG"} .= $c[0].";";
			$eggnog{$pro_id}{"eggNOG Class"} .= join(",", $c[4]=~/u\'(\w)\'/g).";";
		}
	}
}
close OGANN;

open OUT, ">$out";
foreach my $pro_id (keys %eggnog){
	$eggnog{$pro_id}{"eggNOG"} =~s/;$//;
	$eggnog{$pro_id}{"eggNOG Class"} =~s/;$//;
	print OUT join("\t", $pro_id, $eggnog{$pro_id}{"eggNOG"}, $eggnog{$pro_id}{"eggNOG Class"}), "\n";
}
close OUT;

sub USAGE {
		my $usage=<<"USAGE";
Usage:perl $0 -e eggnog4.species_list.txt -a all_OG_annotations.tsv.gz -o out
Description:integrate annotation from ensembl and kegg
Options:
	-e <file>	eggnog4.5/eggnog4.species_list.txt, forced
	-a <file>	eggnog4.5/all_OG_annotations.tsv.gz, forced
	-o <dir>        output file, forced
	-h              help

USAGE
		print $usage;
		exit;
}
