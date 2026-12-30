#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$fOut);


#===================================================================
# 
#===================================================================
my ($config, $all_arf,$chr_order,$out_dir) = @ARGV;


open IN, "$config"||die $!;
my %h_fh;
my %h_fh2;
while(<IN>){
        chomp;
        my ($sample,$fq,$group,$chr3) = split(/\t/);
		print "[Split Arf] $sample  --> $sample.arf \n\tFrom ".localtime()."----\n";
		$h_fh2{$chr3}=$sample;
	        open $h_fh{$chr3}, ">$out_dir/$sample.arf"||die $!;
}
close IN;


open INN, "$all_arf" ||die $!;
while(<INN>){
        my @t = split(/_/);
        print {$h_fh{$t[0]}} "$_";
}
close INN;


for (keys %h_fh){
	        close $h_fh{$_};
		print "[Split End] $h_fh2{$_}  --> $h_fh2{$_}.arf \n\tTo---- ".localtime()."\n";
}

my $Rscript;
open C, "$config"||die $!;
while(<C>){
        chomp;
        my ($sample,$fq,$group,$chr3) = split(/\t/);
        &CHR_DIS("$out_dir/$sample.arf","$out_dir/$sample.chromosome.txt");
		$Rscript.="Rscript $Bin/sRNA_plot_distribution_in_genome_1.R $config $out_dir/$sample.chromosome.txt $chr_order $out_dir\n";
}
close C;
system($Rscript);
print "[Plot Command:]\n$Rscript\n\n";

#===================================================================

sub CHR_DIS{
	my ($fIn,$fOut)=@_;

	print "\n[process] $fIn --> $fOut \n\tFrom ".localtime()."----";
	my %hash;
	my %total;
	open IN,$fIn or die $!;
	while (<IN>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\t",$_;
		my @strings=split "_x",$lines[0];
		my $name=(split "_",$strings[0])[0];
		$hash{$name}{$lines[5]}{$lines[10]}{"uniq"}++;
		$hash{$name}{$lines[5]}{$lines[10]}{"total"}+=$strings[1];
		$total{$name}{$lines[5]}+=$strings[1];
	}
	close IN;

	open OUT,">$fOut";
	print OUT join("\t","ID","chr","strand","uniq","total"),"\n";
	foreach my $sample (keys %hash) {
		foreach my $chr (sort {$total{$sample}{$b}<=>$total{$sample}{$a}}keys %{$total{$sample}}) {
			$hash{$sample}{$chr}{"-"}{"uniq"}||=0;
			$hash{$sample}{$chr}{"-"}{"total"}||=0;
			$hash{$sample}{$chr}{"+"}{"uniq"}||=0;
			$hash{$sample}{$chr}{"+"}{"total"}||=0;
			print OUT join("\t",$sample,$chr,"-",0-$hash{$sample}{$chr}{"-"}{"uniq"},0-$hash{$sample}{$chr}{"-"}{"total"}),"\n";
			print OUT join("\t",$sample,$chr,"+",$hash{$sample}{$chr}{"+"}{"uniq"},$hash{$sample}{$chr}{"+"}{"total"}),"\n";
		}
	}
	close OUT;
	print "-to ".localtime()."\n\n"; 
	return(1);
}




# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################


