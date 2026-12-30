#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";


# GetOptions

my ($contrast,$group,$diffpeak,$annodir,$annotation,$org,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"c:s"=>\$contrast,
				"g:s"=>\$group,
				"d:s"=>\$diffpeak,
				"a:s"=>\$annodir,
				"annotation:s"=>\$annotation,
				"org:s"=>\$org,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($diffpeak);
#######################################################################################
#Main
#######################################################################################

my @compare;
my %group;
my %sample;
my %diff;

&get_group($group);
&get_compare($contrast);

open (IN,"$diffpeak") or die $!;
while (<IN>) {
	chomp;
	my @list=split/\t/;
	if (/^#/) {
		my $sample_name;
		map {($sample_name)=$list[$_]=~/05_Peaks\/(.*?)\//;$sample{$sample_name}=$_} (8..$#list);
		next;
	}
	for my $pair (@compare) {
		my @diff_temp=@list;

		my ($g1,$g2)=@$pair;
		my @sam1=sort {$a cmp $b} keys $group{$g1};
		my @sam2=sort {$a cmp $b} keys $group{$g2};

		my $find_sam1_num=0;
		my $find_sam2_num=0;

		map {if ($list[$sample{$_}]) {$find_sam1_num++}} @sam1;
		map {if ($list[$sample{$_}]) {$find_sam2_num++}} @sam2;

		if ($find_sam1_num==@sam1 && $find_sam2_num==0) {
			$diff_temp[6]=join("|",@sam1);
			$diff_temp[7]=1;

			map {$diff_temp[7+$_]=$list[$sample{$sam1[$_-1]}]} (1..@sam1);
			map {$diff_temp[7+@sam1+$_]=""} (1..@sam2);

			push @{$diff{$g1."_vs_".$g2}},join("\t",@diff_temp[0..7+@sam1+@sam2]);

		}elsif ($find_sam1_num==0 && $find_sam2_num==@sam2) {
			$diff_temp[6]=join("|",@sam2);
			$diff_temp[7]=1;

			map {$diff_temp[7+$_]=""} (1..@sam1);
			map {$diff_temp[7+@sam1+$_]=$list[$sample{$sam2[$_-1]}]} (1..@sam2);

			push @{$diff{$g1."_vs_".$g2}},join("\t",@diff_temp[0..7+@sam1+@sam2]);

		}elsif ($find_sam1_num==@sam1 && $find_sam2_num==@sam2) {
			$diff_temp[6]=join("|",@sam1,@sam2);
			$diff_temp[7]=2;

			map {$diff_temp[7+$_]=$list[$sample{$sam1[$_-1]}]} (1..@sam1);
			map {$diff_temp[7+@sam1+$_]=$list[$sample{$sam2[$_-1]}]} (1..@sam2);

			push @{$diff{$g1."_vs_".$g2}},join("\t",@diff_temp[0..7+@sam1+@sam2]);
		}
	}
}

my %hash;
my @out_pair=keys %diff;
map {mkdir "$outdir/$_" unless -d "$outdir/$_";open ($hash{$_},">$outdir/$_/$_.diffpeak.txt") or die $!} @out_pair;

for my $pair (keys %diff) {
	my $fh=$hash{$pair};
	my ($g1,$g2)=$pair=~/(.*)_vs_(.*)/;
	my @sam1=sort {$a cmp $b} keys $group{$g1};
	my @sam2=sort {$a cmp $b} keys $group{$g2};

	print $fh "name\tchr\tstart\tend\tstrand\tStat\tParent files\tTotal subpeaks\t".join("\t",@sam1,@sam2)."\n";
	print $fh join("\n",@{$diff{$pair}});

	my $g1_annofiles=join(" ",map {"$annodir/$_.peakAnno.txt"} @sam1);
	my $g2_annofiles=join(" ",map {"$annodir/$_.peakAnno.txt"} @sam2);
	my $g1_col=join(" ",(9..8+@sam1));
	my $g2_col=join(" ",(9+@sam1..8+@sam1+@sam2));

	`perl $Bin/find_diffpeak_related_gene.pl -peakAnno $g1_annofiles -locus_gene $outdir/$pair/$g1.locus_gene -nearest_gene $outdir/$pair/$g1.nearest_gene -diff $outdir/$pair/$pair.diffpeak.txt -col $g1_col`;
	`perl $Bin/find_diffpeak_related_gene.pl -peakAnno $g2_annofiles -locus_gene $outdir/$pair/$g2.locus_gene -nearest_gene $outdir/$pair/$g2.nearest_gene -diff $outdir/$pair/$pair.diffpeak.txt -col $g2_col`;
#	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl -l $outdir/$pair/$g1.nearest_gene -o $outdir/$pair/$g1.nearest_enrichment -Annotation $annotation -org $org`;
#	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl -l $outdir/$pair/$g1.locus_gene -o $outdir/$pair/$g1.locus_enrichment -Annotation $annotation -org $org`;
#	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl -l $outdir/$pair/$g2.nearest_gene -o $outdir/$pair/$g2.nearest_enrichment -Annotation $annotation -org $org`;
#	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl -l $outdir/$pair/$g2.locus_gene -o $outdir/$pair/$g2.locus_enrichment -Annotation $annotation -org $org`;
}

sub get_group {
	my $file=shift;
	open (IN,"$file") or die $!;
	while (<IN>) {
		chomp;
		my ($sample_name,$group_name)=split;
		$group{$group_name}{$sample_name}=1;
	}
}

sub get_compare {
	my $file=shift;
	open (IN,"$file") or die $!;
	while (<IN>) {
		chomp;
		my ($g1,$g2)=split;
		push @compare,[$g1,$g2];
	}
}



#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input file,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
