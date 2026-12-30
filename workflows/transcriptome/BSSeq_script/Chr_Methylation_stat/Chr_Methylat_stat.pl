#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use POSIX;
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
my ($fIn,$dOut,$chr_list);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$dOut,
				"chr_list:s"=>\$chr_list,
				) or &USAGE;
&USAGE unless ($fIn and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
my %stat;
my $old=1;
#open IN,$fIn or die $!;
if($fIn =~/gz$/){
        open IN,"gzip -dc $fIn|" or die $!;
}else{
        open IN,$fIn or die $!;
}
while (<IN>) {
	chomp $_;
	next if(/^$/||/^\#/);
	my @lines=split "\t",$_;
#	last if($lines[0] != $old);
	my $chr_bin=floor($lines[1] / 10000);
	if ($lines[3] > 0) {
		$stat{"10kb_methylate_rat_of_tatal_C"}{$lines[0]}{$chr_bin}{$lines[2]}{"m"}++;
		$stat{"10kb_methylate_rat_of_tatal_C"}{$lines[0]}{$chr_bin}{$lines[5]}{"m"}++;
	}else{
		$stat{"10kb_methylate_rat_of_tatal_C"}{$lines[0]}{$chr_bin}{$lines[2]}{"nm"}++;
		$stat{"10kb_methylate_rat_of_tatal_C"}{$lines[0]}{$chr_bin}{$lines[5]}{"nm"}++;
	}
	next if ($lines[3]+$lines[4] < 1);
	if ($lines[3] > 0) {
		$stat{"methylate_rat_of_tatal_cover_C"}{$lines[0]}{$lines[5]}{"m"}++;
		$stat{"average_methylate_level"}{$lines[0]}{$lines[5]}{"level"}+=$lines[3]/($lines[3]+$lines[4]);
		$stat{"average_methylate_level"}{$lines[0]}{$lines[5]}{"count"}++;
		$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$lines[0]}{$chr_bin}{$lines[2]}{"m"}++;
		$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$lines[0]}{$chr_bin}{$lines[5]}{"m"}++;
	}else{
		$stat{"methylate_rat_of_tatal_cover_C"}{$lines[0]}{$lines[5]}{"nm"}++;
		$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$lines[0]}{$chr_bin}{$lines[2]}{"nm"}++;
		$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$lines[0]}{$chr_bin}{$lines[5]}{"nm"}++;
	}

}
close IN;

open OUT,">$dOut/methylate_rat_of_tatal_cover_C";
foreach my $chr (sort keys %{$stat{"methylate_rat_of_tatal_cover_C"}}) {
	my $m_CpG=$stat{"methylate_rat_of_tatal_cover_C"}{$chr}{"CG" }{"m"}||0;
	my $nm_CpG=$stat{"methylate_rat_of_tatal_cover_C"}{$chr}{"CG" }{"nm"}||0;
	my $m_CHG=$stat{"methylate_rat_of_tatal_cover_C"}{$chr}{"CHG" }{"m"}||0;
	my $nm_CHG=$stat{"methylate_rat_of_tatal_cover_C"}{$chr}{"CHG" }{"nm"}||0;
	my $m_CHH=$stat{"methylate_rat_of_tatal_cover_C"}{$chr}{"CHH" }{"m"}||0;
	my $nm_CHH=$stat{"methylate_rat_of_tatal_cover_C"}{$chr}{"CHH" }{"nm"}||0;
	my ($CpG,$CHG,$CHH)=(0,0,0);
	$CpG=$m_CpG*100/($m_CpG+$nm_CpG) if($m_CpG+$nm_CpG);
	$CHG=$m_CHG*100/($m_CHG+$nm_CHG) if($m_CHG+$nm_CHG);
	$CHH=$m_CHH*100/($m_CHH+$nm_CHH) if($m_CHH+$nm_CHH);
	print OUT join("\t",$chr,$CpG,$CHG,$CHH),"\n";
}
close OUT;
open OUT,">$dOut/average_methylate_level";
foreach my $chr (sort keys %{$stat{"average_methylate_level"}}) {
	my ($CpG,$CHG,$CHH);
	$CpG=sprintf("%.2f",$stat{"average_methylate_level"}{$chr}{"CG"}{"level"}*100/$stat{"average_methylate_level"}{$chr}{"CG"}{"count"}) if($stat{"average_methylate_level"}{$chr}{"CG"}{"count"});
	$CHG=sprintf("%.2f",$stat{"average_methylate_level"}{$chr}{"CHG"}{"level"}*100/$stat{"average_methylate_level"}{$chr}{"CHG"}{"count"}) if($stat{"average_methylate_level"}{$chr}{"CHG"}{"count"});
	$CHH=sprintf("%.2f",$stat{"average_methylate_level"}{$chr}{"CHH"}{"level"}*100/$stat{"average_methylate_level"}{$chr}{"CHH"}{"count"}) if($stat{"average_methylate_level"}{$chr}{"CHH"}{"count"});
	print OUT join("\t",$chr,$CpG||0,$CHG||0,$CHH||0),"\n";
}
close OUT;

open OUT,">$dOut/10kb_methylate_rat_of_tatal_cover_C";
open OUT1,">$dOut/10kb_methylate_rat_of_tatal_cover_C_context";
foreach my $chr (sort keys %{$stat{"10kb_methylate_rat_of_tatal_cover_C"}} ) {
	foreach my $chr_bin (sort{$a<=>$b}keys %{$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}} ) {
#		my @context=keys %{$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}};
#		print join("\t",@context),"\n";
		my $m_plus=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"+"}{"m"}||0;
		my $nm_plus=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"+"}{"nm"}||0;
		my $m_minus=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"-"}{"m"}||0;
		my $nm_minus=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"-"}{"nm"}||0;
		my $m_CpG=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"CG"}{"m"}||0;
		my $nm_CpG=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"CG"}{"nm"}||0;
		my $m_CHG=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"CHG"}{"m"}||0;
		my $nm_CHG=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"CHG"}{"nm"}||0;
		my $m_CHH=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"CHH"}{"m"}||0;
		my $nm_CHH=$stat{"10kb_methylate_rat_of_tatal_cover_C"}{$chr}{$chr_bin}{"CHH"}{"nm"}||0;
		my ($plus,$minus,$CpG,$CHG,$CHH)=(0)x5;
		$plus=sprintf("%.2f",$m_plus * 100 /($m_plus+$nm_plus)) if($m_plus+$nm_plus > 0);
		$minus=sprintf("%.2f",$m_minus * 100 /($m_minus+$nm_minus)) if($m_minus+$nm_minus > 0);
		$CpG=sprintf("%.2f",$m_CpG * 100 / ($m_CpG+$nm_CpG)) if($m_CpG+$nm_CpG > 0);
		$CHG=sprintf("%.2f",$m_CHG * 100 / ($m_CHG+$nm_CHG)) if($m_CHG+$nm_CHG > 0);
		$CHH=sprintf("%.2f",$m_CHH * 100 / ($m_CHH+$nm_CHH)) if($m_CHH+$nm_CHH > 0);
		print OUT join("\t",$chr,$chr_bin,"plus",$plus),"\n";
		print OUT join("\t",$chr,$chr_bin,"minus",0-$minus),"\n";
		print OUT1 join("\t",$chr,$chr_bin,$CpG,$CHG,$CHH),"\n";
	}
}
close OUT;


if($chr_list){
	`Rscript $Bin/Chr_Methylat_stat.r $dOut $chr_list`;

}


#open OUT,">$dOut/10kb_methylate_rat_of_tatal_C";
#foreach my $chr (sort keys %{$stat{"10kb_methylate_rat_of_tatal_C"}} ) {
#	foreach my $chr_bin (sort{$a<=>$b}keys %{$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}} ) {
#		my $plus=sprintf("%.2f",$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"+"}{"m"}*100/($stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"+"}{"m"}+$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"+"}{"nm"}));
#		my $minus=sprintf("%.2f",$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"-"}{"m"}*100/($stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"-"}{"m"}+$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"-"}{"nm"}));
#		my $CpG=sprintf("%.2f",$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CG"}{"m"} * 100 / ($stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CG"}{"m"}+$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CG"}{"nm"}));
#		my $CHG=sprintf("%.2f",$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CHG"}{"m"} * 100 / ($stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CHG"}{"m"}+$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CHG"}{"nm"}));
#		my $CHH=sprintf("%.2f",$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CHH"}{"m"} * 100 / ($stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CHH"}{"m"}+$stat{"10kb_methylate_rat_of_tatal_C"}{$chr}{$chr_bin}{"CHH"}{"nm"}));
#		print OUT join("\t",$chr,$chr_bin,$plus,$minus,$CpG,$CHG,$CHH),"\n";
#	}
#}
#close OUT;


#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	XXX_bismark_bt2_pe.CX_report.txt,forced

		-o <file>	out file,forced

		-h		help

USAGE
	print $usage;
	exit;
}
