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
my ($DE_mRNA,$DE_sRNA,$target,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"DESeq_mRNA:s"=>\$DE_mRNA,
				"DESeq_sRNA:s"=>\$DE_sRNA,
				"Target:s"=>\$target,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless (-f $DE_mRNA and -f $DE_sRNA and $target and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$dOut||="./";
mkdir $dOut unless(-d $dOut);

my %mRNA=&Get_DEG($DE_mRNA,1,0.05);
my %sRNA=&Get_DEG($DE_sRNA,1,0.05);

my %targets;
open IN,$target or die $!;
while (<IN>) {
	chomp $_;
	next if(/^\s+$/);
	my @lines=split "\t",$_;
	if ($sRNA{"up"}{$lines[0]} and $mRNA{"down"}{$lines[1]}) {
		$targets{"link"}{$lines[0]}{$lines[1]}=$_;
		$targets{"point"}{"mirRNA"}{$lines[0]}="Up";
		$targets{"point"}{"gene"}{$lines[1]}="Down";
	}
	if ($sRNA{"down"}{$lines[0]} and $mRNA{"up"}{$lines[1]}) {
		$targets{"link"}{$lines[0]}{$lines[1]}=$_;
		$targets{"point"}{"mirRNA"}{$lines[0]}="Down";
		$targets{"point"}{"gene"}{$lines[1]}="Up";
	}
}
close IN;

open OUT,">$dOut/network_link.txt";
print OUT "mirRNA_id\tgene_id\n";
foreach my $sRNA (keys %{$targets{"link"}}) {
	foreach my $mRNA (keys %{$targets{"link"}{$sRNA}}) {
#		print OUT join("\t",$sRNA,$mRNA,$sRNA{"up"}{$sRNA}||$sRNA{"down"}{$sRNA},$mRNA{"up"}{$mRNA}||$mRNA{"down"}{$mRNA}),"\n";
		print OUT join("\t",$sRNA,$mRNA),"\n";
	}
}
close OUT;

open OUT2,">$dOut/gene_mirRNA_info.txt";
print OUT2 "id\ttype\tregulation\tcontrol\ttreat\tfoldChange\tpval\n";
foreach my $type (keys %{$targets{"point"}}) {
	foreach my $id (keys %{$targets{"point"}{$type}}) {
		print OUT2 join("\t",$id,$type,$targets{"point"}{"$type"}{$id},$sRNA{"up"}{$id}||$sRNA{"down"}{$id}||$mRNA{"up"}{$id}||$mRNA{"down"}{$id}),"\n";
	}
}


#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################


sub Get_DEG{
	my ($file,$fc,$pva)=@_;
	my %hash;
	open DEG,$file or die $!;
	while (<DEG>) {
		chomp $_;
		next if(/^$/ || /baseMean/);
		my @lines=split /\s+/,$_;
		next if($lines[6] eq 'NA');
		next if($lines[6] > $pva);
		next if($lines[5]!~/Inf/ && abs($lines[5]) < $fc );
		$hash{"up"}{$lines[0]}=join("\t",@lines[2,3,4,6]) if($lines[2] < $lines[3]);
		$hash{"down"}{$lines[0]}=join("\t",@lines[2,3,4,6]) if($lines[2] > $lines[3]);
	}
	close DEG;
	return %hash;
}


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
		-DESeq_mRNA <file>	read 1 file,fastq format,forced
		-DESeq_sRNA <file>	read 2 file,fastq format,forced
		-Target <file>	read 1 file,fastq format,forced
		-o <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
