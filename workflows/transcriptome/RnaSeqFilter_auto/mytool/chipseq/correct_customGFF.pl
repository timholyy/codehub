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
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($infile,$outfile);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
open (IN,"$infile") or die $!;
open (OUT,">$outfile") or die $!;

my %hash;
my @info;
while (<IN>) {
	chomp;
	if (/^#/) {
		print OUT "$_\n";
		next;
	};
	next if (/^$/);
	last if (/^>/);
	my @list=split/\t/;
	if ($list[8]) {
		if ($list[2] eq "CDS" && $list[8]=~/gene_id\s+\"(.*?)\".*transcript_id\s+\"(.*?)\"/) {
			my $gene_id=$1;
			my $trans_id=$2;
			if (!$hash{$gene_id}{$trans_id}) {
				$hash{$gene_id}{$trans_id}{'min'}=$list[3];
				$hash{$gene_id}{$trans_id}{'max'}=$list[4];
			}else{
				$hash{$gene_id}{$trans_id}{'min'}=$hash{$gene_id}{$trans_id}{'min'}<$list[3] ? $hash{$gene_id}{$trans_id}{'min'} : $list[3];
				$hash{$gene_id}{$trans_id}{'max'}=$hash{$gene_id}{$trans_id}{'max'}>$list[4] ? $hash{$gene_id}{$trans_id}{'max'} : $list[4];
			}
		}
	}
	push @info,[@list];
}

for my $tag (@info) {
	my @attr=@$tag;
	my $gene_id;
	my $trans_id;

	if ($attr[8] && $attr[8]=~/gene_id\s+\"(.*?)\".*transcript_id\s+\"(.*?)\"/) {
		$gene_id=$1;
		$trans_id=$2;
		$attr[8]=~s/unknown_transcript_1/$gene_id.t1/g;
	}
	if ($attr[2] eq "CDS") {
		my @exon=@attr;
		if ($attr[6] eq "+" && $attr[4]==$hash{$gene_id}{$trans_id}{'max'}) {
			$exon[4]=$attr[4]+3;
		}
		if ($attr[6] eq "-" && $attr[3]==$hash{$gene_id}{$trans_id}{'min'}) {
			$exon[3]=$attr[3]-3;
		}
		$exon[2]="exon";
		print OUT join("\t",@exon[0..8])."\n";
	}
	print OUT join("\t",@attr[0..8])."\n";
}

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
