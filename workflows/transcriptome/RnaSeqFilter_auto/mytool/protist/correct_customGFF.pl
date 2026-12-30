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
#print OUT "##gff-version 3\n#!gff-spec-version 1.21\n";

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
#	if ($list[8]=~/Parent=(.*?);/){
#		my $gene_id=$1;
#		if ($list[8]=~/gene=(.*?);/) {
#			my $gene_name=$1;
#			$hash{$gene_id}=$gene_name;
#		}
#		$list[8]="ID=$gene_id.1;".$list[8];
#	}
	push @info,[@list];
}

for my $tag (@info) {
	my @attr=@$tag;
#	if ($attr[2] eq "gene") {
#		my ($id)=$attr[8]=~/ID=(.*\d+)/;
#		if ($hash{$id}) {
#			print OUT join("\t",@attr[0..8]).";Name=$hash{$id};locus_tag=$id\n";
#		}else{
#			print OUT join("\t",@attr[0..8])."\n";
#		}
#	}else{
		print OUT join("\t",@attr[0..8])."\n";
#	}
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
