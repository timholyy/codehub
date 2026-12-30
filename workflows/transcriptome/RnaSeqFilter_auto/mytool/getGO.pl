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
my ($infile,$gff,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"g:s"=>\$gff,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
my %gene;
my $GO_anno_num;

open (IN,"$infile") or die $!;
open (OUT,">$outfile") or die $!;
<IN>;
while (<IN>) {
	chomp;
	my ($genename,$org,$go,$gene_id)=(split/\t/,$_)[4,5,6,7];
	if (!$org || !$go || !$genename) {
		next;
	}
	next if ($org!~/Zea mays/);
	next if (!$gene_id);

	$go=~s/\s+//g;
#	for(split/\s+/,$genename){
#		push @{$gene{$_}},(split/;/,$go);
#	}
	for(split/;/,$gene_id){
		push @{$gene{$_}},(split/;/,$go);
	}

}


open (IN,"$gff") or die $!;
while (<IN>) {
	chomp;
	next if (/^#/);
	next if (/^$/);
	my @list=split/\t/;
	if ($list[2]=~/gene/) {

		my ($geneid)=$list[8]=~/gene_id \"(.*?)\"/;
		my ($gene_db_id)=$list[8]=~/GeneID:(\d+?)"/;
		my ($gene_name)=$list[8]=~/gene\s+\"(.*?)\"/;
		my ($old_locus_tag)=$list[8]=~/old_locus_tag\s+\"(.*?)\"/;

#		my ($geneid)=$list[8]=~/ID=(.*?);/;
#		my ($gene_name)=$list[8]=~/Name=(.*?);/;
#		my ($gene_db_id);
#		my ($old_locus_tag)=$list[8]=~/locus_tag=(.*?)/;

		if ($gene_db_id && $gene{$gene_db_id}) {
			my %go_hash;
			my @uniq_go=grep {$go_hash{$_}++;$go_hash{$_}<2} @{$gene{$gene_db_id}};
			print OUT "$geneid\t".join(";",@uniq_go)."\n";
		}
		if ($geneid && $gene{$geneid}) {
			my %go_hash;
			my @uniq_go=grep {$go_hash{$_}++;$go_hash{$_}<2} @{$gene{$geneid}};
			print OUT "$geneid\t".join(";",@uniq_go)."\n";
		}
		if ($gene_name && $gene{$gene_name}) {
			my %go_hash;
			my @uniq_go=grep {$go_hash{$_}++;$go_hash{$_}<2} @{$gene{$gene_name}};
			print OUT "$geneid\t".join(";",@uniq_go)."\n";
		}
		if ($old_locus_tag && $gene{$old_locus_tag}) {
			my %go_hash;
			my @uniq_go=grep {$go_hash{$_}++;$go_hash{$_}<2} @{$gene{$old_locus_tag}};
			print OUT "$geneid\t".join(";",@uniq_go)."\n";
		}
	}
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
		-g <gff>
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
