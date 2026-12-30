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
my ($GTF,$outfile);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$GTF,
				"o:s"=>\$outfile,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($GTF);
#######################################################################################
#Main
#######################################################################################


my %hash;

open (my $gtf,"$GTF") or die $!;
open (my $fout,">$outfile") or die $!;
print $fout "#feature\tclass\tassembly\tassembly_unit\t"
	."seq_type\tchromosome\tgenomic_accession\t"
	."start\tend\tstrand\tproduct_accession\tnon-redundant_refseq\t"
	."related_accession\tname\tsymbol\tGeneID\tlocus_tag\t"
	."feature_interval_length\tproduct_length\tattributes\n";
while (<$gtf>) {
	chomp;
	my @list=split/\t/;
	if ($list[2] eq "gene") {

		my ($locus_tag)=$list[8]=~/locus_tag\s+\"(.*?)\"/;
		my ($gene_name)=$list[8]=~/Name\s+\"(.*?)\"/;
		my ($gene_id)=$list[8]=~/gene_id\s+\"(.*?)\"/;

		$locus_tag=$locus_tag ? $locus_tag : $gene_id;
		$gene_name||="-";

		my ($gene_biotype)=$list[8]=~/gene_biotype\s+\"(.*?)\"/;
		$gene_biotype=$gene_biotype eq "protein_coding" ? "protein_coding" :
					$gene_biotype eq "tRNA" ? "tRNA" : "rRNA";
		my ($scaffold)=$list[0]=~/ref\|(.*?)\|/;
		my $len=$list[4]-$list[3]+1;
		print $fout "gene\t$gene_biotype\t-\t-\t-\t\t$scaffold\t$list[3]\t$list[4]\t$list[6]\t-\t-\t-\t-\t$gene_name\t-\t$locus_tag\t$len\n";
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
		-i <input>	input GTF file,
		-o <output>	output feature table file,
		-h		help

USAGE
	print $usage;
	exit;
}
