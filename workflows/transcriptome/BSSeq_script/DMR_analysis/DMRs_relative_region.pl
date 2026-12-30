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
my ($fIn,$dOut,$region,$annotation);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				"g:s"=>\$region,
				"annotation:s"=>\$annotation,
				) or &USAGE;
&USAGE unless ($fIn and $dOut and $region and $region);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my %annotations;
if ($annotation && -f $annotation) {
	%annotations=&Get_Annotation($annotation);
print scalar(keys %annotations),"\n";
}

mkdir $dOut unless(-d $dOut);


my $in_tmp=basename($region);
#`sort -k1V -k2n $region > $dOut/$in_tmp.sorted ` ;
#$region="$dOut/$in_tmp.sorted ";

$in_tmp=basename($fIn);
my $head=`sed -n '1p' $fIn`;
chomp $head;
`sed '1d' $fIn |sort -k1V -k2n > $dOut/$in_tmp.sorted`;
$fIn="$dOut/$in_tmp.sorted";

open OUT,">$dOut/$in_tmp";
open IN,"bedtools intersect -a $fIn -b $region -wb -loj | ";
print OUT $head,"\tgene_id\tdescription\n";
while (<IN>) {
	chomp $_;
	next if($_!~/\S/);
	my @lines=split "\t",$_;
	next if($lines[9] eq ".");
	my $description=  defined $annotations{"Description"}{$lines[13]} ? $annotations{"Description"}{$lines[13]} : $lines[14] ;
	$description||="-";
	print OUT join("\t",@lines[0..8],$lines[13],$description),"\n";
}
close OUT;


#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
sub Get_Annotation{
	my $infile=shift @_;
	my %hash;
	open ANNO,$infile or die $!;
	my $head=<ANNO>;
	chomp $head;
	my @heads=split "\t",$head;
	foreach my $i (0..$#heads){
		if($heads[$i] eq "KO"){
			$heads[$i]="KEGG";
		}
		if ($heads[$i] =~/^name/i||$heads[$i]=~/^symbol/i) {
			$heads[$i]="Name";
		}
	}
	while (<ANNO>) {
		chomp $_;
		s/\r//;
		my @lines=split "\t",$_;
		for (my $i=1;$i < @heads ;$i++) {
			$hash{$heads[$i]}{$lines[0]}=$lines[$i] unless($lines[$i] eq '-' ||  $lines[$i] eq '');
		}
	}
	close ANNO;
	shift @heads;
	$hash{"head"}=\@heads;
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
	#........................ATTCCC->GGGAAT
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
		-i <file>	DSS result file,text format,forced

		-g <file>	gene region file,text format,forced

		-annotation <file>	gene annotation file,text format,forced


		-o <dir>	output directory,forced

		-h		help

USAGE
	print $usage;
	exit;
}
