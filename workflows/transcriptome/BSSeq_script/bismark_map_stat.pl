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
my ($map_dir,$deduplicate_dir,$fOut,$batch);

GetOptions(
				"help|?" =>\&USAGE,
				"map_dir:s"=>\$map_dir,
				"deduplicate_dir:s"=>\$deduplicate_dir,
				"o:s"=>\$fOut,
				"batch"=>\$batch,
				) or &USAGE;
&USAGE unless ($map_dir and $deduplicate_dir and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %hash;

my @files=`find $map_dir -name '*bismark_bt2_PE_report.txt' `;
my @files2=glob("$deduplicate_dir/*bismark_bt2_pe.deduplication_report.txt");

foreach my $file (@files,@files2) {
	chomp $file;
	my ($sample_id)=$file=~/([^\/]+)_clean_R1/;
	if ($batch) {
		$sample_id=~s/\d+\.//;
	}
	print join("\t",$sample_id,$file),"\n";
	open IN,$file or die $!;
	while (<IN>) {
		chomp $_;
		next if($_!~/\S/);
		if ($_=~/Sequence pairs analysed in total:\s+(\d+)/) {
			$hash{$sample_id}{"Reads in pairs"}+=$1;
		}
		if ($_=~/Number of paired-end alignments with a unique best hit:\s+(\d+)/) {
			$hash{$sample_id}{"Reads with unique best hit"}+=$1;
		}
		if ($_=~/Mapping efficiency:\s+([\.\d]+%)/) {
#			$hash{$sample_id}{"Mapping efficiency"}+=$1;
		}
		if ($_=~/Total number duplicated alignments removed:\s+\d+\s+\(([\d\.]+%)\)/) {
			$hash{$sample_id}{"Duplication rate"}=$1;
		}

	}
}


open OUT,">$fOut";
print OUT join("\t","Sample","Reads in pairs","Reads with unique best hit","Mapping efficiency","Duplication rate"),"\n";
foreach my $sample(sort keys %hash){
	$hash{$sample}{"Mapping efficiency"}=sprintf("%.2f",$hash{$sample}{"Reads with unique best hit"}*100/$hash{$sample}{"Reads in pairs"});
	print OUT join("\t",$sample,map{$hash{$sample}{$_}}("Reads in pairs","Reads with unique best hit","Mapping efficiency","Duplication rate")),"\n";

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
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-map_dir <dir>	bismark map result directory

		-deduplicate_dir <dir>	bismark deduplicate result directory

		-o <file>	output file
		-h		help

USAGE
	print $usage;
	exit;
}
