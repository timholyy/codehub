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
my ($dOut,$cleandir,$rawdir);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"clean:s"=>\$cleandir,
				"raw:s"=>\$rawdir,
				) or &USAGE;
&USAGE unless ( $rawdir and $cleandir and $dOut );

mkdir ($dOut) unless (-d $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my @clean_summarys=`find $cleandir -name '*fastq_stat.summary'`;
my   @raw_summarys=`find $rawdir -name '*fastq_stat.summary'`;

if (scalar(@clean_summarys) != scalar(@raw_summarys)) {
	print "warning:find different number of files in rawdir and cleandir \n";
	print join("\t",sort(@clean_summarys,@raw_summarys)),"\n";
	
}
foreach my $file (@raw_summarys) {
	chomp $file;
	my ($sample)=$file=~/([^\/]+).fastq_stat.summary/;
	my $raw=`sed -n '2p' $file`;
	my $clean=`sed -n '2p' $cleandir/$sample.fastq_stat.summary `;
	chomp($raw,$clean);
	my @rawdata=split("\t",$raw);
	$rawdata[1]*=2;
	($rawdata[0])=$rawdata[0]=~/(.*).fastq_stat/;
	my @cleandata=split "\t",$clean;
	$cleandata[1]*=2;
	shift @cleandata;
	map{$cleandata[$_]="-"}(8,9,10,11);
	open OUT,">$dOut/$sample.summary";
	print OUT "Sample	Raw_Read_Number	Raw_Bases	Raw_Avg_Read_Length	Raw_N_num	Raw_N_rate	Raw_GC_number	Raw_GC_content	Raw_ATCG_number	Raw_Q20_number	Raw_Q20_rate	Raw_Q30_number	Raw_Q30_rate	Trimmed_Read_Numbe	Trimmed_Bases	Timmed_Avg_Read_Length	Trimmed_N_num	Trimmed_N_rate	Trimmed_GC_number	Trimmed_GC_content	Trimmed_ATCG_number	Trimmed_Q20_number	Trimmed_Q20_rate	Trimmed_Q30_number	Trimmed_Q30_rate	Useful_read%	Useful_bases%\n";
	print OUT join("\t",@rawdata,@cleandata,sprintf("%.2f",$cleandata[0]*100/$rawdata[1]),sprintf("%.2f",$cleandata[1]*100/$rawdata[2])),"\n";
	close OUT;
}
#`cat $dOut/*.summary| sed  '/Sample/d'|cut -f 1,2,3,8,11,13|sed '1i Sample\tReads Num.\tTotal Bases (bp)\tGC (%)\tQ20 (%)\tQ30 (%)' > $dOut/raw_data.txt`;
#`cat $dOut/*.summary| sed  '/Sample/d'|cut -f 1,14,15,26- | sed '1i Sample\tHQ Reads\tHQ Data (bp)\tHQ Reads %\tHQ Data %'> $dOut/clean_data.txt`;
#`sh $Bin/merge.sh $dOut`;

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

sub max{#&max(lists or arry);
	my $max=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$max=$max>$temp?$max:$temp;
	}
	return $max;
}

################################################################################################################

sub min{#&min(lists or arry);
	my $min=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$min=$min<$temp?$min:$temp;
	}
	return $min;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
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
      Modify:	
 Description:	This program is used to ......
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-m <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
