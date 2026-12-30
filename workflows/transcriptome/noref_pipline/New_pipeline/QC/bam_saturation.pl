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
my ($bam,$dOut,$key);

GetOptions(
				"help|?" =>\&USAGE,
				"bam:s"=>\$bam,
				"o:s"=>\$dOut,
				"k:s"=>\$key
				) or &USAGE;
&USAGE unless ($bam and $dOut and $key);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my $sum=`samtools view $bam |wc -l`;
chomp $sum;
my $table_command="samtools view $bam | awk 'BEGIN{FS=OFS=\"\\t\"}\$0!~/^\@/&&\$6~/M/{a[\$3]++}END{for(i in a){print i,a[i]}}' > $bam.table";
`$table_command `;
`sh $Bin/saturation.sh $sum $bam.table $bam > $dOut/$key.saturation`;
`Rscript $Bin/resample.r $dOut/$key.saturation `;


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
		-bam	<file>	bam file,
		-o		<directery>	output dir,
		-h		help

USAGE
	print $usage;
	exit;
}
