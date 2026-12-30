#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use LSF RaiseError => 0, PrintError => 1, PrintOutput => 0;
use LSF::JobManager;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($dIn,$dOut,$conversion);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$dIn,
				"c:s"=>\$conversion,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($dIn and $dOut and $conversion);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %conversion;
open CON,$conversion or die $!;
while (<CON>) {
	chomp $_;
	next if(!/\S/||/conversion/);
	my @lines=split "\t",$_;
	%conversion=(%conversion,$lines[0]=>$lines[1]);
}

my @CX_files=glob($dIn."/*CX_report.txt");
mkdir $dOut unless(-d $dOut);
#open SH,">$dOut/calculate.sh";
my $m = LSF::JobManager->new(-q=>'Sharedqueue2',-R=>"affinity[thread(2)]");
foreach my $file (@CX_files) {
	my ($sample)=$file=~/([^\/]+)_clean/;
	my $lsf_job= LSF::Job->new();
	my $command=join(" ","perl","$Bin/call_methylated_site.pl","-s",$sample,"-cx",$file,"-r",$conversion{$sample},"-o",$dOut);
	$m->submit(-o=>$dOut."/$sample.\%J.log",-o=>$dOut."/$sample.\%J.err",$command);
}

$m->wait_all_children(  );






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
		-i1 <file>	read 1 file,fastq format,forced

		-i2 <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
