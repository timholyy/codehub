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
my ($fpkm,$read_count,$fOut);

GetOptions(
				"help|?" =>\&USAGE,
				"f:s"=>\$fpkm,
				"r:s"=>\$read_count,
				"o:s"=>\$fOut,
				) or &USAGE;
&USAGE unless ($fpkm and $read_count and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my %fpkms;
my %reads_count;

open FPKM,$fpkm or die $!;
chomp(my $head=<FPKM>);
my @heads=split "\t",$head;
while (<FPKM>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	map{$fpkms{$heads[$_]}{$lines[0]}=$lines[$_]}(1..$#heads);
}
close FPKM;

open READ,$read_count or die $!;
chomp($head=<READ>);
my @heads2=split "\t",$head;

comp_fpkm_reads_count(\@heads,\@heads2);
open OUT,">$fOut";
print OUT join("\t","ID",map{$_.":read_count\t".$_.":fpkm"}@heads[1..$#heads]),"\n";
while (<READ>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	print OUT join("\t",$lines[0],map{$lines[$_]."\t".$fpkms{$heads[$_]}{$lines[0]}}(1..$#heads)),"\n" ;
}
close READ;





sub comp_fpkm_reads_count{
	my @fpkm=@{$_[0]};
	my @read=@{$_[1]};
	if (scalar(@fpkm) != scalar(@read)) {
		die "colum number of fpkm and reads_count is different,something maybe wrong\n";

	}
	shift @fpkm;shift @read;
	my %hash1;
	my %hash2;
	map {$hash1{$_}=1}@fpkm;
	map {$hash2{$_}=1}@read;
	my $erro=0;
	foreach my $k(grep {!exists $hash2{$_}}@fpkm) {
		$erro++;
		print "in fpkm file ,sample $k is not exit in read_count\n";
	}
	foreach my $k(grep {!exists $hash1{$_}}@read) {
		$erro++;
		print "in read_count file ,sample $k is not exit in fpkm\n";
	}
	if ($erro > 0) {
		exit;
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
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-f <file>	fpkm/rpkm/tpm/cpm file,forced
		-r <file>	read 1 file,fastq format,forced
		-o <file>	read 2 file,fastq format,forced
		-h		help
USAGE
	print $usage;
	exit;
}
