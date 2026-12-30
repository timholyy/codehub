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
my ($fOut , $trans);
GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"transcript:s"=>\$trans,
				) or &USAGE;
&USAGE unless ($fOut and $trans);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my %groups;
my %fa;
$/=">";
open FA,"$trans" or die $!;
while (<FA>) {
	chomp $_;
	next if (/^$/);
	my @lines=split "\n",$_;
	my $name=shift @lines;
	$name=~s/^(\S+).*/$1/;
	my ($group)=$name=~/(c\d+_g\d+)/;
	if ($name=~/TRINITY_DN/) {
		($group)=$name=~/(TRINITY_DN\d+_c\d+_g\d+)/;
	}
	if ($name=~/TRINITY_GG/) {
		($group)=$name=~/(TRINITY_GG_\d+_c\d+_g\d+)/;
	}
	my $seq=join "",@lines;
#	$fa_len{$name}=length $seq;
	$groups{$group}||=$seq;
	$groups{$group}=$seq if(length $seq > length $groups{$group});
}
close FA;
open OUT,">$fOut";
foreach my $group (sort keys %groups) {
	 print OUT ">",$group,"\n",$groups{$group},"\n";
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
		-transcript <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
