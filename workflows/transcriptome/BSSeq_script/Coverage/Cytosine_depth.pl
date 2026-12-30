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
my ($fIn,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($fIn and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
my %mC;
my %total_C;
if($fIn =~/gz$/){
	open IN,"gzip -dc $fIn|" or die $!;
}else{
	open IN,$fIn or die $!;
}
while (<IN>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	$mC{$lines[5]}{$lines[3]}++ if($lines[3] > 0);
	$total_C{$lines[5]}{$lines[3]+$lines[4]}++ if $lines[3]+$lines[4] >0;

}
foreach my $context (keys %mC) {
	open OUT,">".$dOut."/".$context.".coverage_depth";
	my $cumu=0;
	foreach my $dep (sort{$a<=>$b} keys %{$mC{$context}}) {
		$cumu+=$mC{$context}{$dep};
		print OUT join("\t",$dep,$mC{$context}{$dep},$cumu),"\n";
	}
	close OUT;
}

foreach my $context (keys %total_C) {
	open OUT,">".$dOut."/".$context.".Cytosine_depth";
	my $cumu=0;
	foreach my $dep (sort{$a<=>$b} keys %{$total_C{$context}}) {
		$cumu+=$total_C{$context}{$dep};
		print OUT join("\t",$dep,$total_C{$context}{$dep},$cumu),"\n";
	}
	close OUT;
}



`Rscript $Bin/CytosineDepth_plot.r $dOut`;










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
		-i <file>	CX Report,forced

		-o <dir>	out directory,forced

		-h		help

USAGE
	print $usage;
	exit;
}
