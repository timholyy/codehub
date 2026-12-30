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
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				) or &USAGE;
&USAGE unless ($fIn and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
open (IN,$fIn) or die $!;

#$/=">";
my %hash;
my $total;
open (UPSET,">$dOut/annotation.upset.xls") or die $!;
my $head=<IN>;
chomp $head;
my @heads=split "\t",$head;
print @heads;
my @iters=grep{$heads[$_] ne "eggNOG_Category"}(2..$#heads);

print join("\t",map{$heads[$_]}@iters),"\n";
print UPSET join("\t","ID",map{$heads[$_]}@iters),"\n";


while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\t/,$_;
	my $all=0;
	foreach my $k (@iters) {
		if($lines[$k] ne '-'){
			$hash{$heads[$k]}++;
			$all++;
		}
	}
	$hash{"All"}++ if($all == scalar(@iters));
	$total++;
	print UPSET join("\t",$lines[0],map{my $tag=1 ;$tag=0 if($_ eq "-");$tag}@lines[@iters]),"\n";
}
close IN;

close UPSET;
open (OUT,">$dOut/annotation.summary.xls") or die $!;
print OUT "Database\tNumber\tPercentage\n";
foreach my $db (@heads[@iters]) {
	print OUT $db,"\t",sprintf("%d\t%.2f\n",$hash{$db},$hash{$db}*100/$total);
}
print OUT "In all database\t",sprintf("%d\t%.2f\n",$hash{"All"},$hash{"All"}*100/$total);
close OUT;

`Rscript  $Bin/ann.r $dOut/annotation.summary.xls $dOut`;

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
		-i <file>	input file,xxx format,forced

		-o <file>	output directory,optional

		-h		help

USAGE
	print $usage;
	exit;
}
