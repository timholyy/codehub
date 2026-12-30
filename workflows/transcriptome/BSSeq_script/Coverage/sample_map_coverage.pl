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
my ($dIn,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$dIn,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($dIn and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my $bedtools="bedtools";
my @samples;
mkdir $dOut unless(-d $dOut);
my @bam=`find $dIn -name '*bam'`;
foreach my $file (@bam) {
	chomp $file;
	my ($sample)=$file=~/([^\/]+).sort/;
	push @samples,$sample;
	if (! -f "$dOut/genome"){
		open TMP,"samtools view -H $file |" or die $!;
		open GENOME,">$dOut/genome";
		while(<TMP>){
			chomp $_;
			next unless($_=~/^\@SQ/);
			my @lines=split "\t",$_;
			$lines[1]=~s/SN://;
			$lines[2]=~s/LN://;
			print GENOME $lines[1],"\t",$lines[2],"\n";
		}
		close GENOME;
		close TMP;
	}
	`$bedtools genomecov -ibam $file -g $dOut/genome > $dOut/$sample.bedtools.res`;
}
my %total;
open TOT,">$dOut/total.cov.txt";
print TOT join("\t","Sample","Depth","Base Number","Base Rate","Cumulative Base Rate"),"\n";
foreach my $sample (@samples) {
	my $count=0;
	open RES,"$dOut/$sample.bedtools.res" or die $!;
	open TMP,">$dOut/$sample.cov.txt";
	print TMP join("\t","Depth","Base Number","Base Rate","Cumulative Base Rate"),"\n";
	while (<RES>) {
		chomp $_;
		next if($_!~/\S/||$_!~/^genome/);
		my (undef,@lines)=split "\t",$_;
		$lines[3]*=100;
		print TMP join("\t",@lines[0,1],sprintf("%.2f\t%.2f",$lines[3],$lines[3]+$count)),"\n";
		print TOT join("\t",$sample,@lines[0,1],sprintf("%.2f\t%.2f",$lines[3],$lines[3]+$count)),"\n";
		$count+=$lines[3];
	}
	close TMP;close RES;
}
close TOT;
`Rscript $Bin/sample_coverage.r $dOut`;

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
	#ï¿½ï¿½È¡ï¿½Ö·ï¿½ï¿½ï¿½ï¿½ï¿½ï¿½ÐµÄ·ï¿½ï¿½íª®íµ²ï¿½ï¿½ï¿½ï¿½Ð£ï¿½ï¿½ï¿½ï¿½Ö·ï¿½ï¿½ï¿½ï¿½ï¿½Ê½ï¿½ï¿½ï¿½Ø¡ï¿½ATTCCC->GGGAAT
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
		-bam <file>	sorted bam ,bam format,mutil sample use \',\' splice,forced

		-o <dir>	out directory,forced


		-h		help

USAGE
	print $usage;
	exit;
}
