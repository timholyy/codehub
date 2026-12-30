#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$fOut,$org);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"i:s"=>\$fIn,
				"org:s"=>\$org,
				) or &USAGE;
&USAGE unless ($fIn and $fOut and $org
);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
open (IN,$fIn) or die $!;
open (OUT,">$fOut") or die $!;
select OUT;
$|=1;
$/=">";

while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\n/,$_;
	my $name=shift @lines;
	$name=~s/(\S+)(\s)?.*/$1/;
#	print $name,"\n";
	my $seq=join("",@lines);
	my $len=length($seq);
	my $N_len= $seq=~s/N//g;
	print OUT ">",$name,"\t/len=",$len,"\t/nonNlen=",$len-$N_len,"\t/org=",$org,"\n";
	$seq="";
	@lines=();
	
=cut
	my @bases=split "",$seq;
	my %b;
	foreach my $base (@bases) {
		$b{$base}++;
	}
	$b{"N"}||=0;
	print OUT ">",$name,"\t/len=",$len,"\t/nonNlen=",$len-$b{"N"},"\t/org=",$org,"\n";
=cut
}

close IN;
close OUT;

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
		-i <file>	genome.fasta,xxx format,forced

		-o <file>	output file, xx.hdrs

		-org <string>	organism, such as Drosophila_melanogaster	

		-h		help

USAGE
	print $usage;
	exit;
}
