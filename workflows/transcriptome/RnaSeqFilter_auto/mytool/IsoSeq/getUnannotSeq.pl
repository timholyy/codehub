#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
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
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--transcript', '-t', required => 1, type => "Scalar", help => "transcript fasta file");
$arguments -> add_arg('--annotation', '-a', required => 1, type => "Scalar", help => "annotation file");
$arguments -> add_arg('--out', '-o', required => 1, type => "Scalar", help => "output file ");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################

my $fIn = $opt->transcript;
my $annotation=$opt->annotation;
my $fOut=$opt->out;
my %unannot;

open IN,$annotation or die $!;
while (<IN>) {
	chomp $_;
	next if ($_=~/^$/);
	my @lines=split "\t",$_;
	$unannot{$lines[0]}=1 unless (grep{$_ ne '-'}@lines[2..$#lines]) ;
}
close IN;


open FA,$fIn or die $!;
open OUT,">".$fOut;
my $seqname;
while (<FA>) {
	next if ($_=~/^\S$/);
	if ($_=~/^>(\S+)/) {
		$seqname=$1;
	}
	print OUT $_ if(defined $unannot{$seqname}); 
}

close FA;close OUT;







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
