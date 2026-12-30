#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use lib $Bin.'/src';

use ParseDirTree;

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

$arguments -> add_arg('--input', '-i', required => 0, type => "Scalar", help => "input file ,directory tree file, only directory structure ,do not contain file in it");
$arguments -> add_arg('--output', '-o', required => 0, type => "Scalar", help => "output file  ");
$arguments -> add_arg('--tag', '-t', required => 0,choices => [ 'refmRNA', 'norefmRNA' ], type => "Scalar", help => "cloud pip name  ,  if select and no input, this script will read the default tree file");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################
my $input=$opt->input;
my $output=$opt->output;
my $tag=$opt->tag;

if ((!$input || ! -f $input) && !$tag) {
	die "--input or --tag should be select, --input must be file\n";
}


my $outhandle= \*STDOUT;

if (defined $output) {
	open $outhandle,">$output" or die $!." $output";
}

my $treefile;

if (defined $tag) {
	$treefile="$Bin/src/$tag/upload.dir.tree.txt";
	die "can not find default tree file for $tag \n" if !-f $treefile;
}

if (defined $input) {
	$treefile=$input;
}

my %hash=&ParseDirTree::TreeToHash($treefile);

my @paths=&ParseDirTree::joinPath(\%hash);


print $outhandle join("\n",sort @paths),"\n";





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
