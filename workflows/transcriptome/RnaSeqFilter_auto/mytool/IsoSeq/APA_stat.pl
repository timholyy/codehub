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

$arguments -> add_arg('--input', '-i', required => 1, type => "Array", split => ",", help => "input file ,path to polyA_summary.csv, split by \",\" if more than one");
$arguments -> add_arg('--out', '-o', required => 1, type => "Scalar", help => "output file or directory ");
$arguments -> add_arg('--dirname', '-n', required => 0, type => "Bool", help => "sample name from last dir name ",default=>1);

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################


my @input=@{$opt -> input};
my $outdir=$opt->out;
my %stats;
my @heads;
foreach my $file (@input) {
	my ($sample)=$file=~/([^\/]+)\/[^\/]+\/[^\/]+$/;
	print $file,"\n";
	open IN,$file or die $!;
	<IN>;
	while (<IN>) {
		chomp $_;
		my @lines=split "\t",$_;
		$stats{$sample}{ $lines[3] > 5 ? ">5" : $lines[3] }++;
	}
	close IN;
}

mkdir $outdir unless(-d $outdir);

open OUT,">".$outdir."/APA_summary.txt" ;
print OUT join("\t","Sample",1..5,">5"),"\n";
foreach my $sample (sort keys %stats) {
	print OUT join("\t",$sample,map{$stats{$sample}{$_}}(1..5,">5")),"\n";
}
close OUT;

`Rscript $Bin/plot_APA_barplot.r $outdir/APA_summary.txt $outdir`;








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
