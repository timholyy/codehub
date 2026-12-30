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

$arguments -> add_arg('--r1', required => 1, type => "Scalar", help => "r1 file ");
$arguments -> add_arg('--r2', required => 1, type => "Scalar", help => "r2 file ");
$arguments -> add_arg('--sample', required => 1, type => "Scalar", help => "sample name , rRNA rate will store in sample.summary");
#$arguments -> add_arg('--file', required => 0, type => "Scalar", help => "text file , list sampleName\\t\\tR1\\tR2,will discard --r1 --r2 --sample");
$arguments -> add_arg('--out', '-o', required => 1, type => "Scalar", help => "output file or directory ");
$arguments -> add_arg('--cut', required => 1, type => "Scalar", help => " cut data , default use 100000 reads " ,default=> 100000);

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################

my $R1=$opt->r1;
my $R2=$opt->r2;
my $outdir=$opt->out;
my $sampleName=$opt->sample;
my $cut=$opt->cut;


mkdir $outdir unless(-d $outdir);

my $silvaDB="/Business/psn_company/t01/public/Database/silva/silva.fa";

=cut
my $i=1;
foreach my $file ($R1,$R2) {
	my $fileName=basename($file);
	if ($file=~/gz$/) {
		open IN,"gzip -dc $file|" or die $!;
#		open OUT,"|gzip -c > $outdir/$sampleName.R$i.fq.gz" or die $!;
	}else{
		open IN,$file or die $!;
	}
                open OUT,"|gzip -c > $outdir/$sampleName.R$i.fq.gz" or die $!;

	while (<IN>) {
		last if $. > $cut * 4;
		print OUT $_;
	}
	close IN;
	close OUT;
	$i++;
}
=cut
my $fastpCommand="fastp -i $R1 -I $R2 -o $outdir/$sampleName.R1.fq.gz -O $outdir/$sampleName.R2.fq.gz -3 -W 5 -j  $outdir/$sampleName.json --html  $outdir/$sampleName.html --reads_to_process $cut";
system($fastpCommand);

my $bowtie2="bowtie2 -x $silvaDB -1 $outdir/$sampleName.R1.fq.gz -2 $outdir/$sampleName.R2.fq.gz -S /dev/null -p 10 2>$outdir/$sampleName.summary.txt";

` $bowtie2 `;






#######################################################################################
#print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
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
