#!/usr/bin/perl
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use threads;
use Cwd qw(abs_path getcwd);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $BEGIN_TIME=time();

my($dOut, $n, $dna, $hrds);
GetOptions(
	"h|?" =>\&USAGE,
	"o:s"=>\$dOut,
	"n:i"=>\$n,
	"hrds:s"=>\$hrds,
	"dna:s"=>\$dna,
) or &USAGE;
&USAGE unless ($hrds && $dna && @ARGV);
$n ||= 12;
$dOut ||= ".";
mkdir $dOut unless (-d $dOut);
unlink "$dOut/run.log" if -f "$dOut/run.log"; # clear the run.log file

my %bam;
my @samples;
foreach my $argv (@ARGV){
        my ($sample,$bam)=split /:/,$argv;
        $bam{$sample}=abs_path($bam);
        push @samples,$sample;
}


# split bam files of samples in $n threads
mkdir "$dOut/splitBam" unless -d "$dOut/splitBam";
my @splitThreads;
my $i;
foreach my $sample (@samples){
	$i++;	
	$splitThreads[$i-1] = threads->create( sub { 
		my $cmd = "perl $SCRIPT_PATH->{'Tools-splitBam'} -bam $bam{$sample} -hrds $hrds -prefix $sample -n $n -o $dOut/splitBam";
		#my $cmd = "perl $Bin/splitBam.pl -bam $bam{$sample} -hrds $hrds -prefix $sample -n $n -o $dOut/splitBam";
		logger($cmd);
#		`$cmd`;
		`bsub -q psnpublic -I -n 3 -R \"span[hosts=1]\"  $cmd `;
		logger("split bam file for $sample done.");
	});		
	if($i == 30){
        map { $_->join() } @splitThreads; #block the main process until all threads in @splitThreads done
        $i = 0;
        @splitThreads = ();	
	}
	sleep 10;
}
map { $_->join() } @splitThreads; #block the main process until all threads in @splitThreads done

# sample_list will be used by varscan
open LIST, ">$dOut/sample_list";
print LIST join("\n", @samples), "\n";
close LIST;

# run varscan in $n threads
mkdir "$dOut/splitVcf" unless -d "$dOut/splitVcf";
my @snpThreads;
for (my $i=0; $i<$n; $i++){
	$snpThreads[$i] = threads->create(\&runVarScan, $i);
	sleep 10;
}
my @vcf = map { $_->join() } @snpThreads;
#print join("\n", @vcf), "\n";

#merge all vcf result
my $cmd = "grep '^#' $vcf[0] > $dOut/head";
logger($cmd);
`$cmd`;
$cmd = "cat @vcf |grep -v '^#' | cat $dOut/head - >$dOut/variants.vcf";
logger($cmd);
`$cmd`;

print STDOUT "\nDone. Total elapsed time : ", time()-$BEGIN_TIME, "s\n";



sub runVarScan{
	my $n = $_[0];

	my $cmd ="$PATH_IN_ENV->{'samtools'} mpileup -f $dna ".join(" ", map{"$dOut/splitBam/$_.$n.bam"} @samples).
	#my $cmd ="samtools mpileup -f $dna ".join(" ", map{"$dOut/splitBam/$_.$n.bam"} @samples).
		 " | java -jar $PATH_IN_ENV->{'VarScan'} mpileup2cns".
		 #" | java -jar /YZGROUP/personalbio/transcriptome/work/shenl/bin/Trans_noref_new/Expression/VarScan.v2.3.7.jar mpileup2cns".
		 " --p-value 0.01".
		 " --min-avg-qual 20".
		 " --variants".
		 " --vcf-sample-list $dOut/sample_list".
		 " --output-vcf > $dOut/splitVcf/$n.variants.vcf";
	logger($cmd);
	open SH,">$dOut/splitVcf/$n.sh";
	print SH $cmd,"\n";
	close SH;
	`bsub -q psnpublic -I -n 4 -R \"span[hosts=1]\" sh $dOut/splitVcf/$n.sh `;
	logger("VarScan for bam files of number $n done.");

	return "$dOut/splitVcf/$n.variants.vcf";
}

sub logger {
	my $msg = $_[0];

	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst) = localtime(time());
	my $curTime = sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);

	open LOG, ">>$dOut/run.log";
	chomp $msg;
	print LOG "[$curTime] $msg\n";
	close LOG;
}

sub USAGE {
	my $usage=<<"USAGE";
Usage:perl $0 -dna reference.fa -n 10 -hrds hrds.txt -o outdir sampleA:sampleA.bam sampleB:sampleB.bam ...
Options:
	<bam file>	bam file of samples, separated by space
	-o <dir>	output directory, optional, default ./
	-n <num>	split file number, optional, default 10
	-hrds <file>	hrds file,forced
	-dna <file>	reference.fa, forced
	-h	help

USAGE
	print $usage;
	exit;
}

