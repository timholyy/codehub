#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads ('exit' => 'threads_only');
use threads::shared;
use Thread::Queue;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$dOut,$clean, $t,$only_rRNA,$no_rRNA,$debug,$cut);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"raw:s"=>\$fIn,
				"clean:s"=>\$clean,
				"t:i" =>\$t,
				"cut:i" =>\$cut,
				"only_rRNA!" => \$only_rRNA,
				"no_rRNA!" => \$no_rRNA,
				"debug!" => \$debug,
				) or &USAGE;
&USAGE unless ($fIn);
$dOut ||= ".";
mkdir $dOut unless(-d $dOut);
mkdir "$dOut/run_log" unless(-d "$dOut/run_log");
$t ||= 8;
$cut ||= 1000000;


my @threads;
my $q = Thread::Queue->new();


my @rRNA_commands=();

print "start reading raw_fastq\n" if $debug;
open (IN,$fIn) or die $!;
my %dataSet;
while (<IN>) {
	print $_ if $debug;
	chomp;
	next if (/^$/||/^\#/);
	my ($sample,$library, $R1, $R2 ,$cutdata)=split /\s+/,$_;
	if($R1 eq $R2){
		die  "in config file line $. ,R1 and R2 file is same , skip it\n";
		next ;
	}
	my ($fq1,$fq2)=(basename($R1),basename($R2));
	if ($fq1!~/$library/) {
		die  "in config file line $. ,$fq1 file didnt match libraryID $library , skip it\n";
		next;
	}elsif ($fq2!~/$library/) {
		die  "in config file line $. ,$fq2 file didnt match libraryID $library , skip it\n";
		next;
	}
	push @rRNA_commands,"perl $Bin/map_rRNA.pl --r1  $R1 --r2 $R2 --sample $sample -o $dOut/rRNA --cut $cut" if !exists $dataSet{$sample};
	push @{$dataSet{$sample}{'R1'}},$R1;
	push @{$dataSet{$sample}{'R2'}},$R2;
	if (defined $cutdata) {
		$dataSet{$sample}{"cutdata"}=$cutdata;
	}
#	system($rrnaCmd);
}
close IN;

$t= scalar(keys %dataSet) if ($t > scalar(keys %dataSet));
foreach my $i(1..$t){
	push @threads, threads->create( sub { 
        print "creat thread : $i\n" if $debug;
		while(my $cmd=$q->dequeue()){
			if(system($cmd)!=0){
				print "command run erro : $cmd\n";
			}
			sleep 1;
		}
	} );
}

foreach my $rrnaCmd(@rRNA_commands){
	$q->enqueue($rrnaCmd) unless  $no_rRNA;	
    print "submit rrna command : $rrnaCmd\n" if $debug;
}

if ($only_rRNA){
    print "only do rRNA rate \n " if $debug;
    print Dumper($q) if $debug;
	$q->end();
	map { $_->join() } @threads; #block this queue until all threads in @threads done
	print "perl $Bin/hisat2_summary.pl -i $dOut/rRNA -o $dOut/rRNA/rRNA_rate.xls\n" if $debug;
	`perl $Bin/hisat2_summary.pl -i $dOut/rRNA -o $dOut/rRNA/rRNA_rate.xls`;
	exit(0);
}


open COMMAND,">$dOut/run_log/command.txt";
foreach my $sample(sort keys %dataSet){
	my $R1=join(",",@{$dataSet{$sample}{'R1'}});
	my $R2=join(",",@{$dataSet{$sample}{'R2'}});
	if (defined $dataSet{$sample}{"cutdata"}) {
		$clean= $dataSet{$sample}{"cutdata"};
	}
	my $command = "perl $Bin/MiSeqQualityV3.0.pl $sample $R1 $R2 $clean $dOut 1> $dOut/run_log/$sample.o 2> $dOut/run_log/$sample.e";
	print COMMAND $command,"\n";
	$q->enqueue($command);	

}
close COMMAND;

$q->end();

map { $_->join() } @threads; #block this queue until all threads in @threads done
`perl $Bin/hisat2_summary.pl -i $dOut/rRNA -o $dOut/rRNA/rRNA_rate.xls`;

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
	#��ȡ�ַ������еķ��򻥲����У����ַ�����ʽ���ء�ATTCCC->GGGAAT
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
		-raw <file>	input file,config file,forced
		-clean <string>	clean bases ,forced
		-o <file>	output file,optional
		-t <int>	max threads number, default 8
		-h		help

USAGE
	print $usage;
	exit;
}
