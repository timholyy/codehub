#!/usr/bin/perl -w
use strict;
use warnings;
use File::Basename qw(basename);
use FindBin qw($Bin $Script);
use POSIX;
use Getopt::Long;
use ScriptManager;
my $BEGIN_TIME=time();

my ($prefix,$bed,$peak,$length,$fa);
GetOptions(
        "help|h" =>\&USAGE,
        "prefix=s"=>\$prefix,
	"bed:s"=>\$bed,
	"peak:s"=>\$peak,
	"len:s"=>\$length,
	"fa:s"=>\$fa,
);
&USAGE unless ($prefix && $fa && ($peak or ($bed and $length)));

if($peak){
	open PEAK,$peak or die $!;
        my %bed;
        while(<PEAK>){
        	chomp;
                next if(/#/ && !/# peak size/);
		if(/# peak size = (\d+)/){
			$length ||=floor($1/10)*10;
			next;
		}
                my ($chr,$start,$end)=(split /\t/)[1,2,3];
                my $mid_pos=int(($start+$end)/2);
                $start=$mid_pos-$length/2;
                $end=$mid_pos+$length/2;
                $bed{"$chr\t$start\t$end"}=1;
        }
	close PEAK;

	#adopt redundant
	open BED,">$prefix.bed";
        map {print BED $_,"\n"} keys %bed;
        close BED;
}

if($bed){
        open IN,$bed or die $!;
        my %bed;
        while(<IN>){
                chomp;
                next if /^#/;
                my ($chr,$start,$end)=(split /\t/)[0,1,2];
                my $mid_pos=int(($start+$end)/2);
                $start=$mid_pos-$length/2;
                $end=$mid_pos+$length/2;
                $bed{"$chr\t$start\t$end"}=1;
        }
        close IN;
	
	#adopt redundant
        open BED,">$prefix.bed";
        map {print BED $_,"\n"} keys %bed;
        close BED;	
}

#`$PATH_IN_ENV->{'fastaFromBed'} -fi $fa -bed $prefix.bed -fo $prefix\_$length.fa`;
`fastaFromBed -fi $fa -bed $prefix.bed -fo $prefix\_$length.fa`;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
##########################################
#### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -prefix outdir/sampleA -fa reference.fa [-peak peaks.txt | -bed peaks.bed  -len 300 ]
Options:
        -prefix <str>		prefix of output file
        -bed <file>		peaks.bed,required -len option
        -peak <file>		peaks.txt,output of HOMER, if not use -len, length will be auto caculated by peak length
        -len <int>		specified length to abstract fasta
        -fa <file>		reference.fasta
        -h|help help
USAGE
        print$usage;
        exit;
}
