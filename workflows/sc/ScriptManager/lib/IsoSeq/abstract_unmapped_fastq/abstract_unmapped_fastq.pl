#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

my ($cfg,$out_dir,$paired);
GetOptions(
        "help|?" =>\&USAGE,
        "o:s"=>\$out_dir,
	"cfg:s"=>\$cfg,
	"paired"=>\$paired,
);
&USAGE unless ($cfg);
$out_dir ||=".";
mkdir $out_dir unless -d $out_dir;

my %bam;
my %fq;
my @samples;
my @unexist;
open CFG,$cfg or die $!;
while(<CFG>){
	chomp;
	my @c=split /\t/;
	$bam{$c[0]}=$c[1];
	$fq{$c[0]}{"R1"}=$c[2];
	$fq{$c[0]}{"R2"}=$c[3];
        push @samples,$c[0];
	map { push @unexist,$_ unless -f $_ } ($c[1],$c[2],$c[3]);
}
die "ERROR:".join(" ",@unexist)." doesn't exist\n" if @unexist;

my $pair_num=0;
my $unpair_R1=0;
my $unpair_R2=0;
open STAT,">$out_dir/abstract_stat.txt";
foreach my $sample (@samples){
	my %index;
	foreach my $R ("R1","R2"){
		if($fq{$sample}{$R}=~/\.gz$/){
			open FQ,"gunzip -c ".$fq{$sample}{$R}."|" or die $!;
		}else{
			open FQ,$fq{$sample}{$R} or die $!;
		}

		while(<FQ>){
			chomp;
			next unless /^\@/;
			s/^\@//;
			my ($id,$index)=split /\s+/;
			$index{$id}{$R}=$index;
		}
		close FQ;
	}

	if ($bam{$sample}=~/\.bam$/) {
        	open SAM,"samtools view ".$bam{$sample}."|" or die $!;
	}elsif ($bam{$sample}=~/\.sam$/) {
	        open SAM,$bam{$sample} or die $!;
	}else{
	        print "file is not sam/bam format!!!\n";
	}

	open R1,">$out_dir/$sample\_R1.fastq";
	open R2,">$out_dir/$sample\_R2.fastq";
	my %fastq;
	while(<SAM>){
		next if /^@/;
		chomp;
		my ($id,$flag,$seq,$qual)=(split /\t/)[0,1,9,10];
		warn "WARN:quality of read $id is *!\n" if $qual eq "*";
		next unless $flag & 4;
		if($paired){
			if($flag & 64){
				if($fastq{$id}{"R2"}){
					print R1 "\@$id $index{$id}{'R1'}\n$seq\n+\n$qual\n";
					print R2 $fastq{$id}{"R2"};
					delete $fastq{$id};
					$pair_num++;
				}else{
					$fastq{$id}{"R1"}="\@$id $index{$id}{'R1'}\n$seq\n+\n$qual\n";
				}
			}else{
				if($fastq{$id}{"R1"}){
                                        print R2 "\@$id $index{$id}{'R2'}\n$seq\n+\n$qual\n";
                                        print R1 $fastq{$id}{"R1"};
                                        delete $fastq{$id};
					$pair_num++;
                                }else{
					$fastq{$id}{"R2"}="\@$id $index{$id}{'R2'}\n$seq\n+\n$qual\n";
				}
			}
		}else{
			if($flag & 64){
				print R1 "\@$id $index{$id}{'R1'}\n$seq\n+\n$qual\n";
			}else{
				print R2 "\@$id $index{$id}{'R2'}\n$seq\n+\n$qual\n";
			}
		}
	}
	
	if($paired){
        	map { if($fastq{$_}{"R1"}){ $unpair_R1++ }else{ $unpair_R2++ } } keys %fastq;
		print STAT "stat for $sample:\n";
        	print STAT "paired reads\t$pair_num\n";
        	print STAT "unpaired R1 reads\t$unpair_R1\n";
        	print STAT "unpaired R2 reads\t$unpair_R2\n";
	}
}
close STAT;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -cfg config [ -o out_dir -paired]
Description:abstract fastq from sam/bam file and split to R1.fastq and R2.fastq
Options:
	-cfg <file>	4 columns, each for sample, bam file, Clean_R1_fastq, Clean_R2_fastq
        -paired		if use this option, the out reads will be paired, optional
        -o <file>       output file, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}

