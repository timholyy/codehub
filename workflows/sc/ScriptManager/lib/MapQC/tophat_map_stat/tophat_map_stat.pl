#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

my ($gtf,$out,$sam,$sample);
GetOptions(
        "help|?" =>\&USAGE,
	"gtf:s"=>\$gtf,
	"sam:s"=>\$sam,
	"sample:s"=>\$sample,
        "o:s"=>\$out,
);
&USAGE unless ( $sam && $gtf && $out);
($sample) =$sam=~/([^\/]+)\/[^\/]+$/ unless($sample);

#if stat map region, then read gtf
my %gtf;
open GTF,$gtf or die $!;
while(<GTF>){
	s/[\r\n]+//g;
	next if /#/;
	my @c=split /\t/;
	$c[0] =~ s/^chr//gi;
	$gtf{$c[0]}.=$_."\n";
}
close GTF;

if ($sam=~/\.bam$/) {
        open SAM,"samtools view ".$sam."|" or die $!;
}elsif ($sam=~/\.sam$/) {
        open SAM,$sam or die $!;
}else{
        print "file is not sam/bam format!!!\n";
}

my %multi_mapped;
my %sam;
my $pass_chr;
my %stat;
while (<SAM>) {
	s/[\r\n]+//g;
	next if /^@/;
	my ($read,$flag,$chr,$start,$cigar) = (split /\t/)[0,1,2,3,5];
	next if($chr eq '*');
	next if $cigar eq "*";
	$chr =~ s/^chr//gi;
		
	if($pass_chr && $chr ne $pass_chr){
		&map_region_stat(\%sam,$gtf{$pass_chr}) if $gtf{$pass_chr};
		%sam=();
	}

	$pass_chr=$chr;
	#$cigar =~ s/\d+I//g;
	#my @CIGAR = split(/[MND]/, $cigar);
	#my $end=$start-1;
	#map {$end+=$_}@CIGAR;
	#$stat{"map_event"}++;
	#$sam{$chr}{$start} .=$read."\t".$stat{"map_event"}."\n";
	#$sam{$chr}{$end} .=$read."\t".$stat{"map_event"}."\n";
	my $count=0;
	my ($count)=$_=~/\bNH:i:(\d+)\b/;
	if ($_=~/\bNH:i:(\d+)\b/) {
		$count=$1;
	}else{
		$count=1;
	}
	if($count==1){
		$stat{"uniq_mapped"}++;
		$cigar =~ s/\d+I//g;
		my @CIGAR = $cigar =~ /(\d+)[MND]/g;
        	my $end=$start-1;
        	map {$end+=$_}@CIGAR;
        	$stat{"map_event"}++;
        	$sam{$chr}{$start} .=$read."\t".$stat{"map_event"}."\n";
        	$sam{$chr}{$end} .=$read."\t".$stat{"map_event"}."\n";
	}else{
		$flag=$flag >> 6;
		my $a="_read2";
		$a="_read1" if $flag & 1;
		$multi_mapped{$read.$a}++;
	}
	
}
my $last_chr=(keys %sam)[0];
&map_region_stat(\%sam,$gtf{$last_chr})if ($gtf{$last_chr}); 
$stat{"multi_mapped"}=scalar keys %multi_mapped;

open OUT,">$out";
print OUT "Sample\tTotal_Mapped\tMultiple_Mapped\tUniquely_Mapped\tMap_Events\tMapped_to_Gene\tMapped_to_InterGene\tMapped_to_Exon\n";
my $total_mapped=$stat{"uniq_mapped"}+$stat{"multi_mapped"};
my $multi_perc=sprintf "%.2f",$stat{"multi_mapped"}/$total_mapped*100;
my $uniq_perc=sprintf "%.2f",$stat{"uniq_mapped"}/$total_mapped*100;

my $map_to_gene_perc=sprintf "%.2f",$stat{"map_to_gene"}/$stat{"map_event"}*100;
my $map_to_intergene=$stat{"map_event"}-$stat{"map_to_gene"};
my $map_to_intergene_perc=sprintf "%.2f",$map_to_intergene/$stat{"map_event"}*100;
my $map_to_exon_perc=sprintf "%.2f",$stat{"map_to_exon"}/$stat{"map_to_gene"}*100;
print OUT join("\t",$sample,$total_mapped,
	$stat{"multi_mapped"}." ($multi_perc%)",
	$stat{"uniq_mapped"}." ($uniq_perc%)",
	$stat{"map_event"},
	$stat{"map_to_gene"}." ($map_to_gene_perc%)",
	$map_to_intergene." ($map_to_intergene_perc%)",
	$stat{"map_to_exon"}." ($map_to_exon_perc%)"),"\n";
close OUT;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#########################
## USAGE
#########################
sub map_region_stat{
	my %Sam=%{$_[0]};
        my $gtf=$_[1];
	my %gene;
        my %exon;
	my @gtf=split "\n",$gtf;
	foreach my $line (@gtf){
		my ($chr,$type,$start,$end) = (split /\t/,$line)[0,2,3,4];
		$chr =~ s/^chr//gi;
		next unless($Sam{$chr});
		if($type eq "gene"){
			for my $i($start .. $end){
				if($Sam{$chr}{$i}){
                                        my @a=split "\n",$Sam{$chr}{$i};
                                        map{$gene{$_}=1} @a;
                                }
			}
		}
		if($type eq "exon"){
                        for my $i($start .. $end){
                                if(defined $Sam{$chr}{$i}){
                                        my @a=split "\n",$Sam{$chr}{$i};
                                        map{$exon{$_}=1} @a;
                                }
                        }
                }
	}
	$stat{"map_to_gene"}+=scalar(keys %gene);
	$stat{"map_to_exon"}+=scalar(keys %exon);
}


sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  -sam sampleA.bam -gtf reference.gtf -o sampleA.map_stat [ -name sampleA ]
Description:stat number, mapping region of mapped reads
Options:
	-gtf <file>	reference.gtf 
	-sam <file>	sam file, forced
	-sample <string>	sample name of sam file, optional
        -o <file>       output file, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}
