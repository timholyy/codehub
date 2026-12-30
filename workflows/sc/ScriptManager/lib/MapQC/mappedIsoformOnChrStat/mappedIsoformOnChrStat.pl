#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

my ($gtf,$out);
GetOptions(
        "help|?" =>\&USAGE,
	"gtf:s"=>\$gtf,
        "o:s"=>\$out,
);
&USAGE unless ( @ARGV && $gtf && $out);

#if stat map region, then read gtf
my %gtf;
open GTF,$gtf or die $!;
while(<GTF>){
	s/[\r\n]+//g;
	next if /#/;
	my @c=split /\t/;
	if($c[2] eq "gene"){
		$c[0] =~ s/^chr//gi;
		$gtf{"gene"}{$c[0]}++;
	}
	if($c[2] eq "transcript"){
                $c[0] =~ s/^chr//gi;
                $gtf{"trans"}{$c[0]}++;
        }
}
close GTF;

my %sam;
if ($ARGV[0]=~/\.bam$/) {
        open SAM,"$PATH_IN_ENV->{'samtools'} view ".$ARGV[0]."|" or die $!;
}elsif ($ARGV[0]=~/\.sam$/) {
        open SAM,$ARGV[0] or die $!;
}else{
        print "file is not sam/bam format!!!\n";
}

while (<SAM>) {
	s/[\r\n]+//g;
	next if /^@/;
	my $chr = (split /\t/)[2];
	next if($chr eq '*');
	$chr =~ s/^chr//gi;
	$sam{$chr}++;
}
	

open OUT,">$out";
print OUT join("\t","Chromosome","Isoform","Reference Gene","Reference Transcript")."\n";
foreach my $chr (sort {$a cmp $b} keys %sam){
	print OUT join("\t",$chr,  $sam{$chr} || 0, $gtf{"gene"}{$chr} || 0, $gtf{"trans"}{$chr} || 0),"\n";
}
close OUT;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#########################
## USAGE
#########################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  sample.bam -gtf reference.gtf -o chr_map
Description:stat isoforms number mapped to different chr
Options:
	-gtf <file>	reference.gtf 
        -o <file>       output file, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}
