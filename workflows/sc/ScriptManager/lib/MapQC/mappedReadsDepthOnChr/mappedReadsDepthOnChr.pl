#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use POSIX;
use FindBin qw($Bin);
my $BEGIN_TIME=time();

my ($out_dir,$win_len,$spec_chr,$sam,$sample);
GetOptions(
        "help|?" =>\&USAGE,
        "l:i"=>\$win_len,
	"spec_chr:s"=>\$spec_chr,
        "sam:s"=>\$sam,
        "sample:s"=>\$sample,
        "o:s"=>\$out_dir,
);
&USAGE unless ( $sam );
($sample) =$sam=~/([^\/]+)\/[^\/]+$/ unless $sample;
$win_len||=1000;
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);

my $samtools = $PATH_IN_ENV->{"samtools"};
my $Rscript = $PATH_IN_ENV->{"Rscript"};

#get length rank first 20 chromosome
my %chr_to_plot;
if($spec_chr){
	if (-f $spec_chr) {
		open FAI,"$spec_chr";
		while (<FAI>) {
			my ($chr)=$_=~/(^\S+)/;
			$chr_to_plot{$chr}=1
		}
	}else{
		map { $chr_to_plot{$_}=1}(split /,/,$spec_chr);
	}
}else{
	my $rank20_chr=`$samtools view $sam -H | awk '{if(/^\@SQ/){split(\$2,a,"SN:");split(\$3,b,"LN:");print a[2]"\t"b[2]}}'| sort -nk 2 -r | head -20 | cut -f 1`;
	chomp $rank20_chr;
	map { $chr_to_plot{$_}=1}(split /\n/,$rank20_chr);
}

if ($sam=~/\.bam$/) {
	open DEPTH,"$samtools depth -Q 30 -a $sam|" or die $!;
}elsif ($sam=~/\.sam$/) {
        `$samtools view $sam -b > $sample.tmp.bam`;
        open DEPTH,"$samtools depth -Q 30 -a $sample.tmp.bam |" or die $!;
}else{
        print "file is not sam/bam format!!!\n";
}

my $i=0;
my $pass_chr="";
my @depth;
my %depth;
while(<DEPTH>){
	chomp;
        my @c=split /\t/;
        next unless $chr_to_plot{$c[0]};
        $i=0 if $c[0] ne $pass_chr;
        if($c[1]>=($i+1)*$win_len){
		$depth{$c[0]}{$i*$win_len}=&cal_median(@depth);
                $i++;
                @depth=();
        }
        push @depth,$c[2];
        $pass_chr=$c[0];
}
$depth{$pass_chr}{$i*$win_len}=&cal_median(@depth);

open DIS,">$out_dir/$sample.mapped_reads_depth";
print DIS "Chr\tScale\tMedian_depth\n";
foreach my $chr (sort keys %depth){
        my %depth_per_chr=%{$depth{$chr}};
        map { print DIS join ("\t",$chr,$_,$depth_per_chr{$_}),"\n" } sort {$a <=> $b} keys %depth_per_chr;
}
close DIS;

`Rscript $Bin/mappedReadsDepthOnChr.r $out_dir/$sample.mapped_reads_depth $out_dir/$sample.mapped_reads_depth.png`;
`Rscript $Bin/mappedReadsDepthOnChr.r $out_dir/$sample.mapped_reads_depth $out_dir/$sample.mapped_reads_depth.pdf`;
#`convert $out_dir/$sample.mapped_reads_depth.pdf -append -flatten $out_dir/$sample.mapped_reads_depth.png`;
sub cal_median{
	my @arr=@_;

	my $median;
	@arr=sort {$a <=> $b }@arr;
	my $count=@arr;
	if(($count%2)==1){
	        $median=$arr[int(($count-1)/2)];
	}elsif(($count%2)==0){
	        $median=($arr[int(($count-1)/2)]+$arr[int(($count)/2)])/2 || 0;
	}
	return $median;
}

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  -sam sampleA.bam [-o outdir -sample sampleA -l 1000 -spec_chr 1,2,3,..,X,Y ]
Description:stat mapped reads distribution
Options:
        -sam <file>     sam file, forced
        -sample <string>  sample name of sam file, optional
	-l <int>	window size,optional,default 1000
        -o <dir>        output dir, optional, default ./
	-spec_chr <string>	specify chromosome name to plot, seperated by comma,optional,default the 20 longest chromosome
        -h|help help

USAGE
        print$usage;
        exit;
}
