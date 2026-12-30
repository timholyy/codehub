#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename dirname);
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();

my ($lnc,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
	"lnc:s"=>\$lnc,
);
&USAGE unless ($lnc && @ARGV);
$out_dir ||= ".";
mkdir $out_dir unless(-d $out_dir);

my %samples;
my @samples;
open LIST,">$out_dir/sample_list";
foreach my $argv(@ARGV){
        my ($sample,$gtf_dir)=split /:/,$argv;
	push @samples,$sample;
        $samples{$sample}=$gtf_dir;
	print LIST "$sample\t$gtf_dir/gtf\n";
}
close LIST;

## get read count ###
`python $Bin/prepDE.py -i $out_dir/sample_list -g $out_dir/gene_count.csv -t $out_dir/transcript_count.csv`;
`sed 's/,/\t/g' $out_dir/transcript_count.csv > $out_dir/transcript_count`;

### get fpkm ###
my %fpkm;
foreach my $sample (@samples){
	open T_DATA,"$samples{$sample}/t_data.ctab" or die $!;
	while(<T_DATA>){
		chomp;
		next if /t_id/;
		my ($t_name,$fpkm)=(split /\t/)[5,11];
		$fpkm{$t_name}{$sample}=$fpkm;
	}
	close T_DATA;
}

open FPKM,">$out_dir/FPKM.xls";
print FPKM join("\t","transcript_id",@samples),"\n";
open LNC,$lnc or die $!;
while(<LNC>){
        chomp;
        my @c=split /\t/;
        next if $c[2] ne "transcript";
        my ($trans_id)=$c[8]=~/transcript_id \"(\S+)\"/;
	print FPKM join("\t",$trans_id,map {$fpkm{$trans_id}{$_} || 0 } @samples),"\n";
}
close LNC;
close FPKM;

##########################################
### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:stat read count of all transcripts and fpkm of lncRNA from stringtie result
Usage:perl $0 -lnc lncRNA.gtf [-o outdir] sampleA:expression/sampleA sampleB:expression/sampleB ...
Options:
	expression/sampleA	stringtie result dir,containing gtf and t_data.ctab
	-lnc <file>	lncRNA.gtf, forced
        -o <dir>        outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
