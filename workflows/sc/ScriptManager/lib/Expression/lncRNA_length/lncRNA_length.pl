#!perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename dirname);
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();

my ($fa,$fpkm,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "fa:s"=>\$fa,
	"fpkm:s"=>\$fpkm,
);
&USAGE unless ($fa && $fpkm && $out_dir);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

local $/=">";
my %length;
open FA,$fa or die $!;
while (<FA>){
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	$id=~s/\sgene=.+//;
	my $length=length(join("",@seq));
	$length{$id}=$length;
}
close FA;
local $/="\n";

my %sample_length;
open FPKM,$fpkm or die $!;
my $head=<FPKM>;
chomp $head;
my (undef,@samples)=split(/\t/,$head);
while (<FPKM>) {
	chomp;
	my ($id,@exp)=split /\t/;
	foreach my $i (0..$#exp){
		$sample_length{$samples[$i]}{$id}=$length{$id} if $exp[$i]>0;
	}
}
close FPKM;

open OUT,">$out_dir/lncRNA_length_stat";
print OUT "sample\tlncRNA\tlength\n";
foreach my $sample (keys %sample_length) {
	foreach my $id (keys %{$sample_length{$sample}}) {
		print OUT "$sample\t$id\t$sample_length{$sample}{$id}\n";
	}
}
close OUT;

`Rscript $Bin/lncRNA_length.r $out_dir/lncRNA_length_stat $out_dir`;
##########################################
### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:Stat lncRNA length of each sample
Usage:perl $0 -fa lncRNA.fasta -fpkm FPKM.xls [-o outdir]
Options:
        -fa <file>      a fasta file of lncRNA, forecd
	-fpkm <file>	a file of fpkm of each sample, forced
        -o <dir>        outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}

