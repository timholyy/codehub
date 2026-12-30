#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

my ($target,$mir,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "target:s"=>\$target,
        "mir:s"=>\$mir,
);
&USAGE unless ($target && $mir);
$out_dir ||=".";
mkdir $out_dir unless(-d $out_dir);

`$PATH_IN_ENV->{'miranda'} $mir $target > $out_dir/miranda.out`;
`awk 'BEGIN{print "miRNA\tTarget"} {if(/>>/){gsub(/>>/,"",\$1);print \$1"\t"\$2}}' $out_dir/miranda.out > $out_dir/mirna_target.xls`;

#########################################
## sub USAGE
#########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:Find interaction between miRNA and other RNA
Usage:perl $0 -mir /home/transcriptome/Database/miRBase21/bta_mature.fa -target lncRNA.fasta [-o outdir]
Options:
        -mir <file>	mature miRNA fasta, forecd
        -o <dir>	outdir, optional, default "./"
        -target <num>	other RNA fasta file, forced
        -h|help help
USAGE
        print$usage;
        exit;
}
