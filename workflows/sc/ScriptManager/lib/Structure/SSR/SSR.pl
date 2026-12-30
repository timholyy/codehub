#!perl -w
use strict;
use warnings;
use Getopt::Long;
use File::Basename;
use FindBin qw($Bin $Script);
use Cwd;
my $BEGIN_TIME=time();

my ($fa,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "fa:s"=>\$fa,
);
&USAGE unless ($fa && $out_dir);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

my ($name, $path, $suffix)=fileparse($fa);
`awk '{print \$1 }' $fa > $out_dir/$name`;
my $curdir= getcwd;
chdir $out_dir;
`perl $Bin/misa.pl $name`;
`perl $Bin/p3_in.pl $name.misa`;
`$Bin/primer3-2.3.7/src/primer3_core -default_version=1 $name.p3in > $name.p3out`;
`perl $Bin/p3_out.pl $name.p3out $name`;
chdir $curdir;

##########################################
### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:use misa and primer3 to do SSR analysis
Usage:perl $0 -fa Unigene.fa [-o outdir]
Options:
        -fa <file>      a fasta file, forecd
        -o <dir>        outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}

