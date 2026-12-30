#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;
use Tools::gydocker_run::gydocker_run;

my $BEGIN_TIME=time();
my $version="1.0.0";

my ($outdir, $in, $image, $p, $memory);
GetOptions(
	"help|?" =>\&USAGE,
	"i:s" =>\$in,
	"image:s" =>\$image,
	"p:s" =>\$p,
	"m:s" =>\$memory,
	"o:s"=>\$outdir,
);
&USAGE unless ($in && $image);

gydocker_run(
	in =>$in,
	outdir => $outdir,
	cpu => $p,
	memory => $memory,
     image => $image
);

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -i cmd.sh -image gydocker_image [ -p 1 -m 8G -o outdir ]
Options:
	-o <dir>	output directory, optional
	-i <file>	cmd.sh
	-image <file>	gydocker_image
	-p <int>	cpu number, optional, default 1
	-m <str>	memory, optional, default 8G
	-h|help         help
USAGE
        print $usage;
        exit;
}
