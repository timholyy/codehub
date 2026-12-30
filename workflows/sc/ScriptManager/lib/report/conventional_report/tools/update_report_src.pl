#!/usr/bin/perl -w
use strict;
use warnings;
use File::Basename qw(basename);
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);

my $BEGIN_TIME=time();

GetOptions(
        "help|h" =>\&USAGE,
);
&USAGE unless (@ARGV);

foreach my $zip (@ARGV){
	my $filename=basename($zip);
	$filename=~s/.zip//;
	#`cp $zip $report_bin_dir/report_src`;
	`rm -rf $Bin/../report_src/$filename`;
        `unzip $zip -d $Bin/../report_src/$filename`;
}

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 <Type.zip> 
Options:
        Type.zip	report_src zip file
        -h|help         help
USAGE
        print $usage;
        exit;
}
