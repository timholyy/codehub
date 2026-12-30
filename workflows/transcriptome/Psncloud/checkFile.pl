#!/usr/bin/perl -w
use utf8;
use Encode;
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use IniHash;
use lib $Bin.'/src';

use ParseDirTree;
use refmRNA::checkFile;

my $BEGIN_TIME=time();
my $version="1.0.0";


#print Dumper(\%ENV);print `which python`;die;
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--input', '-i', required => 1, type => "Scalar", help => "input directory , should be successfuly completed project directory");
$arguments -> add_arg('--output', '-o', required => 0, type => "Scalar", help => "output directory  ");
$arguments -> add_arg('--tag', '-t', required => 1,choices => [ 'refmRNA', 'norefmRNA' ], type => "Scalar", help => "cloud pip name  , this script will read the default tree file");
$arguments -> add_arg('--projectID', '-j', required => 0, type => "Scalar", help => "cloud project ID   , used to creat upload file (out/project.tar.gz) ");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################
my $indir=$opt->input;
my $out_dir=$opt->output;
my $tag=$opt->tag;
my $projectID=$opt->projectID;



if ((!$indir || ! -d $indir) && !$tag) {
	die "--input and --tag must be provid, --input must be dirctory\n";
}

my $treefile;
my $resultTreeFile;

if (defined $tag) {
	$treefile="$Bin/src/$tag/upload.dir.tree.txt";
	$resultTreeFile="$Bin/src/$tag/upload.file.tree.txt";
	die "can not find default tree file for $tag \n" if !-f $treefile;
}







my $ref_ini=$indir."/config/refCfg.ini";
my $project_ini=$indir."/config/config.ini";


my $cfg=read_ini($project_ini);
$cfg->{"project"}=$indir;
my $ref=read_ini($ref_ini);
$ref=$ref->{""};


#print Dumper($cfg);



my %resultFile=&ParseDirTree::TreeToHash($resultTreeFile);


my @resultFilePath=&ParseDirTree::joinPath(\%resultFile,$out_dir);


&refmRNA::checkFile::checkFile(\@resultFilePath,$cfg,$out_dir);




sub read_ini{
	return ReadINI($_[0], {allowmultiple=>1,case=>"sensitive"});
}


#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

