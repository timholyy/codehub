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


my $BEGIN_TIME=time();
my $version="1.0.0";

if ($ENV{LOGNAME} =~/^T/) {
		  delete $ENV{"R_LIBS"};
	      $ENV{'C_INCLUDE_PATH'}='/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T05/local/include/:';
          $ENV{'LIBRARY_PATH'}='/YZGROUP4/PKG/gcc/5.4.0/lib64:/YZGROUP4/PKG/gcc/5.4.0/lib64:/YZGROUP4/PKG/gcc/5.4.0/lib:/YZGROUP4/PKG/gcc/deps/gmp/6.0.0/lib:/YZGROUP4/PKG/gcc/deps/mpc/1.0.3/lib:/YZGROUP4/PKG/gcc/deps/mpfr/4.0.1/lib:/YZGROUP3/ibm/lsf-yz/10.1/linux3.10-glibc2.17-x86_64/lib:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T05/local/lib/';
          $ENV{'LD_LIBRARY_PATH'}='/YZGROUP4/PKG/gcc/5.4.0/lib64:/YZGROUP4/PKG/gcc/5.4.0/lib:/YZGROUP4/PKG/gcc/deps/gmp/6.0.0/lib:/YZGROUP4/PKG/gcc/deps/mpc/1.0.3/lib:/YZGROUP4/PKG/gcc/deps/mpfr/4.0.1/lib:/YZGROUP3/ibm/lsf-yz/10.1/linux3.10-glibc2.17-x86_64/lib:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T05/local/lib/';
          $ENV{'PYTHONPATH'}=':/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib';
          $ENV{'PATH'}='/YZGROUP4/PKG/gcc/5.4.0/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T05/local/bin/:/YZGROUP3/ibm/lsf-yz/10.1/linux3.10-glibc2.17-x86_64/etc:/YZGROUP3/ibm/lsf-yz/10.1/linux3.10-glibc2.17-x86_64/bin:/usr/local/bin:/bin:/usr/bin:/usr/local/sbin:/usr/sbin:/opt/ibutils/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/bin:/YZGROUP3/home-new/T05/.local/bin:/YZGROUP3/home-new/T05/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/bin';
          $ENV{'PERL5LIB'}=':/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/bin:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib';
          $ENV{'_'}='/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T05/local/bin/perl';
          $ENV{'PKG_CONFIG_PATH'}='/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T05/local/lib/pkgconfig/:';
          $ENV{'MANPATH'}='/YZGROUP4/PKG/gcc/5.4.0/share/man/YZGROUP3/ibm/lsf-yz/10.1/man:';
}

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

$out_dir||="./";
mkdir $out_dir unless -d $out_dir;

my $origin_dir="$out_dir/results_origin";
my $conf_dir=$out_dir."/conf";
mkdir $conf_dir unless -d $conf_dir;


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

print $treefile,"\n";

my %hash=&ParseDirTree::TreeToHash($treefile);

my @paths=&ParseDirTree::joinPath(\%hash,$out_dir);

&ParseDirTree::makedir(@paths);




my @subprocess;

my $load="";
if ($tag eq "refmRNA") {
	$load="use refmRNA::input;\npush \@subprocess,\@refmRNA::input::process;\n";
	$load.="use refmRNA::origin;\npush \@subprocess,\@refmRNA::origin::process;\n";
	$load.="use refmRNA::report;\npush \@subprocess,\@refmRNA::report::process;\n";
	$load.="use refmRNA::online;\npush \@subprocess,\@refmRNA::online::process;\n";
	$load.="use refmRNA::checkFile;\n";
}

eval($load);


my $ref_ini=$indir."/config/refCfg.ini";
my $project_ini=$indir."/config/config.ini";


my $cfg=read_ini($project_ini);
$cfg->{"project"}=$indir;
my $ref=read_ini($ref_ini);
$ref=$ref->{""};

my %opt=(
	"orginDir"=>$origin_dir,
	"confDir"=>$conf_dir,
	"inputDir"=>"$out_dir/input",
	"reportDir"=>"$out_dir/report",
	"ref"=>$ref,
	"cfg"=>$cfg,
	"onlinescriptDir"=>"$Bin/transcriptome/analysis",
);

#print Dumper($cfg);

foreach my $sub (@subprocess) {
	foreach my $section (keys %{$sub}) {
		&{$sub->{$section}}(%opt);
	}
}


my %resultFile=&ParseDirTree::TreeToHash($resultTreeFile);

my @resultFilePath=&ParseDirTree::joinPath(\%resultFile,$out_dir);

&refmRNA::checkFile::checkFile(\@resultFilePath,$cfg,$out_dir);

#`tar -zcf $out_dir/results_origin/6_enrichment/6.2_keggEnrichment/KEGG_Pathway_map.tar.gz report/result/mRNA/3_Enrichment/*/KEGG_Pathway_map/ `;
`mv $out_dir/input/sampleinfo.txt $out_dir/input/sampleinfo_1.txt && awk 'BEGIN{FS=OFS="\t"}NR==FNR{a[\$1]=\$2;next}{if(\$1 in a){print \$0"\t"a[\$1]}else{print \$0"\tLib.Name"}}'  $indir/Tables/library_info.txt $out_dir/input/sampleinfo_1.txt > $out_dir/input/sampleinfo.txt `;
#if (defined $projectID) {
#	`cd $out_dir && tar -zcf $projectID.tar.gz input report results_origin `;
#}else{
        print "indir is $indir ;pleace cd $out_dir ,modify project info  input/rameter.txt, and run  tar -zcf projectID.tar.gz input report results_origin \n";
#}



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

