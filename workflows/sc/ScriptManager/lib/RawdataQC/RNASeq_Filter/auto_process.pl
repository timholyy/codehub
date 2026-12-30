#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Switch;
use JSON;
use YAML::XS;
use Encode;
use URI::Escape;

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
 
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a program,atuo link rawdata with its real sampleID',
		epilog      => 'Support samples with two or more sequence data, which will exist in result txt with multiple lines ',
);

$arguments -> add_arg('--json', '-j', required => 1, type => "Scalar", help => "text file contain sampleID LibraryID,split with \\t");
$arguments -> add_arg('--out', '-o', required => 1, type => "Scalar", help => "directory to store classify result , output will stored in out/raw_fastq.txt");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#for remote login  
$ENV{'PYTHONPATH'} = ':/Business/psn_company/t01/public/ScriptManager/bin:/Business/psn_company/t01/public/ScriptManager/lib:/Business/psn_company/t01/software/Download/cDNA_Cupcake/sequence:/Business/psn_company/t01/public/ScriptManager/bin:/Business/psn_company/t01/public/ScriptManager/lib';
$ENV{'JAVA_HOME'} = '/Business/psn_company/t01/local/jdk1.8.0_172';
$ENV{'LIBRARY_PATH'} = ':/Business/psn_company/t01/local/lib/:/Business/psn_company/t01/local/lib/';
$ENV{'JAVA_LIB'} = '/Business/psn_company/t01/local/jdk1.8.0_172/lib';
$ENV{'C_INCLUDE_PATH'} = ':/Business/psn_company/t01/local/inclue/:/Business/psn_company/t01/local/inclue/';
$ENV{'LSF_LIBDIR'} = '/Soft/app/lsf_10.1/10.1/linux3.10-glibc2.17-x86_64/lib';
$ENV{'_'} = '/Business/psn_company/t01/local/bin/perl';
$ENV{'PKG_CONFIG_PATH'} = ':/Business/psn_company/t01/local/lib/pkgconfig/:/Business/psn_company/t01/local/lib/pkgconfig/';
$ENV{'LSF_BINDIR'} = '/Soft/app/lsf_10.1/10.1/linux3.10-glibc2.17-x86_64/bin';
$ENV{'LSF_SERVERDIR'} = '/Soft/app/lsf_10.1/10.1/linux3.10-glibc2.17-x86_64/etc';
$ENV{'JAVA_BIN'} = '/Business/psn_company/t01/local/jdk1.8.0_172/bin';
$ENV{'SHELL'} = '/bin/bash';
$ENV{'FONTCONFIG_FILE'} = '/Business/psn_company/t01/local/fonts.conf';
$ENV{'PERL_MB_OPT'} = '--install_base /Business/psn_company/t01/perl5';
$ENV{'PERL5LIB'} = ':/Business/psn_company/t01/public/ScriptManager/bin:/Business/psn_company/t01/public/ScriptManager/lib:/Business/psn_company/t01/software/Download/mirdeep/mirdeep2/lib/perl5:/Business/psn_company/t01/perl5/lib/perl5/x86_64-linux-thread-multi/:/Business/psn_company/t01/perl5/lib/perl5:/Business/psn_company/t01/public/ScriptManager/bin:/Business/psn_company/t01/public/ScriptManager/lib:/Business/psn_company/t01/software/Download/mirdeep/mirdeep2/lib/perl5';
$ENV{'LANG'} = 'en_US.UTF-8';
$ENV{'LSF_ENVDIR'} = '/Soft/app/lsf_10.1/conf';
$ENV{'PATH'} = '/Business/psn_company/t01/local/bin:/Business/psn_company/t01/local/jdk1.8.0_172/bin:/Business/psn_company/t01/local/gcc/bin/:/Soft/app/lsf_10.1/10.1/linux3.10-glibc2.17-x86_64/bin:/Business/psn_company/t01/local/bin:/Business/psn_company/t01/local/jdk1.8.0_172/bin:/Soft/app/lsf_10.1/10.1/linux3.10-glibc2.17-x86_64/etc:/Soft/app/lsf_10.1/10.1/linux3.10-glibc2.17-x86_64/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin:/Business/psn_company/t01/public/ScriptManager/bin:/Business/psn_company/t01/software/Download/mirdeep/mirdeep2/bin:/Business/psn_company/t01/public/ScriptManager/bin:/Business/psn_company/psnadmin/Software/bedtools2-2.19.1/bin/:/Business/psn_company/t01/.local/bin:/Business/psn_company/t01/bin:/Business/psn_company/t01/software/Download/mirdeep/mirdeep2/bin';
$ENV{'CLASSPATH'} = '.:/Business/psn_company/t01/local/jdk1.8.0_172/lib/tools.jar:/Business/psn_company/t01/local/jdk1.8.0_172/lib/dt.jar';
########################################################################################


my $infile=$opt->json;
my $outdir=$opt->out;

open IN,$infile or die $!;
my $context;
read(IN,$context,-s $infile);
utf8::encode( $context);
my $res = Encode::decode ("utf8", $context);
my $json_code=decode_json($res);

#print encode_utf8($json_code->{"sample"}->{'N7'}->{'libraryType'});


my $contractID=$json_code->{"project"}->{"contractID"};
my $projectID=$json_code->{"project"}->{"projectID"};

my %exceptData;
open CONF,">$outdir/library.txt";
foreach my $sample (keys %{$json_code->{"sample"}}) {
	print $sample,"\n";
	print CONF join("\t",map{$json_code->{"sample"}->{$sample}->{$_}}("sampleID","libraryID","exceptData")),"\n";
	$exceptData{$json_code->{"sample"}->{$sample}->{"exceptData"}}++;
}
close CONF;

`perl $Bin/ClassifyRawdataToSampleID.pl -r /Business/psn_company/Work/Transcriptome/Datum/DATA/Transcriptome/$contractID/$projectID -m $outdir/library.txt -o $outdir/ `;

#`perl $Bin/RNASeq_Filter.pl -raw $outdir/raw_fastq.txt -clean 100 -o $outdir/Filter`;

#`ls $outdir/Filter/Raw_cutData/*gz |xargs  perl $Bin/run_fastqc.pl -o $outdir/Filter/FastQC `;

`python3 $Bin/autoReport.py -j $infile -o $outdir/ `;

`perl /Business/psn_company/t01/public/ScriptManager/lib/report/report_common_handle/report_common_handle.pl -i $outdir/ -o $outdir//report -v $outdir/report_tmp/variable_cfg.ini -r /Business/psn_company/t01/public/RnaSeqFilter_auto/mRNASeq/`



