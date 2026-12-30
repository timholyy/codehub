#!/usr/bin/perl -w
use strict;
use warnings;

use File::Basename qw(basename dirname);
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);
use Data::Dumper;

use ScriptManager;
#use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;
use lib dirname(__FILE__);
use runProcess;
use cleanAnalysisData;
use Command_or_log;

my $command = shift @ARGV;
if(!$command || $command eq "-h"){

		my $usage=<<"USAGE";
Usage: perl $0 command [-options]
commands:
	init	initial a config directory for auto process
	run	run auto process
	clean	clean an item directory

USAGE
		print $usage;
		exit;

}elsif($command eq "init"){

	my ($outDir, $type);
	my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 init [-o outputdir]");
	$opt->add_opt("o:s"=>\$outDir, default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("type:s"=>\$type, default=>".", type_tip=>"str",help_text=>"mRNA or lncRNA");

	$opt->accept_opt();
	mkdir $outDir unless -d $outDir;
	mkdir "$outDir/config" unless -d "$outDir/config";
	if($type eq "mRNA"){
		`cp $Bin/examples/mRNA/config.ini $outDir/config/config.ini`;
	}else{
		`cp $Bin/examples/lncRNA/config.ini $outDir/config/config.ini`;
	}

	# copy report config to config directory
	`cp $Bin/examples/variable_cfg.ini $outDir/config`;

}elsif($command eq "clean"){

	my ($outDir, $cfgDir, $cmdOut);
	my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 clean -c configDir [-o outputdir]");
	$opt->add_opt("c:s"=>\$cfgDir, type_tip=>"dir", help_text=>"auto process config directory, containing config.ini, raw_fastq.txt, refCfg.ini etc.");
	$opt->add_opt("o:s"=>\$outDir, default=>".", type_tip=>"dir",help_text=>"output directory");

	$opt->accept_opt();
	cleanAnalysisData(cfgDir=>abs_path($cfgDir), outDir=> abs_path($outDir));

}elsif($command eq "run"){

	my ($outDir, $cfgDir, $cmdOut, $example);
	my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 run -c configDir  [-o outputdir -cmdOut commands.txt]");
	$opt->add_opt("c:s"=>\$cfgDir, type_tip=>"dir", help_text=>"auto process config directory, containing config.ini, raw_fastq.txt, refCfg.ini etc.");
	$opt->add_opt("o:s"=>\$outDir, default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("cmdOut:s"=>\$cmdOut, type_tip=>"file",help_text=>"specify a file to print commands, without any command executed");
	#$opt->add_opt("example:s"=>\$example, type_tip=>"str", help_text=>"mRNA or lncRNA, when using -cmdOut, use example mRNA/lncRNA config.ini offered by $0. If -example is used, -c should not be used.");

	$opt->accept_opt();
	runProcess(cfgDir=>abs_path($cfgDir), outDir=> abs_path($outDir), cmdOut=>$cmdOut);

}



