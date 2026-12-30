package cleanAnalysisData;

use strict;
use warnings;
use ScriptManager;
use Exporter;
use Carp qw(confess);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads ('exit' => 'threads_only');
use threads::shared;
use Thread::Queue;

use lib dirname(__FILE__);
use checkConfig;
use modules;
use Command_or_log;
use runProcess;

our @ISA = qw(Exporter); 
our @EXPORT = qw(cleanAnalysisData);
our @EXPORT_OK = qw(cleanAnalysisData);

my $outDir = "";
my $cfgDir = "";
my %cfg;
my %ref;
my @samples;
my @mRNAContrast;
my @lncRNAContrast;

my %analysisModules = %{ createAnalysisModules(
	outDir => $outDir,
	cfgDir => $cfgDir,
	cfg => \%cfg,
	ref => \%ref,
	samples => \@samples,
	mRNAContrast => \@mRNAContrast,
	lncRNAContrast => \@lncRNAContrast
) };

sub cleanAnalysisData{
	my %opt = @_;

	my $BEGIN_TIME=time();
	$outDir = $opt{'outDir'};
	$cfgDir = $opt{'cfgDir'};

	mkdir $outDir unless -d $outDir;
	mkdir "$outDir/LOG" unless -d "$outDir/LOG";

	open LOG, ">>$outDir/clean.log";
	print LOG "---------------------------------------------------------------\n";
	print LOG "$0 program start.\n";
	print LOG "---------------------------------------------------------------\n";

	#check config
	my %global = checkConfig(
		%opt, 
		analysisModules=> \%analysisModules, 
		skipCheckFiles => 1,
		skipCheckAm => 1,
		skipCheckRef => 1,
		skipCheckParam => 1
	);
	%cfg = %{$global{"cfg"}};
	%ref = %{$global{"ref"}} if $global{"ref"};
	@samples = @{$global{"samples"}} if $global{"samples"};
	@mRNAContrast = @{$global{"mRNAContrast"}} if $global{"mRNAContrast"};
	@lncRNAContrast = @{$global{"lncRNAContrast"}} if $global{"lncRNAContrast"};

	# after all value in config are gotten, create analysis modules again.
	%analysisModules = %{ createAnalysisModules(
		outDir => $outDir,
		cfgDir => $cfgDir,
		cfg => \%cfg,
		ref => \%ref,
		samples => \@samples,
		mRNAContrast => \@mRNAContrast,
		lncRNAContrast => \@lncRNAContrast
	) };

	foreach my $am (keys %analysisModules){
		next if !$cfg{"Global"}{"lncRNA"} && $analysisModules{$am}{"lncRNASpecial"};
		my %cleanList = %{ callModuleMethod(
			$analysisModules{$am}{"category"}, 
			$analysisModules{$am}{"module"} || $am, 
			"cleanList",
			$analysisModules{$am}{"opts"}(), 
			$analysisModules{$am}{"argv"} ? $analysisModules{$am}{"argv"}() : []
		) };

		if(keys %cleanList){
			print LOG "### $am ###\n";

			# rm files
			if($cleanList{"rm"}{"file"}){
				print LOG "rm files: \n";
				my @missing;
				foreach my $file (@{$cleanList{"rm"}{"file"}}){
					if(-f $file){
						`rm $file`;
						print LOG "\trm $file\n";
					}else{
						push @missing, $file;
					}
				}

				if(@missing){
					print LOG "missing files: \n";
					map { print LOG "\t$_\n" } @missing;
				}
			}

			# rm directories
			if($cleanList{"rm"}{"dir"}){
				print LOG "rm directories: \n";
				my @missing;
				foreach my $dir (@{$cleanList{"rm"}{"dir"}}){
					if(-d $dir){
						`rm -rf $dir`;
						print LOG "\trm -rf $dir\n";
					}else{
						push @missing, $dir;
					}
				}

				if(@missing){
					print LOG "missing directories: \n";
					map { print LOG "\t$_\n" } @missing;
				}
			}

			# gzip files
			if($cleanList{"zip"}{"file"}){
				print LOG "gzip files: \n";
				my @missing;
				foreach my $file (@{$cleanList{"zip"}{"file"}}){
					if(-f $file){
						`gzip $file`;
						print LOG "\tgzip $file\n";
					}else{
						push @missing, $file;
					}
				}

				if(@missing){
					print LOG "missing files: \n";
					map { print LOG "\t$_\n" } @missing;
				}
			}

			# tar zcf directory
			if($cleanList{"zip"}{"dir"}){
				print LOG "tar zxf directories: \n";
				my @missing;
				foreach my $dir (@{$cleanList{"zip"}{"dir"}}){
					if(-d $dir){
						`tar zcf $dir.tar.gz $dir && rm -rf $dir`;
						print LOG "\ttar zcf $dir.tar.gz $dir && rm -rf $dir\n";
					}else{
						push @missing, $dir;
					}
				}

				if(@missing){
					print LOG "missing directories: \n";
					map { print LOG "\t$_\n" } @missing;
				}
			}
			
			print LOG "\n";
		}
	}

	my $cmd = "tar zcf $outDir/LOG.tar.gz $outDir/LOG && rm -rf $outDir/LOG";
	print LOG "\n\n$cmd\n";
	`$cmd`;

	print STDOUT "\nDone. Total time : ", time()-$BEGIN_TIME, "s\n";
	print LOG "---------------------------------------------------------------";
	print LOG "Done. Total time : ".(time()-$BEGIN_TIME)."s";
	print LOG "---------------------------------------------------------------\n\n";
	close LOG;
}

1;