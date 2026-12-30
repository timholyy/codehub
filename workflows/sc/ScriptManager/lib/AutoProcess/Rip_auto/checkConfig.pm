package checkConfig;

use strict;
use warnings;
use Exporter;
use IniHash;
use File::Basename qw(basename dirname);
use FindBin qw($Bin $Script);
use Carp qw(confess);
use Data::Dumper;

use lib dirname(__FILE__);
use Command_or_log;

our @ISA = qw(Exporter);
our @EXPORT = qw(checkConfig read_ini);
our @EXPORT_OK = qw(read_ini getGroupFromCfg getContrastFromCfg getRefFromCfg);
our $VERSION = 1.00;

# $refCfgDir is the shared refCfg directory
my $refCfgDir="$Bin/refCfg";

# %requiredRef 
my %requiredRef = (
	"DNA" => {"type"=>"file"}, 
	"GTF" => {"type"=>"file"}, 
	"Annotation" => {"type"=>"file"},
	"genomeSize" => {"type" => "int"}
);

## description: check config.ini and refCfg.ini
## opt:
##	cfgDir => config directory containing config.ini and refCfg.ini
##	analysisModules => %analysismodules created by createAnalysisModules method
##	skipCheckFiles => skip to check existence of all files in config.ini
##	skipCheckAm => skip to check if analysis modules need the value
##	skipCheckRef => skip to check refCfg.ini
##	skipCheckParam => skip checking ModuleParam in config.ini
sub checkConfig{
	my %opt = @_;

	INFO("Checking config file $opt{'cfgDir'}/config.ini.");

	my %result;
	my %cfg = %{ read_ini("$opt{'cfgDir'}/config.ini") };
	$result{"cfg"} = \%cfg;

	#get sample names from cfg
	@{ $result{"samples"} } = scalar2array($cfg{"Global"}{"samples"});

	# check raw fastq if rawDataFilter is selected
	if($cfg{"AnalysisModules"}{"rawDataFilter"}){
		FATAL("$opt{'cfgDir'}/raw_fastq.txt is not given while rawDataFilter is selected!") if ( !-f "$opt{'cfgDir'}/raw_fastq.txt");

		# get raw fastq and samples from config
		my %rawfastq = checkRawFastq(fastqFile => "$opt{'cfgDir'}/raw_fastq.txt", samples => $result{"samples"});
		#check if raw fastq files exist, skip this check if $opt{"skipCheckFiles"} is true
		validateFile(map { $rawfastq{$_}{"R1"}, $rawfastq{$_}{"R2"} } @{$result{"samples"}}) if !$opt{"skipCheckFiles"};
	}

	# get input
	($result{"input"}, $result{"cases"}) = checkInput(
		items=>$cfg{'Global'}{'input'}, 
		samples=>$result{"samples"}
	);

	if(!$opt{"skipCheckRef"}){
		#get reference file path from config
		$result{"ref"} = getRefFromCfg(
			refCfgFile => "$opt{'cfgDir'}/refCfg.ini",
		);
		# check if reference file and index of DNA exists
		checkRef(
			ref=>$result{"ref"},
			cfg => $result{"cfg"},
			requiredRef=>\%requiredRef
		) if !$opt{'skipCheckFiles'};
	}

	# the default priority of maprate check parameter is $no_maprate_check > $result{"cfg"}{"Global"}{"no_maprate_check"}
	# if none of $no_maprate_check and $result{"cfg"}{"Global"}{"no_maprate_check"} are set, then check maprate
	#$check_list{"maprate"} = $opt{'no_maprate_check'} || $result{"cfg"}{"Global"}{"no_maprate_check"} || 1;

	# print the summary of check config
	checkSummary(\%result, $result{"cfg"});

	INFO("Check config file $opt{'cfgDir'}/config.ini done.");
	return %result;
}

sub scalar2array{
	my @array;
	if(ref($_[0]) eq "ARRAY"){
		@array=@{$_[0]};
	}elsif($_[0] && !ref($_[0])){
		push @array,$_[0];
	}
	return @array;
}

sub read_ini{
	return ReadINI($_[0], {allowmultiple=>1,case=>"sensitive"}) or FATAL("Please check if $_[0] is written right!");
}


sub checkRawFastq{
	my %opt = @_;

	open FILE, $opt{"fastqFile"} or die $!;
	my @items = <FILE>;
	chomp @items;
	close FILE;	

	my %samples = map { $_ => 1 } @{$opt{"samples"}};
	my (%fastq, @same_R1_R2, @notInSamples);
	foreach my $item (@items){
		my ($sample, $library, $R1, $R2) = split /\t/, $item;

		push @notInSamples, $sample if ! $samples{$sample};
		push @same_R1_R2, $sample if ($R1 eq $R2);

		$fastq{$sample}{"R1"}=$R1;
		$fastq{$sample}{"R2"}=$R2;
	}
	FATAL(sprintf "The sample %s in %s are not samples in config file!", join(" ", @notInSamples), $opt{'fastqFile'}) if @notInSamples > 0;    
	FATAL( sprintf "R1 and R2 fastq file of %s are the same in %s!", join(" ", @same_R1_R2), $opt{'fastqFile'} ) if @same_R1_R2 > 0;

	# Check if all samples in config are in raw_fastq.txt
	my @notInRawFastq = grep { !$fastq{$_} } @{$opt{"samples"}};
	WARN(sprintf "Samples %s in config file are not in %s!", join(", ", @notInRawFastq), $opt{'fastqFile'}) if @notInRawFastq;

	return %fastq;
}

## opt:
#       items => a scalar or array ref to input items which are 'case,input' strings
#       samples => an array of samples
sub checkInput{
        my %opt = @_;

        # if items is not offered, all samples will be case
        return {}, $opt{"samples"} unless $opt{"items"};

        my @items = scalar2array($opt{"items"});
        my @samples = @{$opt{"samples"}};
        
        my %input;
        map { 
                my ($case, $input) = split /,/; 
                $input{$case}=$input 
        } @items;

        my %samples = map{ $_ => 1 } @samples;
        my @wrong = grep { !$samples{$_} } (keys %input, values %input);
        ERROR("@wrong are not sample names!") if @wrong;

        my %a = map { $_=>1 } (values %input);
        my @cases = grep { !$a{$_} } @samples;

        return (\%input, \@cases);
}

#opt:
# refCfgFile: refCfgFile under cfgDir
sub getRefFromCfg{
	my %opt = @_;

	FATAL("Cannot find $opt{'refCfgFile'}!") if ! -f $opt{'refCfgFile'};

	INFO(sprintf "Reading reference file path from %s.", $opt{'refCfgFile'});
	my %ref = %{ read_ini($opt{'refCfgFile'}) };
	%ref=%{$ref{""}}; # the IniHash read ini file with sections, if no section line is offered, the section name will be ""

	$ref{"index"} = $ref{"DNA"};
#    $ref{"index"} =~s/\.fa$//;

	return \%ref;
}

#opt:
# ref: a ref to %ref
# requiredRef: an array ref to required reference file items 
sub checkRef{
	my %opt = @_;
	my %ref = %{$opt{"ref"}};
	my %cfg = %{$opt{"cfg"}};
	my %requiredRef = %{$opt{"requiredRef"}};

	#check existence of all required reference files
	my @absent;
	foreach my $item (keys %requiredRef){
		push @absent, $item 
			if ($requiredRef{$item}{"type"} eq "file") && (!$ref{$item} || $ref{$item} eq "None" || ! -f $ref{$item});
		push @absent, $item 
			if ($requiredRef{$item}{"type"} eq "dir") && (!$ref{$item} || $ref{$item} eq "None" || ! -d $ref{$item});
	}

	FATAL("Can't find ".join(" ",@absent)." items in reference config!") if @absent;

	if($cfg{"AnalysisModules"}{"map"}){
        FATAL("Can't find bowtie2 index of $ref{'DNA'}!") if (!-f $ref{"index"}.".1.bt2" && !-f $ref{"index"}.".1.bt2l");
	}

	return 1;
}

sub checkSummary{
	my %result = %{$_[0]};
	my %cfg = %{$_[1]};

	my $checkStr = sprintf "Input for this run:\n".
							"samples: %s\n".
							"cases(input): \n%s\n".
							"reference file: \n\t%s\n".
							"analysis modules: %s\n".
							"module parameters: %s\n" , 
							join(", ", @{$result{"samples"}}),
							join(", ",  map { "$_".( $result{"input"}{$_} ? "($result{'input'}{$_})" : "") } @{$result{"cases"}} ),
							join("\n\t", map { "$_:".$result{"ref"}{$_} } keys %{$result{"ref"}}),
							join(", ", grep { $cfg{"AnalysisModules"}{$_} } keys %{$cfg{"AnalysisModules"}}),
							join(", ", map { "$_ => $cfg{'ModuleParam'}{$_}" } keys %{$cfg{"ModuleParam"}});

	INFO($checkStr);
}
1;
