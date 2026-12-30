package checkConfig;

use strict;
use warnings;
use Exporter;
use IniHash;
use File::Basename qw(basename dirname);
use FindBin qw($Bin $Script);
use Data::Dumper;
#use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::deGroupContrast::deGroupContrast;

use lib dirname(__FILE__);
use Command_or_log;

our @ISA = qw(Exporter);
our @EXPORT = qw(checkConfig read_ini);
our @EXPORT_OK = qw(read_ini getGroupFromCfg getContrastFromCfg getRefFromCfg);
our $VERSION = 1.00;

# $refCfgDir is the shared refCfg directory
my $refCfgDir="$Bin/refCfg";

# %requiredRef claims which analysismodule needs this item
my %requiredRef = (
	"DNA" => {"type"=>"file", analysisModules=>["hisat2", "SNP", "stringtie", "findPotentialLncRNA", "newTranscript", "mergeKnownNovelLncRNA"]}, 
	"hisat2SS" => {"type"=>"file", analysisModules=>["hisat2"]}, 
	"GTF" => {"type"=>"file", analysisModules=>["mapStat", "mRNAExpression", "mRNAGenomeCircos", "SNP", "diffAS", "stringtie", "UTR", "findPotentialLncRNA", "lncRNAExpression", "lncRNAGenomeCircos", "lncRNACisTarget", "compareMrnaAndLncRNA"]}, 
	"GTFbed" => {"type"=>"file", analysisModules=>["innerDistance", "geneBodyCoverage", "readDistribution", "saturation"]}, 

	"Annotation" => {"type"=>"file", analysisModules=>["mRNAExpression", "mRNAEnrichment", "lncRNACisTarget", "DELncRNACisTargetEnrichment", "DELncRNATransTargetEnrichment"], report=>1}, 
	"RefDatabase_info" => {"type"=>"file", report=>1}, 
	"Anno_summary" => {"type"=>"file", report=>1},

	"DEXSeq_gff" => {"type"=>"file", analysisModules=>["exonDEXSeq"]}, 
	"cytoBand" => {"type"=>"file", analysisModules=>["mRNAGenomeCircos", "lncRNAGenomeCircos"]}, 
	"chr_list" => {"type"=>"file", analysisModules=>["mRNAGenomeCircos", "lncRNAGenomeCircos"]}, 
	"ppi" => {"type"=>"file", analysisModules=>["degPPI"]}, 
	"hrds" => {"type"=>"file", analysisModules=>["SNP"]}, 
	"annoDB" => {"type"=>"dir", analysisModules=>["SNP"]}, 

	"lncRNA_gtf" => {"type"=>"file", analysisModules=>["mergeKnownNovelLncRNA"], required=>0},
	"matureMiRNA" => {"type"=>"file", analysisModules=>["mergeKnownNovelLncRNA"]}
);

my %requiredItem = (
	"samples" => ["rawDataFilter", "hisat2", "FastQC", "innerDistance", "geneBodyCoverage", "readDistribution", "saturation", "mappedReadsDepth", "mapStat", "mRNAExpression", "exonDEXSeq", "SNP", "diffAS", "stringtie", "findPotentialLncRNA", "lncRNAExpression", "mergeKnownNovelLncRNA"], 
	"mRNAGroup" => ["mRNA_PCA", "mRNADESeq", "mRNA_heatmap", "mRNA_trend", "exonDEXSeq", "diffAS"], 
	"mRNAContrast" => ["mRNADESeq", "mRNA_heatmap", "mRNA_trend", "mRNA_venn", "mRNA_V_MA", "exonDEXSeq", "mRNAGenomeCircos", "degPPI", "mRNAEnrichment", "diffAS"], 
	"lncRNAGroup" => ["lncRNA_PCA", "lncRNADESeq", "lncRNA_heatmap", "lncRNA_trend"], 
	"lncRNAContrast" => ["lncRNADESeq", "lncRNA_heatmap", "lncRNA_trend", "lncRNA_venn", "lncRNA_V_MA", "lncRNAGenomeCircos", "DELncRNACisTargetNetWork", "DELncRNATransTargetNetWork", "DELncRNACisTarget", "DELncRNATransTarget", "DELncRNACisTargetEnrichment", "DELncRNATransTargetEnrichment", ], 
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
	if($cfg{"AnalysisModules"}{"rawDataFilter"} && !$opt{"skipCheckAm"}){
		FATAL("$opt{'cfgDir'}/raw_fastq.txt is not given while rawDataFilter is selected!") if ( !-f "$opt{'cfgDir'}/raw_fastq.txt");

		# get raw fastq and samples from config
		my %rawfastq = checkRawFastq(fastqFile => "$opt{'cfgDir'}/raw_fastq.txt", samples => $result{"samples"});
		#check if raw fastq files exist, skip this check if $opt{"skipCheckFiles"} is true
		validateFile(map { $rawfastq{$_}{"R1"}, $rawfastq{$_}{"R2"} } @{$result{"samples"}}) if !$opt{"skipCheckFiles"};
	}

	# get group for mRNA
	$result{"mRNAGroup"} = getGroupFromCfg(
		items => $cfg{"Global"}{"mRNAGroup"}, 
		samples => $result{"samples"},
		groupFile => "$opt{'cfgDir'}/mRNA_group.txt", 
		cfg => \%cfg,
		analysisModules => $opt{"analysisModules"},
		type => "mRNA",
		skipCheckAm => $opt{"skipCheckAm"},
	);

	# get contrast for mRNA
	$result{"mRNAContrast"} = getContrastFromCfg(
		items => $cfg{"Global"}{"mRNAContrast"}, 
		group => $result{"mRNAGroup"},
		contrastFile => "$opt{'cfgDir'}/mRNA_contrast.txt", 
		cfg => \%cfg,
		analysisModules => $opt{"analysisModules"},
		type => "mRNA",
		skipCheckAm => $opt{"skipCheckAm"},
	);

	# check group for lncRNA,
	# if lncRNA group are not offered, mRNA group will be used instead.
	$result{"lncRNAGroup"} = getGroupFromCfg(
		items => $cfg{"Global"}{"lncRNAGroup"} || $cfg{"Global"}{"mRNAGroup"}, 
		samples => $result{"samples"},
		groupFile => "$opt{'cfgDir'}/lncRNA_group.txt", 
		cfg => \%cfg,
		analysisModules => $opt{"analysisModules"},
		type => "lncRNA",
		skipCheckAm => $opt{"skipCheckAm"},
	);

	# check contrast for lncRNA,
	# if lncRNA contrast are not offered, mRNA contrast will be used instead.
	$result{"lncRNAContrast"} = getContrastFromCfg(
		items => $cfg{"Global"}{"lncRNAContrast"} || $cfg{"Global"}{"mRNAContrast"}, 
		group => $result{"lncRNAGroup"},
		contrastFile => "$opt{'cfgDir'}/lncRNA_contrast.txt", 
		cfg => \%cfg,
		analysisModules => $opt{"analysisModules"},
		type => "lncRNA",
		skipCheckAm => $opt{"skipCheckAm"},
	);

	if(!$opt{"skipCheckRef"}){
		#get reference file path from config
		$result{"ref"} = getRefFromCfg(
			refCfgDir => $refCfgDir,
			refCfg => $cfg{"Global"}{"refCfg"},
			refCfgFile => "$opt{'cfgDir'}/refCfg.ini",
		);
		# check if reference file and index of DNA exists
		checkRef(
			ref=>$result{"ref"},
			cfg => $result{"cfg"},
			requiredRef=>\%requiredRef
		) if !$opt{'skipCheckFiles'};
	}


	# check the parameter of ananlysis modules
	checkParam($result{"cfg"}) if !$opt{"skipCheckParam"};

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
		my ($sample,$library ,$R1, $R2) = split /\t/, $item;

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

#opt:
#items:a scalar or array ref to fastq items which are 'sample:R1.fastq,R2.fastq' strings
#samples:if check bam first,then an array of samples will be passed
#bam:if check bam first, then a hash whose key is sample and value is bam file will be passed
sub getFastqFromCfg{
	my %opt = @_;
	return {}, [] if !$opt{"items"} && (!$opt{"fastqFile"} || ! -f $opt{"fastqFile"});

	my @samples;
	my @items; # items may be fastq items or rawfastq items

	if(-f $opt{"fastqFile"}){
		open FILE, $opt{"fastqFile"} or die $!;
		my @items = <FILE>;
		chomp @items;
		close FILE;		
	}else{
		@items = scalar2array($opt{"items"});
	}

	my (%fastq, @same_R1_R2);
	foreach my $item (@items){
		my ($sample, $fastq, $R1, $R2);
		if(-f $opt{"fastqFile"}){	    	
			($sample, $fastq) = split /:/, $item;
			($R1, $R2) = split /,/, $fastq;
		}else{
			($sample, $R1, $R2) = split /\t/, $item;
		}

		push @same_R1_R2, $sample if ($R1 eq $R2);

		push @samples, $sample;
		$fastq{$sample}{"R1"}=$R1;
		$fastq{$sample}{"R2"}=$R2;
	}
	FATAL("R1 and R2 fastq file of ".join(" ",@same_R1_R2)." are the same file!") if @same_R1_R2 > 0;

	return (\%fastq, \@samples);
}

sub writeFastqCfg {
	my $out = $_[0];
	my %fastq = %{$_[1]};
	my @samples = @{$_[2]};

	open OUT, ">$out";
	map { print OUT join( '\t', $_, $fastq{$_}{"R1"}, $fastq{$_}{"R2"}) } @samples;
	close OUT;    	
}

#opt:
# items: a scalar or array ref to bam items which are 'sample:bam' strings
# bamFile: a file containing bam items written as 'sample\tbam' per line
sub getBamFromCfg{
	my %opt = @_;
	return {}, [] if !$opt{"items"} && (!$opt{"bamFile"} || ! -f $opt{"bamFile"});

	my @bam_items;
	if(-f $opt{"bamFile"}){
		open FILE, $opt{"bamFile"} or die $!;
		my @lines = <FILE>;
		chomp @lines;
		close FILE;
		@bam_items = @lines;
	}else{
		@bam_items = scalar2array($opt{"items"});
	}

	my (@samples, %bam);
	map { my ($sample, $bam) = -f $opt{"bamFile"} ? split /\t/ : split /:/;
		FATAL("$bam{$sample} repeat!") if $bam{$sample};
		push @samples, $sample;
		$bam{$sample}=$bam;
	} @bam_items;

	return (\%bam,\@samples);
}

sub writeBamCfg {
	my $out = $_[0];
	my %bam = %{$_[1]};
	my @samples = @{$_[2]};

	open OUT, ">$out";
	map { print OUT join( '\t', $_, $bam{$_}) } @samples;
	close OUT;    	
}

#opt:
#items:a scalar or array ref to group items which are 'group1:sampleA,sampleB' strings
#samples:an array of samples
sub getGroupFromCfg{
	my %opt=@_;
	my %cfg = %{$opt{"cfg"}};
	my %analysisModules = %{$opt{"analysisModules"}};

	# do not get group if none of the analysisModules require this group item
	if(!$opt{"skipCheckAm"}){
		return unless grep { 
			$cfg{"AnalysisModules"}{$_} && 
			$analysisModules{$_}{"requiredItem"} &&
			( grep { $_ eq $opt{"type"}."Group" || $_ eq $opt{"type"}."Contrast" } @{$analysisModules{$_}{"requiredItem"}} ) 
		} keys %analysisModules;
	}
	return if !$opt{"items"};

	my @samples=@{$opt{"samples"}};
	my @items=scalar2array($opt{"items"});

	# Read group file if a group file is offered.
	# If group file is not offered, obtain group 
	# options offered in config.ini
	my %group = map { my ($group, $members) = split /:/; $group => [split /,/, $members] } @items;

	# Check if all group members are in @samples
	my %notInSamples;
	my %samples = map { $_=>1 } @samples;
	foreach my $group (keys %group){
		map { $notInSamples{$_} = $group if !$samples{$_} } @{ $group{$group} };
	}
	FATAL(sprintf "The group member %s are not in samples! Please check your config or group file." , 
							join(", ", map { "$_ of $notInSamples{$_}" } keys %notInSamples)
	) if (keys %notInSamples) > 0;

	# Check if all samples are in a group
	my %member;
	foreach my $group (keys %group){
		map { $member{$_} = $group } @{ $group{$group} };
	}
	my @notInGroup = grep { !$member{$_} } @samples;
	WARN(sprintf "Samples %s don't have group info!", join(", ", @notInGroup)) if @notInGroup;

	FATAL("Less than 2 groups! Please check your config or group file.") if (keys %group) <2;

	#write mRNA group file for autoprocess DESeq and heatmap etc.
	writeGroup($opt{"groupFile"}, \%group) if $opt{"groupFile"};

	return \%group;
}

# opt:
# items:a scalar or array ref to contrast items which are 'control,case' strings
# contrastFile: a file to 
# group:a hash ref to group info,which keys are group name and values are arrays of sample name
sub getContrastFromCfg{
	my %opt=@_;
	my %cfg = %{$opt{"cfg"}};
	my %analysisModules = %{$opt{"analysisModules"}};

	# do not get contrast if none of the analysisModules require this group item
	if(!$opt{"skipCheckAm"}){
		return unless grep { 
			$cfg{"AnalysisModules"}{$_} && 
			$analysisModules{$_}{"requiredItem"} &&
			( grep { $_ eq $opt{"type"}."Contrast" } @{$analysisModules{$_}{"requiredItem"}} ) 
		} keys %analysisModules;
	}

	# if no group, no contrast
	return if !$opt{"group"};    

	my %group=%{$opt{"group"}};
	my @items=scalar2array($opt{"items"});

	# Read contrast file if a contrast file is offered.
	# If contrast file is not offered, obtain contrast 
	# options offered in config.ini
	my @contrast = @items ? map { [ split /,/] } @items : createContrast(\%group);

	# Check if all contrast members are in %group
	my %notInGroup;
	map { 
		$notInGroup{$_->[0]} = "$_->[0]_vs_$_->[1]" if !$group{$_->[0]};
		$notInGroup{$_->[1]} = "$_->[0]_vs_$_->[1]" if !$group{$_->[1]};
	 } @contrast;
	FATAL(sprintf "The contrast name %s are group name! Please check your config or contrast file." , 
							join(", ", map { "$_ of $notInGroup{$_}" } keys %notInGroup)
	) if (keys %notInGroup) > 0;

	# Check if all group name are in contrast
	my %member;
	map { 
		$member{$_->[0]} = 1;
		$member{$_->[1]} = 1;
	 } @contrast;	
	my @notInContrast = grep { !$member{$_} } keys %group;
	WARN(sprintf "Group %s are not in a contrast!", join(", ", @notInContrast)) if @notInContrast;

	#write contrast file for autoprocess DESeq
	writeContrast($opt{"contrastFile"}, \@contrast) if $opt{"contrastFile"};

	return \@contrast;
}


#opt:
# refCfgDir: default directory to store refCfg
# refCfgFile: refCfgFile under cfgDir
# refCfg: refCfg file name under refCfgDir specified in config.ini
sub getRefFromCfg{
	my %opt = @_;

	FATAL("Cannot find $opt{'refCfgFile'} or $opt{'refCfgDir'}/$opt{'refCfg'}!")
		 if ! -f $opt{'refCfgFile'} && ! -f "$opt{'refCfgDir'}/$opt{'refCfg'}";

	INFO(sprintf "Reading reference file path from %s.", -f $opt{'refCfgFile'} ? $opt{'refCfgFile'} : "$opt{'refCfgDir'}/$opt{'refCfg'}" );
	my %ref = %{ -f $opt{'refCfgFile'} ? read_ini($opt{'refCfgFile'}) : read_ini("$opt{'refCfgDir'}/$opt{'refCfg'}") };
	%ref=%{$ref{""}}; # the IniHash read ini file with sections, if no section line is offered, the section name will be ""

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
		next unless ( $requiredRef{$item}{"analysisModules"} && grep { $cfg{"AnalysisModules"}{$_} } @{$requiredRef{$item}{"analysisModules"}} ) || 
						( $requiredRef{$item}{"report"} && (grep { $cfg{"Report"}{$_} } ("mRNA","LncRNA")) ) ||
						!$requiredRef{$item}{"optional"};

		push @absent, $item 
			if ($requiredRef{$item}{"type"} eq "file") && (!$ref{$item} || $ref{$item} eq "None" || ! -f $ref{$item});
		push @absent, $item 
			if ($requiredRef{$item}{"type"} eq "dir") && (!$ref{$item} || $ref{$item} eq "None" || ! -d $ref{$item});
	}

	FATAL("Can't find ".join(" ",@absent)." items in reference config!") if @absent;

	if($cfg{"AnalysisModules"}{"hisat2"}){
		#check hisat2 index
		#my $index = $ref{"DNA"};
		#$index=~s/\.fa$//;
		FATAL("Can't find hisat2 index of $ref{'DNA'}!") if !-f $ref{"DNA"}.".1.ht2" && !-f $ref{"DNA"}.".1.ht2l";
	}

	return 1;
}

sub checkParam{
	my $cfg = $_[0];
	# some result set
	# the default priority of str_spec parameter is $str_spec > $result{"cfg"}{"Global"}{"str_spec"}
	# if none of $str_spec and $result{"cfg"}{"Global"}{"str_spec"} are set, then use "no"
	$cfg->{"moduleParam"}{"str_spec"} ||= "no";
	FATAL("str_spec in [moduleParam] must be first, second or no!") 
		if ! grep { $cfg->{"moduleParam"}{"str_spec"} eq $_ } ("first", "second", "no");
}

sub checkSummary{
	my %result = %{$_[0]};
	my %cfg = %{$_[1]};

	my $checkStr = sprintf "Input for this run:\n".
							"samples: %s\n".
							"mRNA group: \n%s\n".
							"mRNA contrast: %s\n".
							"lncRNA group: \n%s\n".
							"lncRNA contrast: %s\n".
							#"bam: %s\n".	
							#"fastq: %s\n".	
							#"raw fastq: %s\n".	
							"reference file: \n\t%s\n".
							"analysis modules: %s\n".
							"module parameters: %s\n" , 
							join(", ", @{$result{"samples"}}),
							join(",\n",  map { "\t$_ : [".join(", ",  @{$result{"mRNAGroup"}{ $_ }})."]" } keys %{$result{"mRNAGroup"}}),
							join(", ",  map { "$_->[0]_vs_$_->[1]" } @{$result{"mRNAContrast"}}),
							join(",\n", map { "\t$_ : [".join(", ",  @{$result{"lncRNAGroup"}{ $_ }})."]" } keys %{$result{"lncRNAGroup"}} ),
							join(", ",  map { "$_->[0]_vs_$_->[1]" } @{$result{"lncRNAContrast"}}), 
							#join("\n\t", map { "$_:$result{'bam'}{$_}" } keys %{$result{"bam"}}),
							#join("\n\t", map { "$_ : $result{'fastq'}{$_}{'R1'}, $result{'fastq'}{$_}{'R2'}" } keys %{$result{"fastq"}}),
							#join("\n\t", map { "$_ : $result{'rawfastq'}{$_}{'R1'}, $result{'rawfastq'}{$_}{'R2'}" } keys %{$result{"rawfastq"}}),
							join("\n\t", map { "$_:".$result{"ref"}{$_} } keys %{$result{"ref"}}),
							join(", ", grep { $cfg{"AnalysisModules"}{$_} } keys %{$cfg{"AnalysisModules"}}),
							join(", ", map { "$_ => $cfg{'ModuleParam'}{$_}" } keys %{$cfg{"ModuleParam"}});

	INFO($checkStr);
}
1;
