#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
use threads ('exit' => 'threads_only');
use threads::shared;
use Thread::Queue;

use ScriptManager;
use lib dirname(__FILE__);
use checkConfig;
use Command_or_log;

my $BEGIN_TIME=time();

############### prepare #################
# parameter
#######################################
my ($outDir, $cfgDir, $cmdOut);
GetOptions(
	"help|h" =>\&USAGE,
	"o:s"=>\$outDir,
	"c:s"=>\$cfgDir,
	"cmdOut:s"=>\$cmdOut,
) ;
&USAGE unless ($cfgDir && -d $cfgDir);
$outDir||=".";
$outDir=abs_path($outDir);

my $logDir = "$outDir/LOG/".GetTime();
my $log = $cmdOut ? "" : "$logDir/run.log";

mkdir $outDir unless -d $outDir || $cmdOut;
mkdir "$outDir/LOG" unless -d "$outDir/LOG" || $cmdOut;
mkdir $logDir unless -d $logDir || $cmdOut;
unlink $cmdOut if $cmdOut;

initLog($log);
setLogMDC(module => "ProcessStart"); #action => "Run", 
INFO("---------------------------------------------------------------");
INFO("$0 program start.");
INFO("---------------------------------------------------------------");

setLogMDC(module => "CheckConfig");
#check config
my %global = checkConfig(cfgDir => $cfgDir, skipCheckFiles => $cmdOut);
my %cfg = %{$global{"cfg"}};
my %ref = %{$global{"ref"}};
my @samples = @{$global{"samples"}};
my %input = %{$global{"input"}};
my @cases = @{$global{"cases"}};

############### process ##################
##03 Map
##########################################
setLogMDC(module => "run");
### rawDataFilter ###
if($cfg{"AnalysisModules"}{"rawDataFilter"}){
	INFO( "02_Filter begins.");
	my $command = "perl $SCRIPT_PATH->{'RawdataQC-RNASeq_Filter'} -raw $cfgDir/raw_fastq.txt -clean $cfg{'ModuleParam'}{'rawbases'} -t $cfg{'ModuleParam'}{'rawDataFilterThread'} -o $outDir/02_Filter";
	cmdController($command, shScriptName=>"rawDataFilter", p=>4, submit=>1);
	INFO( "02_Filter done.");
}

### bowtie and sort ###
if($cfg{"AnalysisModules"}{"map"}){
	mkdir "$outDir/03_Map" unless -d "$outDir/03_Map";
	INFO( "03_Map begins.");
	my @commands = map  {
		"mkdir -p $outDir/03_Map/$_".
		" && $PATH_IN_ENV->{'bowtie2'} -x $ref{'index'} -p 4 -1 $outDir/02_Filter/Clean_cutData/$_\_clean_R1.fq.gz -2 $outDir/02_Filter/Clean_cutData/$_\_clean_R2.fq.gz".
		" | $PATH_IN_ENV->{'samtools'} view -Sb -".
		" | $PATH_IN_ENV->{'samtools'} sort -T $outDir/03_Map/$_/$_ -o $outDir/03_Map/$_/$_.sorted.bam -".
		" && $PATH_IN_ENV->{'samtools'} view -bh -q 30 $outDir/03_Map/$_/$_.sorted.bam > $outDir/03_Map/$_/uniq.bam".
		" && $PATH_IN_ENV->{'samtools'} index  $outDir/03_Map/$_/uniq.bam ".
		" && bamCoverage  -b $outDir/03_Map/$_/uniq.bam  -o $outDir/03_Map/$_/$_.bw -p 2".
		" && $PATH_IN_ENV->{'bamToBed'} -i $outDir/03_Map/$_/uniq.bam > $outDir/03_Map/$_/uniq.bed"
	} @samples;
	cmdController(\@commands, shScriptName=>"bowtie2", p=>4, submit=>1);
	INFO( "03_Map done.");
}


INFO( "Checking bowtie2 result for each sample.");
### check map ###
if($cfg{"Check"}{"map"} && !$cmdOut){
	my @low_maprate=grep { &Check_align_rate($outDir."/03_Map",$_)==0 } @samples;
	ERROR( "The align rate of ".join(" ",@low_maprate)." is lower than 60%") if @low_maprate;
}
INFO("Check bowtie2 result for each sample done.\n");


my @threads;
############### process ##################
##04 MapQC
##########################################
push @threads, threads->create( sub { 

### FastQC ###
if($cfg{"AnalysisModules"}{"FastQC"}) {
	INFO("FastQC begins.");
	my $command = "perl $SCRIPT_PATH->{'RawdataQC-run_fastqc'} ".
				join(" ", 
					(map { "$outDir/02_Filter/Raw_Data/$_\_R1.fastq.gz" } @samples ), 
					(map { "$outDir/02_Filter/Raw_Data/$_\_R2.fastq.gz" } @samples ) 
				).
				" -o $outDir/02_Filter/FastQC";
	cmdController($command, shScriptName=>"FastQC", submit=>1);
	INFO("FastQC done.\n");
}

### mapCount ###
if($cfg{"AnalysisModules"}{"mapStat"}) {
	mkdir "$outDir/04_MapQC" unless -d "$outDir/04_MapQC";
	mkdir "$outDir/04_MapQC/map_stat" unless -d "$outDir/04_MapQC/map_stat";
	INFO("mapStat begins.");
	my @commands = map { "perl $SCRIPT_PATH->{'MapQC-tophat_map_stat'} -sam $outDir/03_Map/$_/$_.sorted.bam -gtf $ref{'GTF'} -o $outDir/04_MapQC/map_stat/$_.map_stat -sample $_" } @samples;
	cmdController(\@commands, shScriptName=>"mapStat", submit=>1);
	INFO("mapStat done.\n");
}

## uniqMappedReadsStat ##
if($cfg{"AnalysisModules"}{"uniqMappedDepth"}) {
	mkdir "$outDir/04_MapQC" unless -d "$outDir/04_MapQC";
	mkdir "$outDir/04_MapQC/mappedReadsDepth" unless -d "$outDir/04_MapQC/mappedReadsDepth";
	INFO("uniqMappedDepth begins.");
	my @commands = map { "perl $SCRIPT_PATH->{'MapQC-mappedReadsDepthOnChr'} -sam $outDir/03_Map/$_/uniq.bam -o $outDir/04_MapQC/mappedReadsDepth -sample $_" } @samples;
	cmdController(\@commands, shScriptName=>"uniqMappedDepth", submit=>1);
	INFO("uniqMappedDepth done.\n");
}
});
############### process ##################
##05 Find Peaks
##########################################
push @threads, threads->create( sub { 
#$pm->start and next unless($cmdOut);

if($cfg{"AnalysisModules"}{"peakCalling"}) {
	INFO("05_Peaks peakCalling begins.");
	mkdir $outDir."/05_Peaks" unless(-d $outDir."/05_Peaks");

=pod
	my $command="perl $SCRIPT_PATH->{'PrepRef-calculate_fasta_basepair'} -i $ref{'DNA'} > $outDir/05_Peaks/genome_size";
	cmdController($command, shScriptName=>"obtainGenomeSize");
	my $tmp=`cat $outDir/05_Peaks/genome_size`;
	my ($gsize)=$tmp=~/Total bases: (\d+)/;
=cut

	#make TagDirectory
	my @commands = map {
		"$PATH_IN_ENV->{'makeTagDirectory'} $outDir/05_Peaks/$_ $outDir/03_Map/$_/uniq.bed -format bed"
	} @samples;
	cmdController(\@commands, shScriptName=>"makeTagDirectory", submit=>1);

	#find peaks
	@commands= map {
	       "$PATH_IN_ENV->{'findPeaks'} $outDir/05_Peaks/$_ -gsize $ref{'genomeSize'} -style factor -o auto".
			($input{$_} ? " -i $outDir/05_Peaks/$input{$_}" : "").
			#($cfg{"Global"}{"type"} eq "RIP" ? " -strand separate" : "").
			" && grep -v '^#' $outDir/05_Peaks/$_/peaks.txt".
			" | awk -F '\\t' '{print \$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$1\"\\t\"\$9\"\\t\"\$5 }' > $outDir/05_Peaks/$_/peaks.bed"
	} @cases;
	cmdController(\@commands,shScriptName=>"peakCalling", submit=>1);

	checkInterFile(map {"$outDir/05_Peaks/$_/peaks.txt"} @cases);

	my $command="perl $SCRIPT_PATH->{'Rip-peak_info_summary'} ".join(" ", map { "$_:$outDir/05_Peaks/$_/peaks.txt" } @cases)." -o $outDir/05_Peaks/peak_stat.txt";
	cmdController($command, shScriptName=>"peakInfoSummary");
	INFO("05_Peaks peakCalling done.\n\n");
}

if($cfg{"AnalysisModules"}{"PeakDisOnChr"}) {
	INFO("05_Peaks Peak Distribution on chromosome plot begins.");
	my @commands;
	foreach my$sample(@cases){
		my $command="Rscript $SCRIPT_PATH->{'Rip-PeakDisOnChr_plot'} $outDir/05_Peaks/$sample/peaks.bed $outDir/05_Peaks/$sample";
		push @commands,$command;
	}
	cmdController(\@commands, shScriptName=>"peakDisOnChr");
	INFO("05_Peaks Peak Distribution on chromosome plot done.\n\n");
}

############### process ##################
##08 Motif
##########################################
if($cfg{"AnalysisModules"}{"motif"}){
	mkdir "$outDir/08_Motif" unless(-d "$outDir/08_Motif");

	INFO("08_Motif begins.");
	my @commands;
	foreach my $sample (@cases){
		my $command="perl $SCRIPT_PATH->{'Rip-prepare_motif_fa'} -prefix $outDir/08_Motif/$sample -fa $ref{'DNA'} -peak $outDir/05_Peaks/$sample/peaks.txt";
		push @commands,$command;
	}
	cmdController(\@commands, shScriptName=>"prepareMotifFa");
	INFO("08_Motif done.\n\n");
}

############### process ##################
##06 Annotation
##########################################
if($cfg{"AnalysisModules"}{"annotatePeaks"}){
	INFO("06_Annotation annotatePeaks begins.");
	mkdir $outDir."/06_Annotation" unless(-d $outDir."/06_Annotation");

	my @commands = map {
		"Rscript $SCRIPT_PATH->{'Rip-peaks_annotation'} -i $outDir/05_Peaks/$_/peaks.bed -r $ref{'GTF'} -o $outDir/06_Annotation/$_.peakAnno.txt".
		( $cfg{"Global"}{"type"} eq "RIP" ? " --rip" : "")
	} @cases;
	cmdController(\@commands, shScriptName=>"annotatePeaks", submit=>1);

	checkInterFile(map { "$outDir/06_Annotation/$_.peakAnno.txt" } @cases);

	mkdir $outDir."/06_Annotation/Locus" unless(-d $outDir."/06_Annotation/Locus");
	mkdir $outDir."/06_Annotation/Nearest" if !-d $outDir."/06_Annotation/Nearest" && $cfg{"Global"}{"type"} eq "CHIP";
	my $command="perl $SCRIPT_PATH->{'Rip-classify_nereast_locus_annotation'} -Annotation $ref{'Annotation'} ".
					join(" ", map { "$outDir/06_Annotation/$_.peakAnno.txt" } @cases).
					" -locus_anno $outDir/06_Annotation/Locus/locus_gene_annotation.txt";
	$command.=" -nearest_anno $outDir/06_Annotation/Nearest/nearest_gene_annotation.txt" if $cfg{"Global"}{"type"} eq "CHIP";
	cmdController($command, shScriptName=>"classifyNearestLocusAnno");

	INFO("06_Annotation annotatePeaks done.\n\n");
}

############### process ##################
##06 Annotation/Nearest
##########################################
if($cfg{"AnalysisModules"}{"DistToTSS"}){
	INFO("06_Annotation DistToTSS begins.");
	my $command= "echo -e \"".join("\\n",  map { join("\\t", $_, "$outDir/06_Annotation/$_.peakAnno.txt") } @cases )."\" > $outDir/06_Annotation/files".
				" && Rscript $SCRIPT_PATH->{'Rip-dist_to_tss'} $outDir/06_Annotation/files $outDir/06_Annotation/Nearest/DistToTSS.png".
				" && Rscript $SCRIPT_PATH->{'Rip-dist_to_tss'} $outDir/06_Annotation/files $outDir/06_Annotation/Nearest/DistToTSS.pdf";
	cmdController($command, shScriptName=>"DistToTSS");
	INFO("06_Annotation DistToTSS done.\n\n");
}

if($cfg{"AnalysisModules"}{"PromoterAvgProf"}) {
	INFO("06_Annotation Promoter AvgProf begins.");
	my $command = "echo -e \"".join("\\n",  map { join("\\t", $_, "$outDir/05_Peaks/$_/peaks.bed") } @cases )."\" > $outDir/05_Peaks/bedfiles".
				" && Rscript $SCRIPT_PATH->{'Rip-peaks_AvgProf'} -i $outDir/05_Peaks/bedfiles -r $ref{'GTF'} -o $outDir/06_Annotation/Nearest -t promoter";
	cmdController($command, shScriptName=>"PromoterAvgProf");
	INFO("06_Annotation Promoter AvgProf done.\n\n");
}

if($cfg{"AnalysisModules"}{"NearestGO"}){
	INFO("Nearest gene GO Annotation begins.");
	my $command = "perl $SCRIPT_PATH->{'Enrichment-creat_gaf'} -annotation $outDir/06_Annotation/Nearest/nearest_gene_annotation.txt".
					" -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $outDir/06_Annotation/Nearest/annotation.gaf".
					" && perl $SCRIPT_PATH->{'Annotation-GO_level2'} -gaf $outDir/06_Annotation/Nearest/annotation.gaf -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $outDir/06_Annotation/Nearest";
	cmdController($command, shScriptName=>"NearestGO");
	INFO("Nearest gene GO Annotation  done.\n\n");
}
	
if($cfg{"AnalysisModules"}{"NearestKEGG"}){
	INFO("Nearest gene KEGG Annotation begins.");
	my $command="perl $SCRIPT_PATH->{'Annotation-kegg_level2'} -Annotation $outDir/06_Annotation/Nearest/nearest_gene_annotation.txt -out_dir $outDir/06_Annotation/Nearest";
	cmdController($command, shScriptName=>"NearestKEGG");
	INFO("Nearest gene KEGG Annotation  done.\n\n");
}

############### process ##################
##06 Annotation/Locus
##########################################
if($cfg{"AnalysisModules"}{"AnnoPie"}){
	INFO("06_Annotation AnnoPie begins.");
	my @commands;
	foreach my$sample(@cases){
		my $command="Rscript $SCRIPT_PATH->{'Rip-anno_pie'} $outDir/06_Annotation/$sample.peakAnno.txt $outDir/06_Annotation/Locus/$sample.AnnoPie.png".
					" && Rscript $SCRIPT_PATH->{'Rip-anno_pie'} $outDir/06_Annotation/$sample.peakAnno.txt $outDir/06_Annotation/Locus/$sample.AnnoPie.pdf";
		push @commands,$command;
	}
	cmdController(\@commands, shScriptName=>"AnnoPie");
	INFO("06_Annotation AnnoPie done.\n\n");
}

if($cfg{"AnalysisModules"}{"ExonAvgProf"}) {
	INFO("06_Annotation Exon AvgProf begins.");
	my $command = "echo -e \"".join("\\n",  map { join("\\t", $_, "$outDir/05_Peaks/$_/peaks.bed") } @cases )."\" > $outDir/05_Peaks/bedfiles".
					" && Rscript $SCRIPT_PATH->{'Rip-peaks_AvgProf'} -i $outDir/05_Peaks/bedfiles -r $ref{'GTF'} -o $outDir/06_Annotation/Locus -t exon";
	cmdController($command, shScriptName=>"ExonAvgProf");
	INFO("06_Annotation Exon AvgProf done.\n\n");
}

if($cfg{"AnalysisModules"}{"IntronAvgProf"}) {
	INFO("06_Annotation Intron AvgProf begins.");
	my $command = "echo -e \"".join("\\n",  map { join("\\t", $_, "$outDir/05_Peaks/$_/peaks.bed") } @cases )."\" > $outDir/05_Peaks/bedfiles".
				" && Rscript $SCRIPT_PATH->{'Rip-peaks_AvgProf'} -i $outDir/05_Peaks/bedfiles -r $ref{'GTF'} -o $outDir/06_Annotation/Locus -t intron";
	cmdController($command, shScriptName=>"IntronAvgProf");
	INFO("06_Annotation Intron AvgProf done.\n\n");
}

if($cfg{"AnalysisModules"}{"LocusGO"}){
	INFO("Locus gene GO Annotation begins.");
	my $command="perl $SCRIPT_PATH->{'Enrichment-creat_gaf'} -annotation $outDir/06_Annotation/Locus/locus_gene_annotation.txt -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $outDir/06_Annotation/Locus/annotation.gaf".
				" && perl $SCRIPT_PATH->{'Annotation-GO_level2'} -gaf $outDir/06_Annotation/Locus/annotation.gaf -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $outDir/06_Annotation/Locus";
	cmdController($command, shScriptName=>"LocusGO");
	INFO("Locus gene GO Annotation done.\n\n");
}

if($cfg{"AnalysisModules"}{"LocusKEGG"}){
	INFO("Locus gene KEGG Annotation begins.");
	my $command="perl $SCRIPT_PATH->{'Annotation-kegg_level2'} -Annotation $outDir/06_Annotation/Locus/locus_gene_annotation.txt -out_dir $outDir/06_Annotation/Locus";
	cmdController($command, shScriptName=>"LocusKEGG");
	INFO("Locus gene KEGG Annotation done.\n\n");
}
############### process ##################
##07 DiffPeak
##########################################
if($cfg{"AnalysisModules"}{"diffPeaks"} and @cases > 1){
	INFO("07_Diff/diffPeaks begins.");
	#my $command="perl $SCRIPT_PATH->{'Rip-diff_peaks'} ".join(" ",map {"$_:$outDir/05_Peaks/$_/peaks.txt"} @cases)." -o $outDir/07_Diff";
	my $command="perl $SCRIPT_PATH->{'Rip-diff_peaks'} ".join(" ",map {"$_:$outDir/05_Peaks/$_/peaks.txt"} @cases)." -o $outDir/07_Diff"." && perl /Business/psn_company/t01/public/ScriptManager/lib/Rip/diff_peaks/diff_peaks_addAnnotation.pl -i $outDir/07_Diff/diff_peaks.txt -gtf $ref{'GTF'} -o $outDir/07_Diff ".join(" ",map {"$_:$outDir/06_Annotation/$_.peakAnno.txt"} @cases)." && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $outDir/07_Diff/diff_peaks_with_annotation.xls -o $outDir/07_Diff/diff_peaks.xlsx";
	cmdController($command, shScriptName=>"diffPeaks");
	
	checkInterFile("$outDir/07_Diff/diff_peaks.txt");

	my @commands;
	foreach my $i(0..$#cases){
		my $sample=$cases[$i];
		my $command="perl $SCRIPT_PATH->{'Rip-find_diffpeak_related_gene'} -peakAnno $outDir/06_Annotation/$sample.peakAnno.txt -locus_gene $outDir/07_Diff/$sample.locus_gene -diff $outDir/07_Diff/diff_peaks.txt -col ".($i+8);
		$command.=" -nearest_gene $outDir/07_Diff/$sample.nearest_gene" if $cfg{"Global"}{"type"} eq "CHIP";
		push @commands,$command;
	}
	cmdController(\@commands, shScriptName=>"findDiffPeakRelatedGene");
	INFO("07_Diff/diffPeaks done.\n\n");
}

if($cfg{"AnalysisModules"}{"NearestEnrichment"} and @cases > 1){
	INFO("07_Diff/NearestEnrichment begins.");
	my @commands;
	foreach my $sample (@cases){
		my $command = "perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -l $outDir/07_Diff/$sample.nearest_gene -o $outDir/07_Diff/$sample\_nearest -Annotation $ref{'Annotation'}".
				( $cfg{'ModuleParam'}{'enrichmentOrg'} ? " -org $cfg{'ModuleParam'}{'enrichmentOrg'}" : "");
		push @commands,$command;
	}
	cmdController(\@commands, shScriptName=>"NearestEnrichment", submit=>1);
	INFO("07_Diff/NearestEnrichment done.\n\n");
}

if($cfg{"AnalysisModules"}{"LocusEnrichment"} and @cases > 1){
	INFO("07_Diff/LocusEnrichment begins.");
	my @commands;
	foreach my $sample (@cases){
		my $command = "perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -l $outDir/07_Diff/$sample.locus_gene -o $outDir/07_Diff/$sample\_locus -Annotation $ref{'Annotation'}".
				( $cfg{'ModuleParam'}{'enrichmentOrg'} ? " -org $cfg{'ModuleParam'}{'enrichmentOrg'}" : "");
		push @commands,$command;
	}
	cmdController(\@commands,shScriptName=>"LocusEnrichment", submit=>1);
	INFO("07_Diff/LocusEnrichment done.\n\n");
}

});

map { $_->join() } @threads; #block the queue until all threads in @threads done        

setLogMDC(module => "ProcessEnd");

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO("---------------------------------------------------------------");
INFO("Done. Total elapsed time : ".(time()-$BEGIN_TIME)."s\n");
##########################################a
## sub check align_rate
##########################################
sub Check_align_rate{
	my ($Map_dir,$sample)=@_;
	my $return =1;
	my $stat=`samtools flagstat $Map_dir/$sample/$sample.sorted.bam`;
	my ($maprate)=$stat=~/\d+ \+ \d+ mapped \((\S+)% : N\/A\)/;
	print STDERR "$sample map rate: $maprate%\n";
	$return=0 if($maprate < 60);
	return $return;
}

## Description: check if file exist, if any one of them is absent, ERROR and exits
## Parameter:
##      first option => an array ref or an array containing file path to be check
sub checkInterFile{
	my $self = shift;

	# don't check file if cmdOut is true
	return if $cmdOut;

	validateFile(@_);
}

sub cmdController{
	my $command = shift;
	my %opt = @_;

	if(!$cmdOut){
		execCommand($command, 
			shScriptDir => "$logDir/quick_qsub", 
			shScriptName => "$cfg{'Global'}{'item_id'}.".$opt{'shScriptName'}, 
			submit => $opt{'submit'},
			p => $opt{'p'},
			queue => $opt{'queue'},
			memory => $opt{'memory'},
			gydocker => $opt{'gydocker'},
			image => $opt{'image'}
		);
	}else{
		printCommand($command, 
			out=>$cmdOut, 
			mode=>"a", 
			shScriptName=> $opt{'shScriptName'}
		);              
	}
}
##########################################
## sub USAGE
##########################################
sub USAGE{
	my $usage=<<"USAGE";
Usage:perl $0 -c config [-o outputdir]
Options:
	-c <file>     config directory with path to genome info and sample file, example as $Bin/config.ini
	-cmdOut <file>    specify a file to print command without any commands executed
	-o <dir>        output directory, optional, default ./
	-h|help help

USAGE
	print$usage;
	exit;
}
