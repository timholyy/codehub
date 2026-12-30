#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($case, $control, $gtf, $l, $libType, $skipRmats, $out_dir);
GetOptions(
	"help|?" =>\&USAGE,
	"control:s"=>\$control,
	"case:s"=>\$case,
	"gtf:s"=>\$gtf,
	"l:i"=>\$l,
	"libType:s"=>\$libType,
	"skipRmats" =>\$skipRmats,
	"o:s"=>\$out_dir,
);
&USAGE unless (($case && $control && $gtf) || $skipRmats);
$l ||= 151;
$libType ||= "fr-unstranded";
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);

if(!$skipRmats){
	`echo $case > $out_dir/b1.txt`;
	`echo $control > $out_dir/b2.txt`;

	my $cmd = "python $PATH_IN_ENV->{'rmats'} --b1 $out_dir/b1.txt --b2 $out_dir/b2.txt --gtf $gtf --od $out_dir/rMats -t paired --readLength $l --libType $libType";
	print "[CMD] $cmd\n";
	`$cmd`;
}

my @AS = ("A3SS", "A5SS", "SE", "RI", "MXE");
my %novel;
foreach my $event (@AS){
	open FILE, "$out_dir/rMats/fromGTF.novelEvents.$event.txt" or die $!;
	while(<FILE>){
		next if /^ID/;
		my @c=split /\t/;
		$novel{$event}{$c[0]}=1;
	}
	close FILE;
}

my %header = (
	#ID	GeneID	geneSymbol	chr	strand	longExonStart_0base	longExonEnd	shortES	shortEE	flankingES	flankingEE	ID	IJC_SAMPLE_1	SJC_SAMPLE_1	IJC_SAMPLE_2	SJC_SAMPLE_2	IncFormLen	SkipFormLen	PValue	FDR	IncLevel1	IncLevel2	IncLevelDifference
	"A3SS" => join("\t", "EventID", "GeneID", "GeneName", "Chr", "Strand", "Novel", "LongES", "LongEE", "ShortES",  "ShortEE", "FlankingES",	 "FlankingEE", "IJC1",	"SJC1",	"IJC2",	"SJC2", "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDiff"), 

	#ID	GeneID	geneSymbol	chr	strand	longExonStart_0base	longExonEnd	shortES	shortEE	flankingES	flankingEE	ID	IJC_SAMPLE_1	SJC_SAMPLE_1	IJC_SAMPLE_2	SJC_SAMPLE_2	IncFormLen	SkipFormLen	PValue	FDR	IncLevel1	IncLevel2	IncLevelDifference
	"A5SS" => join("\t", "EventID", "GeneID", "GeneName", "Chr", "Strand", "Novel", "LongES", "LongEE", "ShortES",  "ShortEE", "FlankingES",	 "FlankingEE", "IJC1", "SJC1", "IJC2",	"SJC2", "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDiff"), 

	#ID	GeneID	geneSymbol	chr	strand	exonStart_0base	exonEnd	upstreamES	upstreamEE	downstreamES	downstreamEE	ID	IJC_SAMPLE_1	SJC_SAMPLE_1	IJC_SAMPLE_2	SJC_SAMPLE_2	IncFormLen	SkipFormLen	PValue	FDR	IncLevel1	IncLevel2	IncLevelDifference
	"SE" => join("\t", "EventID", "GeneID", "GeneName", "Chr", "Strand", "Novel", "ExonStart", "ExonEnd", "UpstreamES",  "UpstreamEE", "DownstreamES",	 "DownstreamEE", "IJC1", "SJC1", "IJC2",	"SJC2", "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDiff"), 

	#ID	GeneID	geneSymbol	chr	strand	riExonStart_0base	riExonEnd	upstreamES	upstreamEE	downstreamES	downstreamEE	ID	IJC_SAMPLE_1	SJC_SAMPLE_1	IJC_SAMPLE_2	SJC_SAMPLE_2	IncFormLen	SkipFormLen	PValue	FDR	IncLevel1	IncLevel2	IncLevelDifference
	"RI" => join("\t", "EventID",	 "GeneID", "GeneName", "Chr", "Strand", "Novel", "RIExonStart", "RIExonEnd", "IntronStart",  "IntronEnd", "IJC1", "SJC1", "IJC2",	"SJC2", "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDiff"), 

	#ID	GeneID	geneSymbol	chr	strand	1stExonStart_0base	1stExonEnd	2ndExonStart_0base	2ndExonEnd	upstreamES	upstreamEE	downstreamES	downstreamEE	ID	IJC_SAMPLE_1	SJC_SAMPLE_1	IJC_SAMPLE_2	SJC_SAMPLE_2	IncFormLen	SkipFormLen	PValue	FDR	IncLevel1	IncLevel2	IncLevelDifference
	"MXE" => join("\t", "EventID",	 "GeneID", "GeneName", "Chr", "Strand", "Novel", "1stES", "1stEE", "2ndES",  "2ndEE", "UpstreamES", "UpstreamEE", "DownstreamES",	"DownstreamEE",  "IJC1", "SJC1", "IJC2",	"SJC2", "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDiff")
	);

my %stat;
foreach my $event (@AS){
	open OUT, ">$out_dir/$event.txt";
	print OUT $header{$event}, "\n";
	open IN, "$out_dir/rMats/$event.MATS.JC.txt" or die $!;
	while(<IN>){
		chomp;
		next if /^ID/;
		s/\"//g;
		my @c = split /\t/;
		$c[3] =~ s/^chr//;
		if($event eq "RI"){
			# in RI result, delete upstreamES upstreamEE downstreamES downstreamEE，write the intron start and end instead
			print OUT join("\t", @c[0..4], $novel{$event}{$c[0]} ? "yes" : "no", @c[5,6], $c[8]+1, $c[9]-1, @c[12..$#c]), "\n";
		}elsif($event eq "MXE"){
			print OUT join("\t", @c[0..4], $novel{$event}{$c[0]} ? "yes" : "no", @c[5..12], @c[14..$#c]), "\n";
		}else{
			print OUT join("\t", @c[0..4], $novel{$event}{$c[0]} ? "yes" : "no", @c[5..10], @c[12..$#c]), "\n";
		}
		#stat the novel/known event , stat the differential spliced event
		my $str = ($novel{$event}{$c[0]} ? "novel" : "known")."_".(abs($c[-1]) > 0.05 && $c[-4]<=0.01 ? "diff" : "nodiff");
		$stat{ $event }{ $str } ++;
		$stat{ $str } ++;
	}
	close IN;	
	close OUT;
}

open SUMMARY,">$out_dir/summary.txt";
print SUMMARY join("\t","EventType", "KnownEventDiff", "KnownEventNoDiff", "NovelEventDiff", "NovelEventNoDiff"), "\n";
foreach my $event (@AS){
	print SUMMARY join("\t", $event, $stat{$event}{"known_diff"} || 0, 
					$stat{$event}{"known_nodiff"} || 0, 
					$stat{$event}{"novel_diff"} || 0, 
					$stat{$event}{"novel_nodiff"} ||0 )."\n";
}
print SUMMARY join("\t", "Total", $stat{"known_diff"} || 0, 
				$stat{"known_nodiff"} || 0, 
				$stat{"novel_diff"} || 0, 
				$stat{"novel_nodiff"} || 0 )."\n";
close SUMMARY;

`Rscript $Bin/rMatsForDiffAS.r $out_dir/summary.txt $out_dir`;

################################################
##USAGE
################################################
sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 [-case caseA.bam,caseB.bam,caseC.bam -control controlA.bam,controlB.bam,controlC.bam -gtf reference.gtf -l 151 -libType fr-unstranded -o outputdir | -skipRmats]
Options:
	-case <file>	bam file for case samples, separated by comma, eg. "caseA.bam,caseB.bam,caseC.bam", forced
	-control <file>	bam file for control samples, separated by comma, eg. "controlA.bam,controlB.bam,controlC.bam", forced
	-gtf <file>	reference.gtf, forced
	-l <int>   read length, optional, default 151
	-libType <str>   fr-firststrand or fr-secondstrand or fr-unstranded, optional, default fr-unstranded
	-skipRmats <bool>	skip step of running rMats, if -skipRmats is given, -case & -control & -gtf are not necessary, optional, default not skipping
        -o <dir>        output directory, optional, default "./"
        -h|help         help
USAGE
        print $usage;
        exit;
}
