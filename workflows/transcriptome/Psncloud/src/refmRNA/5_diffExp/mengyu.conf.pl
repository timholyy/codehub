#!/usr/bin/perl -w
use strict;
use File::Find;
use Getopt::Long;
use JSON;

#my ($method,$DE_dir,$FC,$sigMethod,$sigLevel,$Annotation,$outdir,$out_config);
my ($chapter,$method,$indir,$FC,$sigMethod,$sigLevel,$Annotation,$outdir,$out_config);
my $out;
my $cytoBand;
my ($gff,$group,$contrast,$padj);

GetOptions(
		"c=s"=>\$chapter,
		"method=s"=>\$method,
		"indir=s"=>\$indir,
		"FC=s"=>\$FC,
		"sigMethod=s"=>\$sigMethod,
		"sigLevel=s"=>\$sigLevel,
		"Annotation=s"=>\$Annotation,
		"outdir=s"=>\$outdir,
		"O=s"=>\$out_config,
		"cytoBand=s"=>\$cytoBand,
		"gff=s"=>\$gff,
		"group=s"=>\$group,
		"contrast=s"=>\$contrast,
		"padj=s"=>\$padj,
);

&USAGE unless ($chapter);

$method||="DESeq";
$FC||=2;
$sigMethod||="pvalue";
$sigLevel||=0.05;
$out_config||="./";
$padj||=0.05;

sub USAGE {
	my $usage=<<"USAGE";

Usage:
1: For 5.2_diffStats
	perl $0 -c diffStats -indir <> -Annotation <> -outdir <> [-method <> -FC <> -sigMethod <> -sigLevel <> -O <>]
2: For 5.3_volcano
	perl $0 -c V_MA -indir <> -outdir <> [-FC <> -sigMethod <> -sigLevel <> -O <>]
3: For 5.7_genomeCircos
	perl $0 -c circos -cytoBand <> -indir <> -outdir <> [-O <>]
4: For 5.9_exonDEXSeq
	perl $0 -c exonDE -gff <> -group <> -contrast <> -indir <> -outdir <> [-padj <> -O <>]

 >>>>> Parameters
	-c		chapter name (diffStats|V_MA|circos|exonDE)
	-method		DE analysis method (DESeq|DESeq2|edgeR)
	-indir		directory of the input files
	-Annotation		gene annotation file
	-FC		threthold of foldchange, default 2
	-sigMethod		pvalue or padjust, default pvalue
	-sigLevel		threthold, default 0.05, [0-1]
	-outdir		name of directory for output
	-cytoBand		cytoband.txt
	 -gff		DEXSeq.gff
	-group		map.tsv
	-contrast		compare.tsv
	-padj		threthold, default 0.05, [0-1]
	-O		name of directory for config file, default .

USAGE
	print $usage;
        exit;
}


if ($chapter eq "diffStats" || $chapter eq "V_MA") {
	my @files;
	opendir DH, $indir or die "cannot chdir to $indir : $!"; 
	for my $file (readdir DH) { 
		if ($file =~ /_vs_/) { 
		push @files, $indir."/".$file;
		} 
	} 
	$out=join(',',@files);
	closedir DH;
}

# ouput config
if ($chapter eq "diffStats") {
	open F,">$out_config/5.2_diffStats_analysis.conf";
	print F "\$DE_results = '".$out."';\n";
	print F "\$method = '".$method."';\n";
	print F "\$FC = ".$FC.";\n";
	print F "\$sigMethod = '".$sigMethod."';\n";
	print F "\$sigLevel = ".$sigLevel.";\n";
	print F "\$Annotation = '".$Annotation."';\n";
	print F "\$outdir = '".$outdir."';\n";
} elsif ($chapter eq "V_MA") {
	my %V_MA = (
		'input' => join(",",glob("$indir/*xls")),
		'FC' => $FC,
		'sigMethod' => $sigMethod,
		'sigLevel' => $sigLevel,
		'outdir' => $outdir,
	);
	open F,">$out_config/5.3_volcano_analysis.conf";
	print F encode_json(\%V_MA),"\n";
} elsif ($chapter eq "circos") {
	open F,">$out_config/5.7_genomeCircos_plot.conf";
	print F "cytoBand <- \"".$cytoBand."\"\n";
	print F "indir <- \"".$indir."\"\n";
	print F "outdir <- \"".$outdir."\"\n";
} elsif ($chapter eq "exonDE") {
	open F,">$out_config/5.9_exonDEXSeq_analysis.conf";
	print F "gff <- \"".$gff."\"\n";
	print F "map <- \"".$group."\"\n";
	print F "contrast <- \"".$contrast."\"\n";
	print F "indir <- \"".$indir."\"\n";
	print F "outdir <- \"".$outdir."\"\n";
	print F "padj <- \"".$padj."\"\n";
}


close F;
