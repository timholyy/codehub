#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);

my $annotation=$ARGV[0];
my $out_dir=$ARGV[1];
mkdir $out_dir unless (-d $out_dir);
die "USAGE:perl $0 Annotation.xls outdir\n" unless ($annotation && $out_dir);
open FILE,"$annotation" or die $!;
my %category;
my %percent;
map{$category{$_}=0}("A".."Z");
map{$percent{$_}=0}("A".."Z");
my $sum=0;
while(<FILE>){
	chomp;
	my @lines=split /\t/;
	if($lines[10] ne "-" and $lines[11] ne "-"){
		my @cc=split '',$lines[10];
		map{$category{$_}++}(@cc);
	}
}

close FILE;
my $category_stat=<<"STAT";
Category	Description	Number
A	RNA processing and modification	$category{"A"}
B	Chromatin structure and dynamics	$category{"B"}
C	Energy production and conversion	$category{"C"}
D	Cell cycle control, cell division, chromosome partitioning	$category{"D"}
E	Amino acid transport and metabolism	$category{"E"}
F	Nucleotide transport and metabolism	$category{"F"}
G	Carbohydrate transport and metabolism	$category{"G"}
H	Coenzyme transport and metabolism	$category{"H"}
I	Lipid transport and metabolism	$category{"I"}
J	Translation, ribosomal structure and biogenesis	$category{"J"}
K	Transcription	$category{"K"}
L	Replication, recombination and repair	$category{"L"}
M	Cell wall/membrane/envelope biogenesis	$category{"M"}
N	Cell motility	$category{"N"}
O	Posttranslational modification, protein turnover, chaperones	$category{"O"}
P	Inorganic ion transport and metabolism	$category{"P"}
Q	Secondary metabolites biosynthesis, transport and catabolism	$category{"Q"}
R	General function prediction only	$category{"R"}
S	Function unknown	$category{"S"}
T	Signal transduction mechanisms	$category{"T"}
U	Intracellular trafficking, secretion, and vesicular transport	$category{"U"}
V	Defense mechanisms	$category{"V"}
W	Extracellular structures	$category{"W"}
X	Undetermined	$category{"X"}
Y	Nuclear structure	$category{"Y"}
Z	Cytoskeleton	$category{"Z"}
STAT

open STAT,">$out_dir/eggNOG.catogery.txt";
print STAT $category_stat,"\n";
close STAT;
`Rscript $SCRIPT_PATH->{'Annotation-eggNOGClassBarplot'} $out_dir/eggNOG.catogery.txt $out_dir/eggNOG.catogery.pdf`;
`Rscript $SCRIPT_PATH->{'Annotation-eggNOGClassBarplot'} $out_dir/eggNOG.catogery.txt $out_dir/eggNOG.catogery.png`;
