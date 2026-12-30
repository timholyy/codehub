#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;
use Bio::SeqIO;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($in,$out_dir);
GetOptions(
        "help|?" =>\&USAGE,
        "i:s"=>\$in,
        "o:s"=>\$out_dir,
);
&USAGE unless ($in && @ARGV);
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);
mkdir $out_dir."/tmp" unless (-d $out_dir."/tmp");

my %in_file;
map {$in_file{(split /:/,$_)[0]}=(split /:/,$_)[1]} @ARGV;
my @species=map {(split /:/,$_)[0]} @ARGV;

my $orthomcl = $PATH_IN_ENV->{'orthomcl'};
my $muscle = $PATH_IN_ENV->{'muscle'};
my $clustalw2 = $PATH_IN_ENV->{'clustalw2'};
my $jmodeltest = $PATH_IN_ENV->{'jmodeltest'};

#adjust input fasta id field to specified format
my %seq;
foreach my $species (@species){
        die "ERROR: species name $species length is large than 9!\n" if (length($species)>9);
        `$orthomcl/orthomclAdjustFasta $species $in_file{$species} 1`;
        my $fa = Bio::SeqIO->new(-file => "$out_dir/$species.fasta", -format => "fasta");
        while(my $seq = $fa->next_seq) {
                my $id = $seq->id;
                my ($s, $n) = split /\|/, $id;
                $seq{$species}{$n} = $seq;
        }
}

# read one2one_orthogroups.txt and use muscle to align sequences in each group
# join all alignments for each species
open IN,$in or die $!;
my $head=<IN>;
chomp $head;
my (undef,@order)=split /\t/,$head;
my %aligned;
while(<IN>){
        chomp;
        my ($group,@genes)=split /\t/;
	next if grep {$_ eq "-"} @genes;
        mkdir "$out_dir/tmp/$group/" unless (-d "$out_dir/tmp/$group/" );
        my %genes;
        map {$genes{$order[$_]}=$genes[$_]} (0..$#order);
        my $outfa = Bio::SeqIO->new(-file => ">$out_dir/tmp/$group/ortholog.fa", -format => "fasta");
        map{ $outfa->write_seq($seq{$_}{$genes{$_}}) } @species;

	#collect aligned sequence for building phyml tree
	`$muscle -in $out_dir/tmp/$group/ortholog.fa -out $out_dir/tmp/$group/ortholog.aln -quiet`;
        my $aln = Bio::SeqIO->new(-file => "$out_dir/tmp/$group/ortholog.aln", -format => "fasta");
        while(my $seq = $aln->next_seq()) {
                my $id = $seq->id;
                my $seqstr = $seq->seq;
                my ($s, $n) = split /\|/, $id;
                $aligned{$s} .= $seqstr;
        }
}
close IN;

# print all joined alignments into linked_aln.fa, this file will be used to create phylogenetic tree
my $linked_aln = Bio::SeqIO->new(-file => ">$out_dir/linked_aln.fa", -format => "fasta");
foreach my $species (keys %aligned){
        my $seq = Bio::Seq->new(-id => $species, -seq => $aligned{$species});
        $linked_aln->write_seq($seq);
}

# use clustalw2 to convert multi-align file to .phy format
`$clustalw2 -INFILE=$out_dir/linked_aln.fa -CONVERT -OUTPUT=PHYLIP`;

# use jmodeltest to estimate if these sequences can create tree.
# if ok, phyml command will be written in jModelTest.out
`java -jar $jmodeltest/jModelTest.jar -d $out_dir/linked_aln.phy -o $out_dir/jModelTest.out -AIC -t ML`;

# abstract command from jModelTest.out
my $phy_command = `grep '^phyml' $out_dir/jModelTest.out`;
chomp $phy_command;
die "These input sequences can't create a phylogenetic tree by phyml, please use other software!" unless $phy_command;

# change command and run
$phy_command =~s/-i \S+\.phy/-i $out_dir\/linked_aln.phy/;
$phy_command =~s/^phyml/$jmodeltest\/exe\/phyml\/PhyML_3.0_linux64/;
$phy_command =~s/--run_id SYM//;
`$phy_command`;

# plot tree
`Rscript $Bin/phyl_tree_plot.r $out_dir/linked_aln.phy_phyml_tree.txt $out_dir/`;


print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i one2one_orthogroups.txt TaxonA:cdsA.fa TaxonB:cdsB.fa [-o outputdir]
Description:build Phylogenetic tree of over 3 species 
Options:
        -i <file>       ortholog group file of all species, forecd
        -o <dir>	out directory,forecd
        -h|help help

USAGE
        print$usage;
        exit;
}
