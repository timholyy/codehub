#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use File::Basename qw(basename);
use FindBin qw($Bin $Script);
use Getopt::Long;
use Cwd qw(abs_path);
my $BEGIN_TIME=time();

my $env_set="export PATH=$PATH_IN_ENV->{'specified_python'}:\$PATH && export PATH=\$PATH:$Bin/SpliceGrapher-0.2.4/scripts/ && export PYTHONPATH=$PATH_IN_ENV->{'specified_python'}/../lib/python2.7/site-packages:\$PYTHONPATH:$Bin/SpliceGrapher-0.2.4/";

my ($dna,$classifier,$gtf,$t,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o=s"=>\$out_dir,
        "dna=s"=>\$dna,
	"gtf=s"=>\$gtf,
	"classifier=s"=>\$classifier,
	"t=i"=>\$t,
);
&USAGE unless (@ARGV && $classifier && $gtf && $dna);
$out_dir||=".";
$t||=8;
mkdir $out_dir unless(-d $out_dir);
$out_dir=abs_path($out_dir);

my $sam=$ARGV[0];
die "[ERROR]$sam is not a file!\n" unless (-f $sam);

###################################
# filter and get coverage
###################################
open GTF,$gtf or die $!;
open BED,">$out_dir/gene.bed";
my %gtf;
while(<GTF>){
        chomp;
        next if /^#/;
        my @c=split /\t/;
        my ($gene)=$c[8]=~/gene_id \"(\S+)\";/;
	if($c[2] ne "gene"){
	        print BED join("\t",$c[0],$c[3],$c[4],$gene)."\n";
	}
	$gtf{$gene}.=$_."\n";
}
close GTF;
close BED;

my %gene_cov;
`$env_set && sam_filter.py $sam $classifier -f $dna -m $gtf -o $out_dir/filtered.sam`;

`awk -F "\t" '{if(/^@/){print}else{print \$1"\t"\$2"\t"\$3"\t"\$4"\t"\$5"\t"\$6"\t"\$7"\t"\$8"\t"\$9"\t"\$10"\t*\t"\$12}}' $out_dir/filtered.sam | $PATH_IN_ENV->{'samtools'} view -Sb | $PATH_IN_ENV->{'samtools'} sort  > $out_dir/filtered.bam && $PATH_IN_ENV->{'samtools'} index $out_dir/filtered.bam`;
`$PATH_IN_ENV->{'samtools'} view $out_dir/filtered.bam -h > $out_dir/filtered.sorted.sam`;
open BED,"$PATH_IN_ENV->{'samtools'} bedcov $out_dir/gene.bed $out_dir/filtered.bam |" or die $!;
open GTF,">$out_dir/gene_cov.gtf";
while(<BED>){
	chomp;
	my ($gene,$cov)=(split /\t/)[3,-1];
        #$gene_cov{$gene}=$cov if !$gene_cov{$gene};
        print GTF $gtf{$gene} if $cov;
}
close BED;
close GTF;

###################################
#predict and isoform
###################################
`$env_set && predict_graphs.py $out_dir/filtered.sorted.sam -m $out_dir/gene_cov.gtf  -d $out_dir/prediction`;

my @gtf_id=`grep -v "#" $out_dir/gene_cov.gtf | cut -f 1 | sort | uniq`;
chomp @gtf_id;
mkdir "$out_dir/split_gtf" unless (-d "$out_dir/split_gtf");
map{ my $chr_id=lc($_);
	`awk '{if(\$1 == \"$_\"){print}}' $out_dir/gene_cov.gtf > $out_dir/split_gtf/$chr_id.gtf` } @gtf_id;

`$env_set && sam_collate.py $out_dir/filtered.sorted.sam -d $out_dir/split_sam`;
for my $gtf_id (@gtf_id){
	my $sam_id=lc($gtf_id);
        `$env_set && find_splice_forms.py $out_dir/split_sam/$sam_id.sam -m $out_dir/split_gtf/$gtf_id.gtf  -d $out_dir/isoforms/$gtf_id` if(-f "$out_dir/split_sam/$sam_id.sam"); 
}

###################################
#creat plot config for each sample
###################################
mkdir "$out_dir/plot_config" unless (-d "$out_dir/plot_config");
mkdir "$out_dir/AS_graph" unless (-d "$out_dir/AS_graph");
open LIST,">$out_dir/summary_list";
open PLOT,">$out_dir/plot_ASgraph.sh";
opendir PREDIR,"$out_dir/prediction" or die $!;
my @chr_id=grep !/^\.\.?$/,readdir PREDIR;
closedir PREDIR;
foreach my $chr_id (@chr_id){
	mkdir "$out_dir/plot_config/$chr_id" unless (-d "$out_dir/plot_config/$chr_id");
	mkdir "$out_dir/AS_graph/$chr_id" unless (-d "$out_dir/AS_graph/$chr_id");

	opendir DIR,"$out_dir/prediction/$chr_id" or die $!;
	my @prediction_gff=grep !/^\.\.?$/,readdir DIR;
	closedir DIR;
	foreach my $gff (@prediction_gff){

		my $gene = $gff;
                $gene =~ s/\.gff$//;
                #next unless $gene_cov{$gene};

		###filter no AS picture###
		my $return=`grep "AltForm=" $out_dir/prediction/$chr_id/$gff`;
		next if !$return;
		
		my $isoform_gff = 0;
		$isoform_gff = 1 if ( -f "$out_dir/isoforms/$chr_id/$gff");
		
		#list to be summarized
		print LIST "$out_dir/prediction/$chr_id/$gff\n";
			
		my $config = &create_config($chr_id, $gene, $isoform_gff );

		open CFG,">$out_dir/plot_config/$chr_id/$gene\_plot.cfg";
		print CFG $config;
		close CFG;
		my $plot_command="$env_set && plotter.py $out_dir/plot_config/$chr_id/$gene\_plot.cfg";
		print PLOT $plot_command,"\n";
	}
}
close LIST;
close PLOT;

#plot Splice graphs
open SH,">$out_dir/parafly.sh";
print SH "$env_set && $PATH_IN_ENV->{'parafly'} -c $out_dir/plot_ASgraph.sh -CPU $t -failed_cmds $out_dir/plot_ASgraph.sh.FailedCommands\n";
close SH;

#stat splice form
`$env_set && splicegraph_statistics.py $out_dir/summary_list -o $out_dir/AS_summary`;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

##########################################
#### sub create_config
##########################################
sub create_config{
	my ($chr_id,$gene,$isoform_gff)=@_;
	my $gtf_chr_id=$chr_id; #uc($chr_id);
	my $sam_chr_id=ucfirst(lc($chr_id));
	my $height=$isoform_gff?"12.0":"6.0";
	my $SinglePlotConfig=<<"SinglePlotConfig";
[SinglePlotConfig]
legend        = True
shrink_introns= True
output_file   = $out_dir/AS_graph/$chr_id/$gene.png
height        = $height
width         = 16.0
fontsize      = 16
SinglePlotConfig
	my $GeneModelGraph=<<"GeneModelGraph";
[GeneModelGraph]
plot_type     = gene
file_format   = gene_model
gene_name     = $gene
source_file   = $out_dir/split_gtf/$gtf_chr_id.gtf
title_string  = Gene Model for $gene
GeneModelGraph
	my $SpliceGrapher=<<"SpliceGrapher";
[SpliceGrapher]
plot_type     = splice_graph
source_file   = $out_dir/prediction/$chr_id/$gene.gff
title_string  = $gene Splice Model Prediction
SpliceGrapher
	my $Isoforms=<<"Isoforms";
[Isoforms]
plot_type     = isoforms
source_file   = $out_dir/isoforms/$chr_id/$gene.gff
title_string  = Isoforms
Isoforms
	my $Reads=<<"Reads";
[Reads]
plot_type     = read_depth
source_file   = $out_dir/split_sam/$sam_chr_id.sam
title_string  = Read Coverage
Reads
	my $return;
	if($isoform_gff){
		$return=$SinglePlotConfig.$GeneModelGraph.$SpliceGrapher.$Isoforms.$Reads;
	}else{  $return=$SinglePlotConfig.$GeneModelGraph.$SpliceGrapher.$Reads;}
	
	return $return;
}

##########################################
### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -dna refgenome.fa -gtf refgenome.gtf -classifier /home/transcriptome/software/SpliceGrapher-0.2.4/classifiers/your_species.zip sam-file [ -o outdir -t 8 ]
Description:Use SpliceGrapher.py to plot AS model for each gene
Options:
	-dna <file>		reference genome fasta file, forced
        -gtf <file>		annotation gtf file of reference genome, forced
	-classifier <file>	AS feature file of this species,please search /home/transcriptome/software/SpliceGrapher-0.2.4/classifiers for your species,forced
	-t <int>		number of threads used when plotting AS graphs, optional, default 8
        -o <dir>		outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
